#include <cfloat> // Kokkos reduction identities require the floating-point limit macros.
#include <InclusionMicrostructure/InclusionStressEvaluator.h>
#include <InclusionMicrostructure/SphericalInclusion.h>
#include <InclusionMicrostructure/EllipsoidalInclusion.h>
#include <InclusionMicrostructure/PolyhedronInclusion.h>
#include <FMM/InclusionStressKernelFamily.h>
#include <iostream>
#include <thread>
using namespace model;
using V=Eigen::Vector3d;
using M=Eigen::Matrix3d;
void require(bool ok,const char* message)
{ if(!ok) { throw std::runtime_error(message); } }
struct Cube
{
    std::map<std::size_t,PolyhedronInclusionNodeIO<3>> nodes;
    std::shared_ptr<PolyhedronInclusion<3>> inclusion;
    Cube(const V& center,const V& half,const M& e,const M& rotation=M::Identity())
    {
        for(int i=0;i<8;++i)
        { nodes.emplace(i,PolyhedronInclusionNodeIO<3>(i,center+rotation*V((i&1?1:-1)*half[0],(i&2?1:-1)*half[1],(i&4?1:-1)*half[2]))); }
        std::map<std::size_t,std::vector<std::size_t>> faces;
        for(int a=0;a<3;++a) { for(int side=0;side<2;++side)
        {
            const int b=(a+1)%3,c=(a+2)%3;
            auto& face=faces[2*a+side];
            for(auto uv:std::vector<std::pair<int,int>>{{0,0},{1,0},{1,1},{0,1}})
            { face.push_back((side<<a)|(uv.first<<b)|(uv.second<<c)); }
            if(side==0) { std::reverse(face.begin(),face.end()); }
        } }
        inclusion=std::make_shared<PolyhedronInclusion<3>>(nodes,faces,e,.31,1.,1.,0,nullptr);
        require(inclusion->contains(center),"Polyhedron fixture orientation");
    }
};
int main()
{
    try
    {
        Kokkos::ScopeGuard runtime;
        auto manager=std::make_shared<FMMManager>();
        auto tree=std::make_shared<BoxTree<3>>(V::Constant(-50),V::Constant(50),4);
        M e;e<<.012,.002,-.001,.002,-.004,.003,-.001,.003,.007;
        auto sphere=std::make_shared<SphericalInclusion<3>>(V(-35,-35,-35),8,e,.31,1.,1.,0,nullptr);
        const M rotation=Eigen::AngleAxisd(.35,V(1,2,3).normalized()).toRotationMatrix();
        auto ellipsoid=std::make_shared<EllipsoidalInclusion<3>>(V(35,-35,35),rotation*V(8,5,3).asDiagonal(),e,.31,1.,1.,0,nullptr,1.e-10);
        Cube cube(V(35,35,-35),V(8,5,3),e);
        // Rotating shape, eigenstrain and target must rotate the tensor stress.
        // This catches accidental engineering-shear scaling in the direct reference.
        Cube unrotated(V::Zero(),V(8,5,3),e);
        Cube rotated(V::Zero(),V(8,5,3),rotation*e*rotation.transpose(),rotation);
        for(const V& x:std::vector<V>{V(1,1,1),V(12,9,7),V(40,30,20)})
        {
            const M reference=rotation*unrotated.inclusion->stress(x)*rotation.transpose();
            require((rotated.inclusion->stress(rotation*x)-reference).norm()<1e-8*reference.norm(),"Polyhedron stress rotation covariance");
        }
        std::vector<std::shared_ptr<EshelbyInclusionBase<3>>> shapes{sphere,ellipsoid,cube.inclusion};
        std::vector<V> centers{sphere->C,ellipsoid->C,V(35,35,-35)};
        std::vector<V> grid;
        for(int z=0;z<7;++z) { for(int y=0;y<7;++y) { for(int x=0;x<7;++x)
        { grid.emplace_back(-46+15.1*x,-45+14.7*y,-44+14.3*z); } } }
        for(int shape=0;shape<3;++shape)
        {
            auto points=grid;points.push_back(centers[shape]);
            // Immediately inside/outside a physical interface; exact near expression must survive.
            if(shape==0) { points.push_back(sphere->C+V(8*(1-1e-8),0,0));points.push_back(sphere->C+V(8*(1+1e-8),0,0)); }
            if(shape==1) { points.push_back(ellipsoid->C+ellipsoid->axes.col(0)*(1-1e-8));points.push_back(ellipsoid->C+ellipsoid->axes.col(0)*(1+1e-8)); }
            if(shape==2) { points.push_back(centers[shape]+V(8*(1-1e-8),.7,.9));points.push_back(centers[shape]+V(8*(1+1e-8),.7,.9)); }
            double previous=1;
            for(int order:{3,4,6})
            {
                InclusionStressEvaluator plan(manager,tree,{shapes[shape]},order,64u*1024u*1024u);
                require(plan.sourceLevels()[0]>0 && plan.sourceLevels()[0]<4,"Spanning inclusion must be owned at an internal box");
                plan.registerTargets(points);const auto builds=plan.targetBuildCount();plan.registerTargets(points);
                require(builds==plan.targetBuildCount(),"Repeated target registration rebuilt locals");
                double error=0,norm=0,maxNear=0;std::size_t farCount=0,compactCount=0;
                for(const auto& x:points)
                {
                    const M direct=shapes[shape]->stress(x),actual=plan.stressAt(x);
                    compactCount+=plan.compactM2LSourceCount(x);
                    require(actual.allFinite() && direct.allFinite(),"Nonfinite inclusion field");
                    const unsigned level=plan.sourceLevels()[0];const auto sourceBox=tree->locate(centers[shape],level),targetBox=tree->locate(x,level);
                    if(plan.directSourceCount(x)==0)
                    { error+=(actual-direct).squaredNorm();norm+=direct.squaredNorm();++farCount; }
                    else
                    {
                        if((actual-direct).norm()>maxNear && (actual-direct).norm()>1e-13)
                        { std::cerr<<"near mismatch x="<<x.transpose()<<" target="<<targetBox->center().transpose()<<" source="<<sourceBox->center().transpose()<<" ref="<<direct.norm()<<" actual="<<actual.norm()<<std::endl; }
                        maxNear=std::max(maxNear,(actual-direct).norm());
                    }
                }
                const double relative=std::sqrt(error/norm);
                std::cout<<"shape="<<shape<<" order="<<order<<" enclosingLevel="<<plan.sourceLevels()[0]
                    <<" farTargets="<<farCount<<" farRelativeL2="<<relative<<" nearAbsolute="<<maxNear<<std::endl;
                require(farCount>10,"Test did not exercise far translations");
                require(compactCount>0,"Test did not exercise extent-based compact M2L locals");
                require(maxNear<1e-14,"Near field no longer uses original shape formula");
                require(relative<previous,"Increasing interpolation order failed to improve inclusion field");previous=relative;
                require(relative<(order==3?.05:order==4?.01:.001),"Inclusion far field accuracy");
                std::vector<std::thread> workers;
                for(int t=0;t<4;++t) { workers.emplace_back([&] { for(const auto& x:points) { require(plan.stressAt(x).allFinite(),"Concurrent query"); } }); }
                for(auto& worker:workers) { worker.join(); }
            }
        }
        // Multiple source levels and a root-owned source: no duplication/omission.
        auto root=std::make_shared<SphericalInclusion<3>>(V::Zero(),3,e,.31,1.,1.,0,nullptr);
        auto outside=std::make_shared<SphericalInclusion<3>>(V(49,20,20),3,e,.31,1.,1.,0,nullptr);
        shapes.push_back(root);shapes.push_back(outside);
        {
            InclusionStressEvaluator plan(manager,tree,shapes,6,64u*1024u*1024u);plan.registerTargets(grid);
            require(plan.sourceLevels()[3]==0 && plan.sourceLevels()[4]==-1,"Root/protruding source assignment");
            double error=0,norm=0;
            for(const auto& x:grid)
            {
                M direct=M::Zero();for(const auto& s:shapes) { direct+=s->stress(x); }
                error+=(plan.stressAt(x)-direct).squaredNorm();norm+=direct.squaredNorm();
            }
            require(std::sqrt(error/norm)<.002,"Mixed-source superposition");
            require(plan.matches(*tree,shapes),"Unchanged source cache rejected");
            ellipsoid->eT*=1.1;require(!plan.matches(*tree,shapes),"Eigenstrain change not detected");ellipsoid->eT/=1.1;
            sphere->C[0]+=.25;require(!plan.matches(*tree,shapes),"Geometry change not detected");sphere->C[0]-=.25;
            tree->setDepth(3);require(!plan.matches(*tree,shapes),"Tree change not detected");
            bool rejected=false;try { plan.stressAt(grid[0]); } catch(const std::logic_error&) { rejected=true; }
            require(rejected,"Stale tree queried");
        }
        // Root ownership must not force distant queries to stay direct.
        auto rootTree=std::make_shared<BoxTree<3>>(V::Constant(-50),V::Constant(50),4);
        {
            InclusionStressEvaluator plan(manager,rootTree,{root},4,64u*1024u*1024u);
            const V first(35,35,35),second(40,40,40);plan.registerTargets({first});
            require(plan.directSourceCount(first)==0 && plan.compactM2LSourceCount(first)==1,"Root source extent ignored");
            const M before=plan.stressAt(first);plan.registerTargets({second});
            require((plan.stressAt(first)-before).norm()==0,"Adding targets changed cached compact M2L locals");
            require((before-root->stress(first)).norm()<.001*root->stress(first).norm(),"Root source local accuracy");
            plan.registerTargets({V::Zero()});require(plan.directSourceCount(V::Zero())==1,"Interior root target not direct");
        }
        require(manager->kernelCount()==0 && manager->interactionCount()==0,"Inclusion registry leaked entries");
        // Compact translations are independent of polarization and cache admission.
        {
            auto twin=std::make_shared<SphericalInclusion<3>>(V(0,6.25,0),3,-.7*e,.31,1.,1.,0,nullptr);
            InclusionStressEvaluator cached(manager,rootTree,{root,twin},4,64u*1024u*1024u);
            InclusionStressEvaluator uncached(manager,rootTree,{root,twin},4,0);
            std::vector<V> probes{V(35,35,35),V(35,41.25,35),V(-30,-30,-30),V::Zero()};
            cached.registerTargets(probes);uncached.registerTargets(probes);
            for(const auto& x:probes)
            {
                const M value=cached.stressAt(x),reference=root->stress(x)+twin->stress(x);
                require((value-uncached.stressAt(x)).norm()<1e-13*std::max(1.,value.norm()),"Compact cache changes values");
                require((value-reference).norm()<.002*reference.norm(),"Compact polarization superposition");
            }
        }
        // An affine tree uses physical admissibility, not index-distance alone.
        M B;B<<100,20,0,0,100,10,0,0,100;
        auto skew=std::make_shared<BoxTree<3>>(V(-60,-55,-50),B,4,BoxTree<3>::LatticeTag{});
        auto small=std::make_shared<SphericalInclusion<3>>(skew->physical(V(.16,.16,.16)),5,e,.31,1.,1.,0,nullptr);
        InclusionStressEvaluator skewPlan(manager,skew,{small},6,64u*1024u*1024u);
        std::vector<V> probes{small->C,skew->physical(V(.85,.85,.85)),skew->physical(V(.65,.75,.8))};skewPlan.registerTargets(probes);
        for(const auto& x:probes) { require((skewPlan.stressAt(x)-small->stress(x)).norm()<.002*small->stress(x).norm(),"Skew tree field"); }
        std::cout<<"PASS: whole-inclusion assignment, exact near fields, integrated far moments, source/cache changes and affine trees\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;return 1; }
}
