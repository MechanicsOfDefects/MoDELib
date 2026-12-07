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

#include <FMM/PeriodicInclusionKernel.h>
#include <iomanip>
std::vector<M> reference(const std::vector<std::shared_ptr<EshelbyInclusionBase<3>>>& sources,const std::vector<V>& points,int rank,int N)
{
    std::vector<M> result(points.size(),M::Zero());
#pragma omp parallel for schedule(static)
    for(std::size_t p=0;p<points.size();++p)
    {
        M sum=M::Zero(),correction=M::Zero();
        for(int z=rank==3?-N:0;z<=(rank==3?N:0);++z) { for(int y=rank>=2?-N:0;y<=(rank>=2?N:0);++y) { for(int x=-N;x<=N;++x)
        {
            M value=M::Zero();for(const auto& source:sources) { value+=source->stress(points[p]-100*V(x,y,z)); }
            const M adjusted=value-correction,next=sum+adjusted;correction=(next-sum)-adjusted;sum=next;
        } } }
        result[p]=sum;
    }
    return result;
}
std::vector<M> extrapolate(const std::vector<std::vector<M>>& values,const std::vector<int>& N,int first,int power)
{
    M fit;for(int i=0;i<3;++i) { const double r=N[first+i]+.5;fit(i,0)=1;fit(i,1)=std::pow(r,-power);fit(i,2)=std::pow(r,-power-2); }
    const V w=fit.transpose().fullPivLu().solve(V(1,0,0));std::vector<M> result(values[0].size(),M::Zero());
    for(std::size_t p=0;p<result.size();++p) { for(int i=0;i<3;++i) { result[p]+=w[i]*values[first+i][p]; } }return result;
}
double relative(const std::vector<M>& a,const std::vector<M>& b)
{ double e=0,n=0;for(std::size_t i=0;i<a.size();++i) { e+=(a[i]-b[i]).squaredNorm();n+=b[i].squaredNorm(); }return std::sqrt(e/n); }
int main(int argc,char** argv)
{
    try
    {
        require(argc==3,"Expected shape and periodic rank");const int shape=std::stoi(argv[1]),rank=std::stoi(argv[2]);
        Kokkos::ScopeGuard runtime;Eigen::setNbThreads(1);auto manager=std::make_shared<FMMManager>();
        auto tree=std::make_shared<BoxTree<3>>(V::Constant(-50),V::Constant(50),4);
        const Eigen::MatrixXd lattice=100*M::Identity().leftCols(rank);
        M e;e<<.012,.002,-.001,.002,-.004,.003,-.001,.003,.007;
        const V center(-14,-10,-5);const M rotation=Eigen::AngleAxisd(.35,V(1,2,3).normalized()).toRotationMatrix();
        std::vector<std::shared_ptr<EshelbyInclusionBase<3>>> sources;std::unique_ptr<Cube> poly;
        double volume=0;
        if(shape==0) { sources.push_back(std::make_shared<SphericalInclusion<3>>(center,4,e,.31,1.,1.,0,nullptr));volume=4*std::numbers::pi*64/3; }
        else if(shape==1) { sources.push_back(std::make_shared<EllipsoidalInclusion<3>>(center,rotation*V(4,3,2).asDiagonal(),e,.31,1.,1.,0,nullptr,1e-11));volume=4*std::numbers::pi*24/3; }
        else { poly=std::make_unique<Cube>(center,V(4,3,2),e);sources.push_back(poly->inclusion);volume=8*24; }
        const std::vector<V> points{V(0,0,0),V(25,-15,15),V(43,35,-27),V(49.99,2,3)};
        const std::vector<int> N=rank==1?std::vector<int>{16,32,64,128}:rank==2?std::vector<int>{8,16,32,64}:std::vector<int>{4,8,16,24};
        std::vector<std::vector<M>> values;for(int n:N) { values.push_back(reference(sources,points,rank,n)); }
        auto ref=extrapolate(values,N,1,rank==2?1:2),previous=extrapolate(values,N,0,rank==2?1:2);
        if(rank==3)
        {
            Cube uniform(V::Zero(),V::Constant(50),e);const M mean=volume/1e6*uniform.inclusion->stress(V::Zero());
            for(std::size_t i=0;i<points.size();++i) { ref[i]-=mean;previous[i]-=mean;for(auto& v:values) { v[i]-=mean; } }
        }
        const double convergence=relative(previous,ref);std::cout<<std::setprecision(12)<<"REFERENCE shape="<<shape<<" rank="<<rank<<" convergence="<<convergence<<std::endl;
        for(std::size_t i=0;i<N.size();++i) { std::cout<<"image_radius="<<N[i]<<" error_to_extrapolated="<<relative(values[i],ref)<<std::endl; }
        require(convergence<1e-6,"Direct inclusion reference not converged");
        for(int order:{3,4})
        {
            InclusionStressEvaluator plan(manager,tree,sources,order,64u*1024u*1024u,false,1e-6,lattice);plan.registerTargets(points);
            std::vector<M> actual;for(const auto& p:points)
            {
                actual.push_back(plan.stressAt(p));
                for(int k=0;k<rank;++k) { require((plan.stressAt(p+lattice.col(k))-actual.back()).norm()<1e-11*std::max(1.,actual.back().norm()),"Periodic image invariance"); }
            }
            InclusionStressEvaluator finite(manager,tree,sources,order,64u*1024u*1024u);finite.registerTargets(points);
            std::vector<M> correction,exactCorrection;
            for(std::size_t i=0;i<points.size();++i)
            { correction.push_back(actual[i]-finite.stressAt(points[i]));exactCorrection.push_back(ref[i]-sources.front()->stress(points[i])); }
            const double correctionError=relative(correction,exactCorrection);
            std::cout<<"periodic_correction_relativeL2="<<correctionError<<std::endl;
            require(correctionError<(order==3?.01:.001),"Periodic correction accuracy");
            const double error=relative(actual,ref);std::cout<<"RESULT shape="<<shape<<" rank="<<rank<<" order="<<order<<" relativeL2="<<error<<std::endl;
            require(error<(order==3?.01:.003),"Periodic inclusion accuracy");
            const V left(-50+1e-7,2,3),right(50-1e-7,2,3);plan.registerTargets({left,right});
            const double jump=(plan.stressAt(left)-plan.stressAt(right)).norm()/ref.back().norm();std::cout<<"boundary_jump="<<jump<<std::endl;
            require(jump<(order==3?.01:.003),"Periodic inclusion boundary mismatch");
        }
        if(rank==3)
        {
            // The source intersects both sides of the periodic cell; geometry is stored only once.
            const V edge(49,0,0);std::unique_ptr<Cube> edgePoly;
            if(shape==0) { sources[0]=std::make_shared<SphericalInclusion<3>>(edge,4,e,.31,1.,1.,0,nullptr); }
            else if(shape==1) { sources[0]=std::make_shared<EllipsoidalInclusion<3>>(edge,rotation*V(4,3,2).asDiagonal(),e,.31,1.,1.,0,nullptr,1e-11); }
            else { edgePoly=std::make_unique<Cube>(edge,V(4,3,2),e);sources[0]=edgePoly->inclusion; }
            const std::vector<V> probes{V(-49,2,1),V(47,1,1),V(0,7,11),V(30,-20,15)};
            std::vector<std::vector<M>> images;for(int n:N) { images.push_back(reference(sources,probes,rank,n)); }
            auto exact=extrapolate(images,N,1,2),prior=extrapolate(images,N,0,2);
            Cube uniform(V::Zero(),V::Constant(50),e);const M mean=volume/1e6*uniform.inclusion->stress(V::Zero());
            for(std::size_t i=0;i<probes.size();++i) { exact[i]-=mean;prior[i]-=mean; }
            require(relative(prior,exact)<2e-5,"Boundary source direct reference not converged");
            InclusionStressEvaluator plan(manager,tree,sources,4,64u*1024u*1024u,false,1e-6,lattice);plan.registerTargets(probes);
            require(plan.sourceLevels()[0]==-1,"Boundary source fixture does not protrude");
            std::vector<M> actual;for(const auto& p:probes) { actual.push_back(plan.stressAt(p)); }
            const double error=relative(actual,exact);std::cout<<"straddling_source_relativeL2="<<error<<std::endl;
            require(error<.005,"Boundary-straddling periodic inclusion accuracy");
        }
        PeriodicInclusionKernel a(lattice,.31,1e-10,2),b(lattice,.31,1e-11,2.5);
        const V r(13,17,19);require((a.exterior(r,{})-b.exterior(r,{})).norm()<1e-8*a.exterior(r,{}).norm(),"Ewald split dependence");
        Eigen::MatrixXd skew=lattice;
        if(rank==1) { skew(1,0)=20;skew(2,0)=10; }
        if(rank>=2) { skew(0,1)=20;skew(2,1)=10; }
        if(rank==3) { skew(1,2)=15; }
        PeriodicInclusionKernel skewA(skew,.31,1e-10,2),skewB(skew,.31,1e-11,2.5);
        require((skewA.exterior(r,{})-skewB.exterior(r,{})).norm()<1e-8*skewA.exterior(r,{}).norm(),"Skew Ewald split dependence");
        for(int i=0;i<rank;++i) { require((skewA.exterior(r+skew.col(i),{})-skewA.exterior(r,{})).norm()<1e-10*skewA.exterior(r,{}).norm(),"Skew periodic kernel invariance"); }
        std::cout<<"PASS periodic inclusion direct-reference convergence, accuracy, boundary and image invariance\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;return 1; }
}
