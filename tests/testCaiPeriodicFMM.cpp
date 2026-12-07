#include <FMM/CaiPeriodicKernel.h>
#include <FMM/KokkosFMMInteraction.h>
#include <FMM/CaiStressKernelFamily.h>
#include <FMM/HelmholtzDiffusionKernel.h>
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <iostream>
#include <stdexcept>
using namespace model;
void require(bool value,const char* message) { if(!value) { throw std::runtime_error(message); } }
template<class Family> void fmm(const Family& family,const CaiPeriodicKernel& periodic,const Eigen::MatrixXd& lattice)
{
    using Interaction=KokkosFMMInteraction<Family>;
    Kokkos::DefaultExecutionSpace ex;
    typename Interaction::Positions sources{{{.21,.65},{.27,.51},{.32,.72}}},targets{{{.14,.79},{.62,.34},{.49,.16}}};
    auto tree=std::make_shared<BoxTree<3>>(Eigen::Vector3d::Zero(),Eigen::Vector3d::Ones(),1);
    typename Interaction::View q("q",2,Family::sourceComponents),out("out",2,Family::fieldComponents);
    auto host=Kokkos::create_mirror(q);
    for(int c=0;c<Family::sourceComponents;++c) { host(0,c)=.1*(c+1);host(1,c)=-host(0,c); }
    Kokkos::deep_copy(q,host);
    FMMInteractionOptions options;options.boundary=FMMBoundaryMode::periodic;
    options.periodicBasis=lattice;options.interpolationOrder=5;options.translationCacheBytes=0;
    options.localImageShifts=periodic.imageShifts(2);
    Interaction interaction(std::make_shared<Family>(family),ex,tree,sources,targets,options);
    interaction.evaluate(q,out);
    auto result=Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(),out);
    Eigen::MatrixXd reference=Eigen::MatrixXd::Zero(2,Family::fieldComponents),actual(2,Family::fieldComponents);
    for(int t=0;t<2;++t)
    {
        for(int a=0;a<2;++a)
        {
            const Eigen::Vector3d r(targets[0][t]-sources[0][a],targets[1][t]-sources[1][a],targets[2][t]-sources[2][a]);
            Eigen::VectorXd strength(Family::sourceComponents);
            for(int c=0;c<Family::sourceComponents;++c) { strength(c)=host(a,c); }
            Eigen::MatrixXd kernel=periodic.value(r);
            reference.row(t)+=(kernel*strength).transpose();
        }
        for(int c=0;c<Family::fieldComponents;++c) { actual(t,c)=result(t,c); }
    }
    const double error=(actual-reference).norm()/reference.norm();
    std::cout<<"rank="<<lattice.cols()<<" components="<<Family::fieldComponents<<" FMM relative="<<error<<std::endl;
    require(error<3.e-3,"Periodic FMM field differs from direct periodic Green evaluation");
    const auto before=FMMTranslationCache::stats();
    interaction.rebuildGeometry(tree,sources,targets);interaction.evaluate(q,out);
    const auto after=FMMTranslationCache::stats();
    require(after.misses==before.misses && after.hits>before.hits,"Periodic root operator was not reused");
    if(lattice.cols()==3)
    {
        host(1,0)=0;Kokkos::deep_copy(q,host);bool rejected=false;
        try { interaction.evaluate(q,out); } catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Incompatible fully periodic source accepted");
    }
}
void segmentStress()
{
    const Eigen::MatrixXd lattice=Eigen::Matrix3d::Identity();
    const auto periodic=CaiPeriodicKernel::stress(lattice,1,.3,.07);
    auto tree=std::make_shared<BoxTree<3>>(Eigen::Vector3d::Zero(),Eigen::Vector3d::Ones(),1);
    ScreenedDislocationOptions options;options.coreType=CoreType::Cai;options.screened=false;
    options.coreWidth=.07;options.screenWidth=.3;options.interpolationOrder=5;
    options.periodicBasis=lattice;options.localImageShifts=periodic.imageShifts(2);
    const std::array<Eigen::Vector3d,4> vertices{Eigen::Vector3d(.2,.2,.4),Eigen::Vector3d(.6,.2,.4),Eigen::Vector3d(.6,.6,.4),Eigen::Vector3d(.2,.6,.4)};
    std::vector<helmholtzSegment::Segment> segments;
    for(int i=0;i<4;++i) { segments.push_back({vertices[i],vertices[(i+1)%4],Eigen::Vector3d(0,0,1)}); }
    DislocationTargetArrays<3> targets;targets.positions.append({.14,.68,.85});
    FMMStressEvaluator evaluator(std::make_shared<FMMManager>(),tree,targets,1,.3,options,segments);
    evaluator.evaluate();
    const double nodes[8]={-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    const double weights[8]={.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    const Eigen::Vector3d target(.14,.68,.85);
    Eigen::Matrix<double,6,1> reference=Eigen::Matrix<double,6,1>::Zero();
    for(int s=0;s<4;++s)
    {
        const Eigen::Vector3d chord=vertices[(s+1)%4]-vertices[s];
        for(int j=0;j<8;++j)
        {
            Eigen::Matrix<double,9,1> q=Eigen::Matrix<double,9,1>::Zero();q.tail<3>()=chord*(.5*weights[j]);
            reference+=periodic.value(target-vertices[s]-.5*(nodes[j]+1)*chord)*q;
        }
    }
    const auto actual=evaluator.stressAt(target);Eigen::Matrix<double,6,1> six;
    six<<actual(0,0),actual(0,1),actual(0,2),actual(1,1),actual(1,2),actual(2,2);
    const double error=(six-reference).norm()/reference.norm();
    std::cout<<"Segment-integrated periodic stress relative="<<error<<std::endl;
    require(error<3.e-3,"Periodic segment stress/exterior moment integration mismatch");
}
int main()
{
    try
    {
        Kokkos::ScopeGuard guard;
        Eigen::Matrix3d skew;skew<<1,.2,.1,.1,1.1,.15,0,.1,.9;
        const Eigen::Vector3d x(.17,.22,.31);
        Eigen::Matrix3d D;D<<.7,.1,0,.1,1.4,.05,0,.05,2.;
        for(int d=1;d<=3;++d)
        {
            const Eigen::MatrixXd A=skew.leftCols(d);
            for(bool stress:{false,true})
            {
                auto one=stress?CaiPeriodicKernel::stress(A,1,.3,.07,1.e-10,1.5):CaiPeriodicKernel::concentration(A,D,.07,1.e-10,1.5);
                auto two=stress?CaiPeriodicKernel::stress(A,1,.3,.07,1.e-12,2):CaiPeriodicKernel::concentration(A,D,.07,1.e-12,2);
                const auto reference=one.value(x);
                const double error=(reference-two.value(x)).norm()/reference.norm();
                std::cout<<"rank="<<d<<" stress="<<stress<<" split invariance="<<error<<std::endl;
                require(error<1.e-8,"Periodic kernel depends on numerical Ewald split");
                for(int axis=0;axis<d;++axis)
                { require((reference-one.value(x+A.col(axis))).norm()<1.e-9*reference.norm(),"Kernel is not periodic along lattice vector"); }
                if(d==1)
                {
                    const Eigen::Vector3d y(.41,.36,.12);
                    Eigen::MatrixXd sum=Eigen::MatrixXd::Zero(reference.rows(),reference.cols());
                    for(int n=-2000;n<=2000;++n) { sum+=one.freeSpace(x-n*A.col(0))-one.freeSpace(y-n*A.col(0)); }
                    const Eigen::MatrixXd px=one.value(x),py=one.value(y);
                    const Eigen::MatrixXd exact=px-py;
                    std::cout<<"image sum relative="<<(sum-exact).norm()/exact.norm()<<std::endl;
                    require((sum-exact).norm()<1.e-6*exact.norm(),"Singly periodic neutral field disagrees with converged image sum");
                }
            }
            const Eigen::MatrixXd aligned=Eigen::Matrix3d::Identity().leftCols(d);
            auto scalar=HelmholtzDiffusionFamily(D,.07,.3,CoreType::Cai,false);
            fmm(scalar,scalar.periodicKernel(aligned,1.e-10),aligned);
            const CaiStressKernelFamily stress(1,.3,.07,.3);
            fmm(stress,stress.periodicKernel(aligned,1.e-10),aligned);
        }
        segmentStress();
        std::cout<<"PASS: Cai periodic stress/diffusion, partial periodicity, Ewald invariance, root M2L reuse and source compatibility\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;return 1; }
}
