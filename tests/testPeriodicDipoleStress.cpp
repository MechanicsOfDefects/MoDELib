#include <FMM/CaiPeriodicKernel.h>
#include <FMM/ShiftedBoxNeighbors.h>
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <Kokkos_Core.hpp>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <numbers>
using namespace model;
namespace
{
    constexpr double a=.025,nu=.3,height=.3;
    void require(bool ok,const char* message)
    {
        if(!ok) { throw std::runtime_error(message); }
    }
    // Infinite straight Cai edge dislocation: t=e_z, b=b e_x.
    // Obtained by integrating the regularized stress density over z in R:
    // integral R_a^-3 dz=2/B, integral R_a^-5 dz=4/(3 B^2), B=x*x+y*y+a*a.
    Eigen::Matrix3d infiniteEdge(double x,double y,double b)
    {
        const double B=x*x+y*y+a*a;
        const double c=b/(2*std::numbers::pi*(1-nu)*B*B);
        Eigen::Matrix3d stress=Eigen::Matrix3d::Zero();
        stress(0,0)=-c*y*(3*x*x+y*y+3*a*a);
        stress(1,1)=c*y*(x*x-y*y-a*a);
        stress(0,1)=stress(1,0)=c*x*(x*x-y*y+a*a);
        stress(2,2)=-2*c*nu*y*(x*x+y*y+2*a*a);
        return stress;
    }
    Eigen::Matrix3d infiniteDipole(double s)
    {
        return infiniteEdge(-s,-height/2,1)+infiniteEdge(s,height/2,-1);
    }
    double wrap(double x) { return x-std::floor(x+.5); }
    Eigen::MatrixXd lattice(int rank)
    {
        Eigen::MatrixXd A(3,rank);
        A.col(0)=Eigen::Vector3d::UnitZ();
        if(rank>1) { A.col(1)=Eigen::Vector3d::UnitX(); }
        if(rank>2) { A.col(2)=Eigen::Vector3d::UnitY(); }
        return A;
    }
    struct Dipole
    {
        std::shared_ptr<BoxTree<3>> tree;
        ScreenedDislocationOptions options;
        std::shared_ptr<FMMManager> manager=std::make_shared<FMMManager>();
        int rank;
        Dipole(int rankIn):rank(rankIn)
        {
            const Eigen::Vector3d half(rank==1?.75:.5,.5,.5);
            tree=std::make_shared<BoxTree<3>>(-half,half,2);
            options.coreType=CoreType::Cai;options.screened=false;
            options.coreWidth=a;options.interpolationOrder=6;
            options.periodicBasis=lattice(rank);
            options.localImageShifts=explicitFMMImageNeighborhood(*tree,options.periodicBasis);
        }
        Eigen::Matrix3d stress(double s)
        {
            const double x=rank==1?s:wrap(s);
            const double other=rank==1?-s:wrap(-s);
            // Both oriented +z; opposite Burgers vectors give zero net Burgers
            // content. Each segment closes through the z-periodic boundary.
            const std::vector<helmholtzSegment::Segment> segments{
                {{x,height/2,-.5},{x,height/2,.5},{1,0,0}},
                {{other,-height/2,-.5},{other,-height/2,.5},{-1,0,0}}};
            DislocationTargetArrays<3> targets;targets.positions.append({0,0,0});
            FMMStressEvaluator evaluator(manager,tree,
                targets,1,nu,options,segments);
            evaluator.evaluate();
            return evaluator.stressAt(Eigen::Vector3d::Zero());
        }
    };
}
int main(int argc,char** argv)
{
    Kokkos::ScopeGuard guard(argc,argv);
    try
    {
        std::ofstream csv;
        if(argc>1) { csv.open(argv[1]);csv<<"rank,glide,xx,xy,yy,zz,reference_xx,reference_xy,reference_yy,reference_zz\n";csv<<std::setprecision(17); }
        for(int rank=1;rank<=3;++rank)
        {
            Dipole dipole(rank);
            double error2=0,reference2=0,maxStress=0;
            for(double s:{-.6,-.5,-.4,-.25,-.1,0.,.1,.25,.4,.5,.6})
            {
                const Eigen::Matrix3d actual=dipole.stress(s);
                maxStress=std::max(maxStress,actual.norm());
                Eigen::Matrix3d reference=Eigen::Matrix3d::Zero();
                if(rank<3)
                {
                    const int images=rank==1?0:4096;
                    for(int n=-images;n<=images;++n)
                    {
                        reference+=infiniteEdge(-s-n,-height/2,1)+infiniteEdge(s-n,height/2,-1);
                    }
                    error2+=(actual-reference).squaredNorm();reference2+=reference.squaredNorm();
                }
                if(csv)
                {
                    csv<<rank<<','<<s<<','<<actual(0,0)<<','<<actual(0,1)<<','<<actual(1,1)<<','<<actual(2,2);
                    if(rank<3) { csv<<','<<reference(0,0)<<','<<reference(0,1)<<','<<reference(1,1)<<','<<reference(2,2); }
                    else { csv<<",nan,nan,nan,nan"; }
                    csv<<'\n';
                }
            }
            if(rank<3)
            {
                const double error=std::sqrt(error2/reference2);
                std::cout<<"Dipole rank="<<rank<<" relative L2="<<error<<std::endl;
                require(error<5.e-4,"Periodic dipole differs from infinite-line reference");
            }
            if(rank>1)
            {
                const Eigen::Matrix3d first=dipole.stress(.17),period=dipole.stress(1.17),half=dipole.stress(.67);
                require((period-first).norm()<1.e-10*maxStress,"Center stress does not repeat after a full glide period");
                require((half-first).norm()>1.e-3*maxStress,"This geometry unexpectedly has half-period center stress");
                for(double epsilon:{1.e-3,1.e-5,1.e-7})
                {
                    const Eigen::Matrix3d before=dipole.stress(.5-epsilon),after=dipole.stress(.5+epsilon);
                    const double jump=(after-before).norm()/maxStress;
                    std::cout<<"Dipole rank="<<rank<<" crossing epsilon="<<epsilon
                             <<", discrepancy="<<jump<<std::endl;
                    if(epsilon<1.e-4)
                    {
                        // Numerical continuity within the interpolation error,
                        // not a claim of exact continuity of the approximate FMM.
                        require(jump<1.e-3,"Dipole stress jumps above the interpolation tolerance at a periodic crossing");
                    }
                }
                std::cout<<"Dipole rank="<<rank<<" half-period difference="<<(half-first).norm()/maxStress<<std::endl;
            }
        }
        std::cout<<"PASS: infinite Cai dipole, periodic glide and boundary crossing\n";
    }
    catch(const std::exception& error)
    {
        std::cerr<<error.what()<<'\n';return 1;
    }
}
