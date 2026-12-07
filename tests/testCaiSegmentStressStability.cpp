#include <cfloat>
#include <DislocationDynamics/StraightDislocationSegmentCai.h>
#include <DislocationDynamics/CaiStressParticleKernel.h>
#include <random>
#include <iostream>
#include <iomanip>
using namespace model;
int main()
{
    try
    {
        constexpr double mu=1,nu=.31,core=2;
        const double prefactor=mu/(4*std::numbers::pi*(1-nu));
        const CaiStressParticleKernel kernel(mu,nu,core);
        std::vector<double> nodes(64),weights(64);
        for(int i=0;i<64;++i)
        {
            double z=std::cos(std::numbers::pi*(i+.75)/64.5),derivative=0;
            for(int iteration=0;iteration<30;++iteration)
            {
                double a=1,b=0;
                for(int j=1;j<=64;++j) { const double old=b;b=a;a=((2*j-1)*z*b-(j-1)*old)/j; }
                derivative=64*(z*a-b)/(z*z-1);
                const double delta=a/derivative;z-=delta;
                if(std::abs(delta)<1.e-15) { break; }
            }
            nodes[i]=z;weights[i]=2/((1-z*z)*derivative*derivative);
        }
        std::mt19937 rng(71);std::normal_distribution<double> normal;
        double maxQuadrature=0,maxLegacy=0,maxReversal=0,maxConcentration=0;
        const Eigen::Matrix3d D=(Eigen::Vector3d(2,.5,3)).asDiagonal();
        const Eigen::Matrix3d invD=D.inverse();
        for(int trial=0;trial<30;++trial)
        {
            const Eigen::Vector3d p0(normal(rng),normal(rng),normal(rng));
            const Eigen::Vector3d t=Eigen::Vector3d(normal(rng),normal(rng),normal(rng)).normalized();
            const Eigen::Vector3d b(normal(rng),normal(rng),normal(rng)),bc=b.cross(t);
            const Eigen::Vector3d side=t.unitOrthogonal();
            for(const double length:{1.e-5,1.,10.})
            {
                const Eigen::Vector3d p1=p0+length*t;
                for(const double axial:{-1.e6,-1.e4,-100.,-1.,0.,1.,100.,1.e4,1.e6})
                {
                    const Eigen::Vector3d x=p0+axial*t+.7*side;
                    const Eigen::Matrix3d actual=caiSegmentStress<double>(p0,p1,x,b,t,bc,core*core,1-nu,prefactor);
                    double six[6]={};
                    Eigen::Vector2d cReference=Eigen::Vector2d::Zero();
                    for(int j=0;j<64;++j)
                    {
                        const Eigen::Vector3d r=x-(p0+.5*(nodes[j]+1)*length*t);
                        double q[9];
                        for(int a=0;a<3;++a) { for(int k=0;k<3;++k) { q[3*a+k]=b[a]*t[k]*length*.5*weights[j]; } }
                        kernel.addSymmetric(r.data(),q,six);
                        const double u=.5*(nodes[j]+1);
                        const double g=length*.5*weights[j]/(4*std::numbers::pi*std::sqrt(D.determinant())*std::sqrt(r.dot(invD*r)+core*core/std::cbrt(D.determinant())));
                        cReference+=g*Eigen::Vector2d(1-u,u);
                    }
                    Eigen::Matrix3d reference;reference<<six[0],six[1],six[2],six[1],six[3],six[4],six[2],six[4],six[5];
                    const double error=(actual-reference).norm()/reference.norm();maxQuadrature=std::max(maxQuadrature,error);
                    const Eigen::Matrix3d reverse=caiSegmentStress<double>(p1,p0,x,-b,-t,bc,core*core,1-nu,prefactor);
                    maxReversal=std::max(maxReversal,(actual-reverse).norm()/actual.norm());
                    const Eigen::Vector2d cActual=caiSegmentConcentrationIntegrals(D,core,p0,p1,x);
                    maxConcentration=std::max(maxConcentration,(cActual-cReference).norm()/cReference.norm());
                    if(error>2.e-9) { throw std::runtime_error("Stable segment stress disagrees with particle quadrature"); }
                    if(length>=1 && std::abs(axial)<=1)
                    {
                        const Eigen::Matrix<double,6,1> old=prefactor*(caiSegmentEndpointStress<double>(p1-x,b,t,bc,core*core,1-nu)-caiSegmentEndpointStress<double>(p0-x,b,t,bc,core*core,1-nu));
                        Eigen::Matrix<double,6,1> now;now<<actual(0,0),actual(0,1),actual(0,2),actual(1,1),actual(1,2),actual(2,2);
                        maxLegacy=std::max(maxLegacy,(now-old).norm()/now.norm());
                    }
                }
            }
        }
        if(maxLegacy>1.e-10 || maxReversal>2.e-9 || maxConcentration>2.e-9) { throw std::runtime_error("Cai stress near-field or orientation regression"); }
        std::cout<<std::setprecision(12)<<"PASS Cai segment stability: quadrature="<<maxQuadrature<<", near legacy="<<maxLegacy<<", concentration="<<maxConcentration<<", reversal="<<maxReversal<<'\n';
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 1; }
}
