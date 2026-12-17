#include <FMM/PeriodicGreenKernel.h>
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#include <array>
#include <complex>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
namespace model
{
    namespace
    {
        constexpr double pi=3.14159265358979323846;
        double integrate(const std::function<double(double)>& f)
        {
            const auto recurse=[&](auto&& self,double a,double b,double fa,double fm,double fb,double whole,double tolerance,int depth)->double
            {
                const double m=(a+b)*.5,l=f((a+m)*.5),r=f((m+b)*.5);
                const double left=(m-a)*(fa+4*l+fm)/6,right=(b-m)*(fm+4*r+fb)/6;
                const double error=left+right-whole;
                if(std::abs(error)<=15*tolerance) { return left+right+error/15; }
                if(depth==0) { throw std::runtime_error("Periodic Green-function integral did not converge"); }
                return self(self,a,m,fa,l,fm,left,tolerance*.5,depth-1)+self(self,m,b,fm,r,fb,right,tolerance*.5,depth-1);
            };
            const double a=f(0),m=f(.5),b=f(1),whole=(a+4*m+b)/6;
            return recurse(recurse,0.,1.,a,m,b,whole,1.e-12,24);
        }
        std::vector<Eigen::Vector3d> shifts(const Eigen::MatrixXd& basis,int radius)
        {
            std::vector<Eigen::Vector3d> result;
            const int d=basis.cols();
            for(int z=(d>2?-radius:0);z<=(d>2?radius:0);++z)
            { for(int y=(d>1?-radius:0);y<=(d>1?radius:0);++y)
            { for(int x=-radius;x<=radius;++x)
            {
                Eigen::VectorXd n(d);n(0)=x;
                if(d>1) { n(1)=y; } if(d>2) { n(2)=z; }
                result.push_back(basis*n);
            } } }
            return result;
        }
        struct Jet
        {
            std::array<double,4> c{};
            Jet(double value=0) { c[0]=value; }
            static Jet variable(double value) { Jet j(value);j.c[1]=1;return j; }
        };
        Jet operator+(Jet a,const Jet& b) { for(int n=0;n<4;++n) { a.c[n]+=b.c[n]; }return a; }
        Jet operator-(Jet a,const Jet& b) { for(int n=0;n<4;++n) { a.c[n]-=b.c[n]; }return a; }
        Jet operator*(const Jet& a,const Jet& b)
        { Jet r;for(int n=0;n<4;++n) { for(int k=0;k<=n;++k) { r.c[n]+=a.c[k]*b.c[n-k]; } }return r; }
        Jet operator/(const Jet& a,const Jet& b)
        { Jet r;for(int n=0;n<4;++n) { r.c[n]=a.c[n];for(int k=1;k<=n;++k) { r.c[n]-=b.c[k]*r.c[n-k]; }r.c[n]/=b.c[0]; }return r; }
        Jet exponential(const Jet& a)
        { Jet r(std::exp(a.c[0]));for(int n=1;n<4;++n) { for(int k=1;k<=n;++k) { r.c[n]+=k*a.c[k]*r.c[n-k]/n; } }return r; }
        Jet erfcLinear(double x,double slope)
        {
            const double d=-2/std::sqrt(pi)*std::exp(-x*x);
            Jet r(std::erfc(x));r.c[1]=slope*d;r.c[2]=-slope*slope*x*d;
            r.c[3]=slope*slope*slope*(4*x*x-2)*d/6;return r;
        }
        Jet erfcxLinear(double x,double slope)
        {
            Jet r;
            if(x>8)
            {
                // Differentiate the asymptotic series directly; no subtraction
                // of nearly equal terms in derivatives of erfcx at large x.
                double coefficient=1/std::sqrt(pi);
                for(int k=0;k<16;++k)
                {
                    const int power=2*k+1;
                    double term=coefficient*std::pow(x,-power);
                    for(int n=0;n<4;++n)
                    {
                        if(n) { term*=-(power+n-1)*slope/(n*x); }
                        r.c[n]+=term;
                    }
                    coefficient*=-(2*k+1)*.5;
                }
            }
            else
            {
                r.c[0]=std::exp(x*x)*std::erfc(x);
                const double d1=2*x*r.c[0]-2/std::sqrt(pi),d2=2*r.c[0]+2*x*d1,d3=4*d1+2*x*d2;
                r.c[1]=slope*d1;r.c[2]=slope*slope*d2/2;r.c[3]=slope*slope*slope*d3/6;
            }
            return r;
        }
        Jet helmholtzRealPotential(double r,double ell,double eta)
        {
            const Jet x=Jet::variable(r),z=eta*x;
            const double s=1/(2*ell*eta);
            const Jet plus=exponential(Jet(-s*s)-z*z)*erfcxLinear(eta*r+s,eta);
            const Jet minus=exponential(Jet(-1/ell)*x)*erfcLinear(eta*r-s,eta);
            return (erfcLinear(eta*r,eta)-(plus+minus)*.5)/x;
        }
        std::array<double,27> radialThird(const Eigen::Vector3d& r,double B,double C)
        {
            std::array<double,27> T{};
            if(r.norm()==0) { return T; }
            const Eigen::Vector3d n=r.normalized();
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int k=0;k<3;++k)
            { T[9*i+3*j+k]=B*((i==j?n[k]:0)+(i==k?n[j]:0)+(j==k?n[i]:0))+C*n[i]*n[j]*n[k]; } } }
            return T;
        }
        std::array<double,27> helmholtzThird(const Eigen::Vector3d& r,double ell)
        {
            const double y=r.norm()/ell;
            double B=0,C=0;
            if(y<.1)
            {
                double coefficient=2,power=1;
                for(int n=1;n<=21;++n)
                {
                    coefficient*=-1./(n+1);
                    if(n>=3) { B+=n*(n-2)*coefficient*power;C+=n*(n-2)*(n-4)*coefficient*power;power*=y; }
                }
            }
            else
            {
                const double inv=1/y,i2=inv*inv,i4=i2*i2,e=std::exp(-y);
                B=-i2+6*i4-2*e*i2*(1+inv*(3+3*inv));
                C=3*i2-30*i4+2*e*inv*(1+inv*(6+inv*(15+15*inv)));
            }
            return radialThird(r,B/(ell*ell),C/(ell*ell));
        }
        Eigen::Matrix<double,6,9> stressMatrix(const std::array<double,27>& T,double mu,double nu)
        {
            Eigen::Vector3d D=Eigen::Vector3d::Zero();
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { D(i)+=T[9*i+3*j+j]; } }
            Eigen::Matrix<double,6,9> result;
            for(int column=0;column<9;++column)
            {
                Eigen::Matrix3d Q=Eigen::Matrix3d::Zero();Q(column/3,column%3)=1;
                Eigen::Vector3d c(Q(1,2)-Q(2,1),Q(2,0)-Q(0,2),Q(0,1)-Q(1,0));
                Eigen::Matrix3d v;
                for(int j=0;j<3;++j) { v.col(j)=D.cross(Q.col(j)); }
                int row=0;
                for(int i=0;i<3;++i) { for(int j=i;j<3;++j)
                {
                    double third=0;
                    for(int k=0;k<3;++k) { third+=T[9*i+3*j+k]*c(k); }
                    result(row++,column)=mu/(8*pi)*(v(i,j)+v(j,i))+mu/(4*pi*(1-nu))*(third-(i==j?c.dot(D):0));
                } }
            }
            return result;
        }
    }
    double PeriodicGreenKernel::gaussianWeight(double u) const
    {
        if(coreType_==CoreType::Cai) { return std::exp(-core_*core_*u*u); }
        if(u==0) { return 1; }
        const double x=1/(4*core_*core_*u*u);
        if(!stress_) { return -std::expm1(-x); }
        // Weight of A_ell=r+2*ell^2*(1-exp(-r/ell))/r.
        if(x<.1)
        {
            double term=x/2,sum=term;
            for(int n=2;n<=12;++n) { term*=-x/(n+1);sum+=term; }
            return sum;
        }
        return 1+std::expm1(-x)/x;
    }
    double PeriodicGreenKernel::realHelmholtzConcentration(double r) const
    {
        if(r/core_<.5 && eta_*r<.5)
        {
            const double full=r==0?1/core_:-std::expm1(-r/core_)/r;
            return full-2*eta_/std::sqrt(pi)*integrate([&](double z)
            { return gaussianWeight(eta_*z)*std::exp(-r*r*eta_*eta_*z*z); });
        }
        return helmholtzRealPotential(r,core_,eta_).c[0];
    }
    std::array<double,27> PeriodicGreenKernel::realHelmholtzStress(const Eigen::Vector3d& r) const
    {
        const double radius=r.norm();
        if(radius==0) { return {}; }
        if(radius/core_<.5 && eta_*radius<.5)
        {
            auto T=helmholtzThird(r,core_);
            const double I2=std::pow(eta_,3)*integrate([&](double z)
            { return z*z*gaussianWeight(eta_*z)*std::exp(-radius*radius*eta_*eta_*z*z); });
            const double I4=std::pow(eta_,5)*integrate([&](double z)
            { return z*z*z*z*gaussianWeight(eta_*z)*std::exp(-radius*radius*eta_*eta_*z*z); });
            const auto low=radialThird(r,-4*radius*I2/std::sqrt(pi),8*radius*radius*radius*I4/std::sqrt(pi));
            for(int i=0;i<27;++i) { T[i]-=low[i]; }return T;
        }
        const Jet x=Jet::variable(radius),z=eta_*x;
        const Jet A=x*erfcLinear(eta_*radius,eta_)-exponential(Jet(0)-z*z)/(eta_*std::sqrt(pi))
            +2*core_*core_*helmholtzRealPotential(radius,core_,eta_);
        const double B=2*A.c[2]/radius-A.c[1]/(radius*radius);
        const double C=6*A.c[3]-6*A.c[2]/radius+3*A.c[1]/(radius*radius);
        return radialThird(r,B,C);
    }
    PeriodicGreenKernel::PeriodicGreenKernel(const Eigen::MatrixXd& lattice,double core,double tolerance,bool stress,const Eigen::Matrix3d& diffusion,double mu,double nu,double ewaldScale,CoreType coreType)
        :lattice_(lattice),core_(core),mu_(mu),nu_(nu),tolerance_(tolerance),stress_(stress),coreType_(coreType)
    {
        if((coreType!=CoreType::Cai && coreType!=CoreType::Helmholtz) || lattice.rows()!=3 || lattice.cols()<1 || lattice.cols()>3 || !lattice.allFinite() ||
           !(core>0) || !std::isfinite(core) || !(tolerance>0 && tolerance<.01) ||
           !(ewaldScale>0) || !std::isfinite(ewaldScale))
        { throw std::invalid_argument("Invalid Periodic Green-function lattice/core/accuracy"); }
        if(stress)
        { if(!std::isfinite(mu) || mu<=0 || !std::isfinite(nu) || nu<=-1 || nu>=.5) { throw std::invalid_argument("Invalid periodic stress material"); } }
        else
        {
            if(!diffusion.allFinite() || !diffusion.isApprox(diffusion.transpose(),1.e-13))
            { throw std::invalid_argument("Periodic diffusion tensor must be SPD"); }
            Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> es(diffusion);
            if(es.info()!=Eigen::Success || es.eigenvalues().minCoeff()<=0)
            { throw std::invalid_argument("Periodic diffusion tensor must be SPD"); }
            const double d=std::exp(es.eigenvalues().array().log().mean());
            transform_=es.eigenvectors()*(d/es.eigenvalues().array()).sqrt().matrix().asDiagonal()*es.eigenvectors().transpose();
            factor_=1/(4*pi*d);
        }
        const Eigen::MatrixXd A=transform_*lattice;
        Eigen::JacobiSVD<Eigen::MatrixXd> svd(A,Eigen::ComputeThinU|Eigen::ComputeThinV);
        if(svd.singularValues().minCoeff()<1.e-10*svd.singularValues().maxCoeff())
        { throw std::invalid_argument("Degenerate periodic lattice"); }
        inverse_=(A.transpose()*A).inverse()*A.transpose();
        reciprocal_=2*pi*inverse_.transpose();projector_=Eigen::Matrix3d::Identity()-A*inverse_;
        if(lattice.cols()==3) { projector_.setZero(); }
        volume_=std::sqrt((A.transpose()*A).determinant());
        eta_=ewaldScale/svd.singularValues().minCoeff();
        const double tail=std::sqrt(-std::log(tolerance)+12);
        const double realRange=coreType_==CoreType::Helmholtz?
            std::max(tail/eta_,core_*(-std::log(tolerance)+12)):tail/eta_;
        realRadius_=std::ceil(realRange/svd.singularValues().minCoeff()+std::sqrt(double(lattice.cols()))*.5);
        Eigen::JacobiSVD<Eigen::MatrixXd> reciprocalSVD(reciprocal_);
        waveRadius_=std::ceil(2*eta_*tail/reciprocalSVD.singularValues().minCoeff());
        if(realRadius_>64 || waveRadius_>64) { throw std::runtime_error("Periodic lattice requires excessive Ewald work; reduce skew/anisotropy"); }
        realShifts_=shifts(A,realRadius_);waves_=shifts(reciprocal_,waveRadius_);
        const int rank=periodicRank();
        if(rank==3)
        {
            const double h2=eta_*eta_;
            waveIntegrals_.resize(waves_.size());
            for(std::size_t w=0;w<waves_.size();++w)
            {
                const double kk=waves_[w].squaredNorm();
                if(kk==0) { continue; }
                for(int n=0;n<(stress_?4:1);++n)
                {
                    const int power=stress_?2*n-rank-2:-rank;
                    const double scale=std::pow(eta_,stress_?2*n-rank-1:1-rank);
                    waveIntegrals_[w][n]=scale*integrate([&](double z)
                    { return z==0?0.:2*std::pow(z,power)*gaussianWeight(eta_*z)*std::exp(-kk/(4*h2*z*z)); });
                }
            }
            if(!stress_)
            {
                double meanIntegral=0;
                const double beta=core_*core_*h2;
                if(coreType_==CoreType::Cai && beta<1)
                {
                    // Integral exp(-beta/z) dz = exp(-beta)-beta*E1(beta).
                    // Avoid resolving a thin endpoint layer for small positive cores.
                    meanIntegral=1;
                    if(beta>0)
                    {
                        double term=1,sum=0;
                        for(int k=1;k<=40;++k)
                        {
                            term*=-beta/k;
                            sum+=term/k;
                        }
                        const double e1=-0.57721566490153286061-std::log(beta)-sum;
                        meanIntegral=std::exp(-beta)-beta*e1;
                    }
                }
                else
                {
                    meanIntegral=integrate([&](double z) { return z==0?0.:gaussianWeight(eta_/std::sqrt(z)); });
                }
                scalarConstant_=-factor_*pi/(volume_*h2)*meanIntegral;
            }
        }
        else if(!stress_)
        {
            // Fix the finite-part gauge independently of the numerical Ewald split.
            scalarConstant_=rank==1?2*factor_/volume_*std::log(eta_*volume_):
                -2*factor_*std::sqrt(pi)/(volume_*eta_);
        }
    }
    PeriodicGreenKernel PeriodicGreenKernel::stress(const Eigen::MatrixXd& A,double mu,double nu,double a,double tolerance,double ewaldScale,CoreType coreType)
    { return PeriodicGreenKernel(A,a,tolerance,true,Eigen::Matrix3d::Identity(),mu,nu,ewaldScale,coreType); }
    PeriodicGreenKernel PeriodicGreenKernel::concentration(const Eigen::MatrixXd& A,const Eigen::Matrix3d& D,double a,double tolerance,double ewaldScale,CoreType coreType)
    { return PeriodicGreenKernel(A,a,tolerance,false,D,1,.3,ewaldScale,coreType); }
    std::vector<Eigen::Vector3d> PeriodicGreenKernel::imageShifts(unsigned radius) const
    {
        if(radius>64) { throw std::invalid_argument("Explicit periodic neighborhood too large"); }
        return shifts(lattice_,radius);
    }
    Eigen::MatrixXd PeriodicGreenKernel::freeSpace(const Eigen::Vector3d& r) const
    {
        if(coreType_==CoreType::Helmholtz)
        {
            const double radius=(transform_*r).norm();
            if(!stress_) { return Eigen::MatrixXd::Constant(1,1,factor_*(radius==0?1/core_:-std::expm1(-radius/core_)/radius)); }
            return stressMatrix(helmholtzThird(r,core_),mu_,nu_);
        }
        if(!stress_) { return Eigen::MatrixXd::Constant(1,1,factor_/std::sqrt((transform_*r).squaredNorm()+core_*core_)); }
        const double R=std::sqrt(r.squaredNorm()+core_*core_),inv3=1/(R*R*R),inv5=inv3/(R*R);
        std::array<double,27> T;
        for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int k=0;k<3;++k)
        { T[9*i+3*j+k]=-inv3*((i==j?r(k):0)+(i==k?r(j):0)+(j==k?r(i):0))+3*inv5*r(i)*r(j)*r(k); } } }
        return stressMatrix(T,mu_,nu_);
    }
    Eigen::MatrixXd PeriodicGreenKernel::value(const Eigen::Vector3d& physicalR) const
    {
        if(!physicalR.allFinite()) { throw std::invalid_argument("Nonfinite periodic field point"); }
        const int d=periodicRank();
        Eigen::Vector3d r=transform_*physicalR;
        const Eigen::VectorXd winding=(inverse_*r).array().unaryExpr([](double x) { return std::floor(x+.5); });
        r-=transform_*lattice_*winding;
        const Eigen::Vector3d u=projector_*r,v=-2*u;
        const double c=u.squaredNorm(),h2=eta_*eta_;
        Eigen::MatrixXd result=Eigen::MatrixXd::Zero(fieldComponents(),sourceComponents());
        for(const auto& shift:realShifts_)
        {
            const Eigen::Vector3d x=r-shift;
            if(coreType_==CoreType::Helmholtz)
            {
                if(stress_) { result+=stressMatrix(realHelmholtzStress(x),mu_,nu_); }
                else { result(0,0)+=factor_*realHelmholtzConcentration(x.norm()); }
                continue;
            }
            const double R=std::sqrt(x.squaredNorm()+core_*core_),z=eta_*R;
            if(!stress_) { result(0,0)+=factor_*std::erfc(z)/R;continue; }
            const double g=std::sqrt(pi)*.5*std::erfc(z)+z*std::exp(-z*z);
            const double I0=g/(R*R*R),I1=(1.5*g+z*z*z*std::exp(-z*z))/std::pow(R,5);
            std::array<double,27> T;
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int k=0;k<3;++k)
            { T[9*i+3*j+k]=(-2*I0*((i==j?x(k):0)+(i==k?x(j):0)+(j==k?x(i):0))+4*I1*x(i)*x(j)*x(k))/std::sqrt(pi); } } }
            result+=stressMatrix(T,mu_,nu_);
        }
        for(std::size_t wave=0;wave<waves_.size();++wave)
        {
            const auto& k=waves_[wave];
            const double kk=k.squaredNorm();const bool zero=kk==0;
            if(d==3 && zero) { continue; }
            const double phase=k.dot(r);
            if(!stress_)
            {
                const double integral=d==3?waveIntegrals_[wave][0]:std::pow(eta_,1-d)*integrate([&](double z)
                {
                    if(z==0) { return zero && d==2?-2*(c+(coreType_==CoreType::Cai?core_*core_:0))*h2:0.; }
                    const double t=eta_*z;
                    const double regular=coreType_==CoreType::Cai?std::expm1(-(c+core_*core_)*t*t):
                        std::expm1(-c*t*t)-std::exp(-c*t*t-1/(4*core_*core_*t*t));
                    return 2*std::pow(z,-d)*(zero?regular:gaussianWeight(t)*std::exp(-c*t*t-kk/(4*t*t)));
                });
                result(0,0)+=factor_*std::pow(pi,(d-1)*.5)/volume_*std::cos(phase)*integral;
                continue;
            }
            std::array<double,4> J{};
            if(d==3) { J=waveIntegrals_[wave]; }
            for(int n=(d==3?4:(zero?2:0));n<4;++n)
            {
                const int power=2*n-d-2;
                J[n]=std::pow(eta_,2*n-d-1)*integrate([&](double z)
                {
                    if(z==0) { return zero && power==0?2.:0.; }
                    return 2*std::pow(z,power)*gaussianWeight(eta_*z)*std::exp(-c*h2*z*z-kk/(4*h2*z*z));
                });
            }
            const std::complex<double> imag(0,1),phaseFactor=std::exp(imag*phase)*(-std::pow(pi,(d-1)*.5)/(2*volume_));
            std::array<double,27> T;
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int l=0;l<3;++l)
            {
                const auto term=v(i)*v(j)*v(l)*J[3]+imag*(v(i)*v(j)*k(l)+v(i)*k(j)*v(l)+k(i)*v(j)*v(l))*J[2]
                    -(v(i)*k(j)*k(l)+k(i)*v(j)*k(l)+k(i)*k(j)*v(l))*J[1]-imag*k(i)*k(j)*k(l)*J[0]
                    -2.*(projector_(i,j)*(v(l)*J[2]+imag*k(l)*J[1])+projector_(i,l)*(v(j)*J[2]+imag*k(j)*J[1])+projector_(j,l)*(v(i)*J[2]+imag*k(i)*J[1]));
                T[9*i+3*j+l]=(phaseFactor*term).real();
            } } }
            result+=stressMatrix(T,mu_,nu_);
        }
        if(!stress_) { result(0,0)+=scalarConstant_; }
        return result;
    }
    std::shared_ptr<const FMMTranslationBlock> PeriodicGreenKernel::rootOperator(const BoxTree<3>& tree,int order,const std::vector<Eigen::Vector3d>& explicitShifts) const
    {
        if(order<2 || order>6 || explicitShifts.empty()) { throw std::invalid_argument("Invalid periodic root operator order/neighborhood"); }
        const Eigen::MatrixXd inverse=(lattice_.transpose()*lattice_).inverse()*lattice_.transpose();
        std::set<std::array<int,3>> included;
        for(const auto& shift:explicitShifts)
        {
            if(!shift.allFinite()) { throw std::invalid_argument("Nonfinite periodic neighborhood shift"); }
            const Eigen::VectorXd coordinates=inverse*shift;
            const Eigen::VectorXd integers=coordinates.array().round();
            if((coordinates-integers).norm()>1.e-10 || (lattice_*integers-shift).norm()>1.e-10*lattice_.norm() || integers.cwiseAbs().maxCoeff()>64)
            { throw std::invalid_argument("Explicit neighborhood shift is not a supported lattice translation"); }
            std::array<int,3> index{};
            for(int i=0;i<periodicRank();++i) { index[i]=int(integers(i)); }
            if(!included.insert(index).second) { throw std::invalid_argument("Duplicate periodic image would double count sources"); }
        }
        double diameter=0;
        for(int oct=0;oct<8;++oct)
        { diameter=std::max(diameter,(tree.basis()*Eigen::Vector3d((oct&1)?1:-1,(oct&2)?1:-1,(oct&4)?1:-1)).norm()); }
        Eigen::JacobiSVD<Eigen::MatrixXd> svd(lattice_);
        const int search=std::ceil(tree.admissibilityDistance(0)/svd.singularValues().minCoeff());
        if(search>64) { throw std::invalid_argument("Root/lattice geometry requires excessive explicit periodic neighborhood"); }
        for(const auto& shift:shifts(lattice_,search))
        {
            if(tree.admissible(shift,0)) { continue; }
            const Eigen::VectorXd n=inverse*shift;std::array<int,3> index{};
            for(int i=0;i<periodicRank();++i) { index[i]=int(std::round(n(i))); }
            if(!included.count(index)) { throw std::invalid_argument("Periodic exterior contains a non-admissible image; enlarge the explicit neighborhood"); }
        }
        std::vector<double> key{double(coreType_),double(stress_),double(periodicRank()),core_,mu_,nu_,factor_,eta_,tolerance_,double(order)};
        for(int j=0;j<lattice_.cols();++j) { for(int i=0;i<3;++i) { key.push_back(lattice_(i,j)); } }
        for(int j=0;j<3;++j) { for(int i=0;i<3;++i) { key.push_back(transform_(i,j));key.push_back(tree.basis()(i,j)); } }
        for(const auto& shift:explicitShifts)
        {
            if(!shift.allFinite()) { throw std::invalid_argument("Nonfinite periodic neighborhood shift"); }
            for(int i=0;i<3;++i) { key.push_back(shift(i)); }
        }
        return FMMTranslationCache::get({std::type_index(typeid(PeriodicGreenKernel)),key},[&]()
        {
            const int P=order*order*order;
            std::vector<Eigen::Vector3d> nodes(P);
            for(int j=0;j<P;++j)
            {
                Eigen::Vector3d x;
                const int indices[3]={j%order,(j/order)%order,j/(order*order)};
                for(int i=0;i<3;++i) { x(i)=.5*std::cos(pi*indices[i]/(order-1)); }
                nodes[j]=tree.basis()*x;
            }
            FMMTranslationBlock block;block.dense.resize(P*fieldComponents(),P*sourceComponents());
            std::map<std::array<double,3>,Eigen::MatrixXd> entries;
            for(int j=0;j<P;++j) { for(int a=0;a<P;++a)
            {
                const Eigen::Vector3d r=nodes[j]-nodes[a];
                const std::array<double,3> displacement{r(0),r(1),r(2)};
                auto found=entries.find(displacement);
                if(found==entries.end())
                {
                    Eigen::MatrixXd exterior=value(r);
                    for(const auto& shift:explicitShifts)
                    {
                        exterior-=freeSpace(r-shift);
                    }
                    found=entries.emplace(displacement,std::move(exterior)).first;
                }
                block.dense.block(j*fieldComponents(),a*sourceComponents(),fieldComponents(),sourceComponents())=found->second;
            } }
            return block;
        });
    }
}
