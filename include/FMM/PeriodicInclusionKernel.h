#ifndef model_PeriodicInclusionKernel_H_
#define model_PeriodicInclusionKernel_H_
#include <FMM/InclusionStressKernelFamily.h>
#include <Eigen/Dense>
#include <complex>
#include <set>
#include <functional>
namespace model
{
    // Classical polarization kernel, periodized by an exact Gaussian Ewald split.
    // No physical core is introduced. Rank 3 selects zero mean stress; rank 1/2
    // retain free-space behavior in the nonperiodic directions.
    class PeriodicInclusionKernel
    {
        using V=Eigen::Vector3d;
        using M=Eigen::Matrix3d;
        using Tensor=std::array<double,81>;
        using Op=Eigen::Matrix<double,6,6>;
        static constexpr double pi=3.14159265358979323846;
        Eigen::MatrixXd lattice_,inverse_,reciprocal_;
        M projector_;
        double nu_,eta_,volume_;
        std::vector<V> real_,waves_;
        static double integral(const std::function<double(double)>& f)
        {
            const auto recurse=[&](auto&& self,double a,double b,double fa,double fm,double fb,double whole,double tol,int depth)->double
            {
                const double m=(a+b)/2,fl=f((a+m)/2),fr=f((m+b)/2);
                const double l=(m-a)*(fa+4*fl+fm)/6,r=(b-m)*(fm+4*fr+fb)/6,d=l+r-whole;
                if(std::abs(d)<=15*tol) { return l+r+d/15; }
                if(depth==0) { throw std::runtime_error("Periodic inclusion Ewald quadrature did not converge"); }
                return self(self,a,m,fa,fl,fm,l,tol/2,depth-1)+self(self,m,b,fm,fr,fb,r,tol/2,depth-1);
            };
            const double a=f(0),m=f(.5),b=f(1);
            return recurse(recurse,0.,1.,a,m,b,(a+4*m+b)/6,1e-12,24);
        }
        static std::vector<V> latticePoints(const Eigen::MatrixXd& basis,int n)
        {
            std::vector<V> result;const int d=basis.cols();
            for(int z=d==3?-n:0;z<=(d==3?n:0);++z) { for(int y=d>=2?-n:0;y<=(d>=2?n:0);++y) { for(int x=-n;x<=n;++x)
            { Eigen::VectorXd v(d);v[0]=x;if(d>=2) { v[1]=y; }if(d==3) { v[2]=z; }result.push_back(basis*v); } } }
            return result;
        }
        static void radial(Tensor& t,const V& r,double a,double b,double c)
        {
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int k=0;k<3;++k) { for(int l=0;l<3;++l)
            {
                t[27*i+9*j+3*k+l]+=a*((i==j&&k==l)+(i==k&&j==l)+(i==l&&j==k))
                    +b*((i==j?r[k]*r[l]:0)+(i==k?r[j]*r[l]:0)+(i==l?r[j]*r[k]:0)
                       +(j==k?r[i]*r[l]:0)+(j==l?r[i]*r[k]:0)+(k==l?r[i]*r[j]:0))
                    +c*r[i]*r[j]*r[k]*r[l];
            } } } }
        }
        Op contract(const Tensor& t) const
        {
            M h=M::Zero();
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { for(int k=0;k<3;++k) { h(i,j)+=t[27*i+9*j+3*k+k]; } } }
            Op result;int col=0;
            for(int a=0;a<3;++a) { for(int b=a;b<3;++b)
            {
                M tau=M::Zero();tau(a,b)=1;tau(b,a)=1;
                M value=-(1-nu_)*(tau*h+h*tau)-nu_*(tau.cwiseProduct(h)).sum()*M::Identity();
                for(int i=0;i<3;++i) { for(int j=0;j<3;++j)
                { value(i,j)+=t[27*i+9*j+3*a+b]+(a==b?0:t[27*i+9*j+3*b+a]); } }
                int row=0;for(int i=0;i<3;++i) { for(int j=i;j<3;++j) { result(row++,col)=value(i,j)/(8*pi*(1-nu_)); } }++col;
            } }
            return result;
        }
        std::array<double,3> lowIntegrals(double r) const
        {
            const double z=eta_*r,zz=z*z;std::array<double,3> result{};
            for(int n=1;n<=3;++n)
            {
                if(zz<.5)
                {
                    double term=1,sum=1./(2*n+1);
                    for(int k=1;k<24;++k) { term*=-zz/k;sum+=term/(2*n+2*k+1); }
                    result[n-1]=std::pow(eta_,2*n+1)*sum;
                }
                else
                {
                    double full=std::sqrt(pi)/(2*r),high=full*std::erfc(z);
                    for(int j=1;j<=n;++j)
                    { full*=(2*j-1)/(2*r*r);high=(2*j-1)*high/(2*r*r)+std::pow(eta_,2*j-1)*std::exp(-zz)/(2*r*r); }
                    result[n-1]=full-high;
                }
            }
            return result;
        }
    public:
        PeriodicInclusionKernel(const Eigen::MatrixXd& lattice,double nu,double tolerance=1e-10,double scale=2)
            :lattice_(lattice),nu_(nu)
        {
            if(lattice.rows()!=3||lattice.cols()<1||lattice.cols()>3||!lattice.allFinite()||!(nu>-1&&nu<.5)||!(tolerance>0&&tolerance<.01)||!(scale>0)||!std::isfinite(scale))
            { throw std::invalid_argument("Invalid periodic inclusion lattice/material/accuracy"); }
            const Eigen::JacobiSVD<Eigen::MatrixXd> svd(lattice);
            const double minimum=svd.singularValues().minCoeff();
            if(minimum<1e-10*svd.singularValues().maxCoeff()) { throw std::invalid_argument("Degenerate periodic inclusion lattice"); }
            inverse_=(lattice.transpose()*lattice).inverse()*lattice.transpose();reciprocal_=2*pi*inverse_.transpose();
            projector_=M::Identity()-lattice*inverse_;if(lattice.cols()==3) { projector_.setZero(); }
            volume_=std::sqrt((lattice.transpose()*lattice).determinant());eta_=scale/minimum;
            const double tail=std::sqrt(-std::log(tolerance)+14);
            const int nr=int(std::ceil(tail/(eta_*minimum)+std::sqrt(double(lattice.cols()))/2));
            const int nk=int(std::ceil(2*eta_*tail/Eigen::JacobiSVD<Eigen::MatrixXd>(reciprocal_).singularValues().minCoeff()));
            if(nr>64||nk>64) { throw std::invalid_argument("Periodic inclusion lattice too skewed"); }
            real_=latticePoints(lattice,nr);waves_=latticePoints(reciprocal_,nk);
        }
        Op freeSpace(const V& r) const
        {
            if(r.squaredNorm()==0) { throw std::invalid_argument("Singular inclusion point kernel"); }
            Op result;const InclusionStressKernel kernel{nu_};
            for(int c=0;c<6;++c) { double q[6]={},out[6]={};q[c]=1;kernel.add(r.data(),q,out);for(int i=0;i<6;++i) { result(i,c)=out[i]; } }
            return result;
        }
        Op exterior(const V& physical,const std::vector<V>& explicitShifts) const
        {
            if(!physical.allFinite()) { throw std::invalid_argument("Nonfinite periodic inclusion displacement"); }
            const int d=lattice_.cols();const V winding=lattice_*(inverse_*physical).array().round().matrix();
            const V r=physical-winding,u=projector_*r,v=-2*u;Tensor t{};
            auto index=[&](const V& x) { const Eigen::VectorXd n=inverse_*x;std::array<long,3> a{};for(int i=0;i<d;++i) { a[i]=std::lround(n[i]); }return a; };
            std::set<std::array<long,3>> included,visited;
            for(const auto& shift:explicitShifts)
            {
                if(!shift.allFinite()) { throw std::invalid_argument("Nonfinite explicit inclusion image"); }
                const Eigen::VectorXd n=inverse_*shift;
                if((lattice_*n.array().round().matrix()-shift).norm()>1e-10*std::max(1.,lattice_.norm()) || !included.insert(index(shift-winding)).second)
                { throw std::invalid_argument("Duplicate or nonlattice explicit inclusion image"); }
            }
            for(const auto& shift:real_)
            {
                const V x=r-shift;const double radius=x.norm();const auto id=index(shift);visited.insert(id);
                if(included.count(id))
                { const auto I=lowIntegrals(radius);radial(t,x,4*I[0]/std::sqrt(pi),-8*I[1]/std::sqrt(pi),16*I[2]/std::sqrt(pi)); }
                else
                {
                    if(radius==0) { throw std::invalid_argument("Periodic exterior omitted a touching image"); }
                    const double rr=radius*radius,e=std::exp(-eta_*eta_*rr);
                    double I=std::sqrt(pi)*std::erfc(eta_*radius)/(2*radius);std::array<double,3> high{};
                    for(int n=1;n<=3;++n) { I=(2*n-1)*I/(2*rr)+std::pow(eta_,2*n-1)*e/(2*rr);high[n-1]=I; }
                    radial(t,x,-4*high[0]/std::sqrt(pi),8*high[1]/std::sqrt(pi),-16*high[2]/std::sqrt(pi));
                }
            }
            for(const auto& shift:explicitShifts)
            { if(!visited.count(index(shift-winding))) { const V x=physical-shift;const double rr=x.squaredNorm(),inv=1/std::sqrt(rr);radial(t,x,inv/rr,-3*inv/(rr*rr),15*inv/(rr*rr*rr)); } }
            const double open2=u.squaredNorm(),h2=eta_*eta_;
            using C=std::complex<double>;const C imag(0,1);
            for(const auto& k:waves_)
            {
                const double kk=k.squaredNorm();const bool zero=kk==0;if(d==3&&zero) { continue; }
                std::array<double,5> J{};
                if(d==3)
                { const double b=kk/4,a=b/h2;J[0]=(a+1)*std::exp(-a)/(b*b); }
                else
                {
                    for(int n=zero?2:0;n<5;++n)
                    {
                        const int power=2*n-d-2;
                        J[n]=std::pow(eta_,2*n-d-1)*integral([&](double z)
                        { if(z==0) { return zero&&power==0?2.:0.; }return 2*std::pow(z,power)*std::exp(-open2*h2*z*z-kk/(4*h2*z*z)); });
                    }
                }
                const C phase=std::exp(imag*k.dot(r))*(-std::pow(pi,(d-1)*.5)/(2*volume_));
                for(int i=0;i<3;++i) { for(int j=i;j<3;++j) { for(int a=j;a<3;++a) { for(int b=a;b<3;++b)
                {
                    std::array<int,4> ix{i,j,a,b};C sum=0;
                    if(d==3) { sum=k[i]*k[j]*k[a]*k[b]*J[0]; }
                    else
                    {
                    for(int mask=0;mask<16;++mask)
                    { C product=1;int n=0;for(int c=0;c<4;++c) { if(mask&(1<<c)) { product*=v[ix[c]];++n; }else { product*=imag*k[ix[c]]; } }sum+=product*J[n]; }
                    for(int c=0;c<4;++c) { for(int e=c+1;e<4;++e)
                    {
                        int other[2],n=0;for(int f=0;f<4;++f) { if(f!=c&&f!=e) { other[n++]=ix[f]; } }
                        const int x=other[0],y=other[1];
                        sum-=2*projector_(ix[c],ix[e])*(v[x]*v[y]*J[3]+imag*(v[x]*k[y]+k[x]*v[y])*J[2]-k[x]*k[y]*J[1]);
                    } }
                    sum+=4*(projector_(i,j)*projector_(a,b)+projector_(i,a)*projector_(j,b)+projector_(i,b)*projector_(j,a))*J[2];
                    }
                    const double value=(phase*sum).real();
                    do { t[27*ix[0]+9*ix[1]+3*ix[2]+ix[3]]+=value; }while(std::next_permutation(ix.begin(),ix.end()));
                } } } }
            }
            Op result=contract(t);
            // The periodic displacement Green tensor gives mean stress -<tau>.
            // Add <tau> so inclusion stress has zero mean; applied loading is separate.
            if(d==3) { result+=Op::Identity()/volume_; }
            return result;
        }
    };
}
#endif
