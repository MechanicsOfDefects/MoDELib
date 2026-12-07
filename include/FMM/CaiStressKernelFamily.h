/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_CaiStressKernelFamily_H_
#define model_CaiStressKernelFamily_H_
#include <FMM/FMMKernelFamilyBase.h>
#include <array>
#include <FMM/CaiPeriodicKernel.h>
#include <DislocationDynamics/CaiStressParticleKernel.h>
namespace model
{
    struct FMMCaiStressKernel : CaiStressParticleKernel
    {
        using CaiStressParticleKernel::CaiStressParticleKernel;
        static constexpr int translationComponents=7;
        std::array<double,3> translationKey() const
        { return {a2,first,second}; }
        KOKKOS_INLINE_FUNCTION void prepareTranslation(const double* r,double* data) const
        {
            for(int i=0;i<3;++i) { data[i]=r[i]; }
            const double inv=1.0/Kokkos::sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]+a2);
            const double inv3=inv*inv*inv,inv5=inv3*inv*inv;
            data[3]=first*(2*inv3+3*a2*inv5);
            data[4]=-second*inv3;
            data[5]=3*second*inv5;
            data[6]=second*(inv3+3*a2*inv5);
        }
        KOKKOS_INLINE_FUNCTION void applyTranslation(const double* data,const double* Q,double* out) const
        {
            const double x=data[0],y=data[1],z=data[2];
            const double cx=Q[5]-Q[7],cy=Q[6]-Q[2],cz=Q[1]-Q[3];
            const double dot=cx*x+cy*y+cz*z;
            const double f=data[3],g=data[4],e=data[5]*dot,d=data[6]*dot;
            out[0]+=2*f*(y*Q[6]-z*Q[3])+2*g*cx*x+e*x*x+d;
            out[1]+=f*(y*Q[7]-z*Q[4]+z*Q[0]-x*Q[6])+g*(cx*y+cy*x)+e*x*y;
            out[2]+=f*(y*Q[8]-z*Q[5]+x*Q[3]-y*Q[0])+g*(cx*z+cz*x)+e*x*z;
            out[3]+=2*f*(z*Q[1]-x*Q[7])+2*g*cy*y+e*y*y+d;
            out[4]+=f*(z*Q[2]-x*Q[8]+x*Q[4]-y*Q[1])+g*(cy*z+cz*y)+e*y*z;
            out[5]+=2*f*(x*Q[5]-y*Q[2])+2*g*cz*z+e*z*z+d;
        }

        KOKKOS_INLINE_FUNCTION void add(const double* r,const double* q,double* out) const
        { addSymmetric(r,q,out); }
        KOKKOS_INLINE_FUNCTION double distance(const double* r) const
        { return Kokkos::sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]); }
    };
    // Full-kernel FMM only. The generic interaction requires all three accessors;
    // no Cai Ewald decomposition is implied by these interface placeholders.
    class CaiStressKernelFamily : public FMMKernelFamilyBase<CaiStressKernelFamily>
    {
        FMMCaiStressKernel kernel_;
    public:
        static constexpr int sourceComponents=9,fieldComponents=6;
        CaiStressKernelFamily(double mu,double nu,double a,double,bool split=false):FMMKernelFamilyBase<CaiStressKernelFamily>(false),kernel_(mu,nu,a) { if(split) { throw std::invalid_argument("Cai has no Ewald split"); } }
        CaiPeriodicKernel periodicKernel(const Eigen::MatrixXd& lattice,double tolerance) const
        {
            return CaiPeriodicKernel::stress(lattice,-8*3.14159265358979323846*kernel_.first,
                1+2*kernel_.first/kernel_.second,std::sqrt(kernel_.a2),tolerance);
        }
        auto fullKernel() const { return kernel_; }
        auto longKernel() const { return kernel_; }
        auto shortKernel() const { return kernel_; }
        double searchRadius(double cutoff) const { return cutoff; }
    };
}
#endif
