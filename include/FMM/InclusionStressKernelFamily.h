#include <cfloat> // Kokkos reduction identities require the floating-point limit macros.
/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_InclusionStressKernelFamily_H_
#define model_InclusionStressKernelFamily_H_
#include <FMM/FMMKernelFamilyBase.h>
#include <Kokkos_Core.hpp>
#include <array>
#include <cmath>
#include <stdexcept>
namespace model
{
    // Stress from a volume element of uniform polarization tau=C:eigenstrain.
    // Components are xx,xy,xz,yy,yz,zz (physical shear, not engineering shear).
    // This is the second derivative of the isotropic Kelvin displacement Green
    // function, used ONLY outside the source-containing near boxes.
    struct InclusionStressKernel
    {
        double nu;
        static constexpr int translationComponents=4;
        std::array<double,1> translationKey() const { return {nu}; }
        KOKKOS_INLINE_FUNCTION void prepareTranslation(const double* r,double* d) const
        {
            const double inv=1/Kokkos::sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]);
            for(int c=0;c<3;++c) { d[c]=r[c]*inv; }
            d[3]=3*inv*inv*inv/(8*3.14159265358979323846*(1-nu));
        }
        KOKKOS_INLINE_FUNCTION void applyTranslation(const double* d,const double* q,double* out) const
        {
            const double t[3][3]={{q[0],q[1],q[2]},{q[1],q[3],q[4]},{q[2],q[4],q[5]}};
            double tn[3]={};
            for(int i=0;i<3;++i) { for(int j=0;j<3;++j) { tn[i]+=t[i][j]*d[j]; } }
            const double tr=q[0]+q[3]+q[5],nn=tn[0]*d[0]+tn[1]*d[1]+tn[2]*d[2];
            int c=0;
            for(int i=0;i<3;++i) { for(int j=i;j<3;++j)
            {
                out[c++]+=d[3]*(2*(1-2*nu)/3*t[i][j]+2*nu*(tn[i]*d[j]+tn[j]*d[i])
                    +(i==j?(1-2*nu)*(nn-tr/3):0)+(tr-5*nn)*d[i]*d[j]);
            } }
        }
        KOKKOS_INLINE_FUNCTION void add(const double* r,const double* q,double* out) const
        { double d[4];prepareTranslation(r,d);applyTranslation(d,q,out); }
    };
    class InclusionStressKernelFamily:public FMMKernelFamilyBase<InclusionStressKernelFamily>
    {
        InclusionStressKernel kernel_;
    public:
        static constexpr int sourceComponents=6,fieldComponents=6;
        explicit InclusionStressKernelFamily(double nu):FMMKernelFamilyBase(false),kernel_{nu}
        {
            if(!std::isfinite(nu)||nu<=-1||nu>=.5) { throw std::invalid_argument("Invalid inclusion Poisson ratio"); }
        }
        auto fullKernel() const { return kernel_; }
        auto shortKernel() const { return kernel_; }
        auto longKernel() const { return kernel_; }
        double searchRadius(double r) const { return r; }
    };
}
#endif
