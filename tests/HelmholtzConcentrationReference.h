#ifndef MODEL_HELMHOLTZ_CONCENTRATION_REFERENCE_H
#define MODEL_HELMHOLTZ_CONCENTRATION_REFERENCE_H
#include <DislocationDynamics/StraightDislocationSegmentMoments.h>
#include <DislocationDynamics/StraightDislocationSegmentCai.h>
// Independent of the production Chebyshev tables and periodic Green evaluator.
// Integrates physical Helmholtz G=(1-exp(-rho/ell))/(4*pi*d*rho).
class HelmholtzConcentrationReference
{
    Eigen::Matrix3d inverse_,metric_;
    double determinant_,d_,ell_;
    model::SegmentGaussRule low_{8},high_{16};
public:
    HelmholtzConcentrationReference(const Eigen::Matrix3d& D,double ell):
        inverse_(D.inverse()),metric_(std::cbrt(D.determinant())*inverse_),
        determinant_(D.determinant()),d_(std::cbrt(determinant_)),ell_(ell) {}
    Eigen::Vector2d integrals(const Eigen::Vector3d& p0,const Eigen::Vector3d& p1,const Eigen::Vector3d& x,double tolerance=2.e-13) const
    {
        const Eigen::Vector3d chord=p1-p0,r=x-p0;
        const double length=chord.norm(),a=chord.dot(inverse_*chord);
        const double u=std::clamp(chord.dot(inverse_*r)/a,0.,1.);
        const Eigen::Vector3d closest=r-u*chord;
        if(closest.dot(metric_*closest)>3600*ell_*ell_)
        {
            // Here the omitted Yukawa term is <exp(-60) times each positive
            // Coulomb shape integral. This is below reference roundoff, not
            // a production classical-tail approximation.
            return length/(4*std::numbers::pi*std::sqrt(a*determinant_))*
                model::caiSegmentConcentrationShapeIntegrals(a,-2*r.dot(inverse_*chord),r.dot(inverse_*r));
        }
        const auto gauss=[&](double lo,double hi,const model::SegmentGaussRule& rule)
        {
            Eigen::Vector2d result=Eigen::Vector2d::Zero();
            for(std::size_t i=0;i<rule.x.size();++i)
            {
                const double t=.5*((hi+lo)+(hi-lo)*rule.x[i]);
                const Eigen::Vector3d delta=r-t*chord;
                const double rho=std::sqrt(std::max(0.,delta.dot(metric_*delta)));
                const double g=rho==0?1/ell_:-std::expm1(-rho/ell_)/rho;
                result+=rule.w[i]*g*Eigen::Vector2d(1-t,t);
            }
            return (result*(.5*(hi-lo)*length/(4*std::numbers::pi*d_))).eval();
        };
        const auto adaptive=[&](auto&& self,double lo,double hi,int depth)->Eigen::Vector2d
        {
            const Eigen::Vector2d fine=gauss(lo,hi,high_),coarse=gauss(lo,hi,low_);
            if((fine-coarse).norm()<=tolerance*fine.norm()) { return fine; }
            if(depth==24) { throw std::runtime_error("Helmholtz reference line quadrature did not converge"); }
            const double mid=.5*(lo+hi);
            return self(self,lo,mid,depth+1)+self(self,mid,hi,depth+1);
        };
        Eigen::Vector2d result=Eigen::Vector2d::Zero();
        if(u>0) { result+=adaptive(adaptive,0,u,0); }
        if(u<1) { result+=adaptive(adaptive,u,1,0); }
        return result;
    }
};
#endif
