#ifndef MODEL_PERIODIC_EVOLUTION_VALIDATION_H
#define MODEL_PERIODIC_EVOLUTION_VALIDATION_H
#include <DislocationDynamics/LazarStressParticleKernel.h>
// This fixture has isolated loops: seam subdivision must not change their
// auxiliary physical spline, hence must not change tangent or line tension.
inline void validateEvolutionSeamCurvature(const DislocationNetwork<3>& dn)
{
    std::size_t pieces=0;
    double maximumError=0.0;
    for(const auto& entry:dn.networkLinks())
    {
        const auto segment=entry.second.lock();
        if(segment->hasZeroBurgers()) { continue; }
        for(const auto* link:segment->loopLinks())
        {
            if(!link->source->isPeriodicSubdivision() && !link->sink->isPeriodicSubdivision()) { continue; }
            const auto* a=link->source->isPeriodicSubdivision()?link->source->periodicPrev():link->source.get();
            const auto* b=link->sink->isPeriodicSubdivision()?link->sink->periodicNext():link->sink.get();
            const Eigen::Vector3d chord=b->get_P()-a->get_P();
            const CatmullRomSplineSegment<3> parent(a->periodicPrev()->get_P(),a->get_P(),b->get_P(),b->periodicNext()->get_P());
            const auto piece=link->spline();
            for(double u:{0.01,0.25,0.5,0.75,0.99})
            {
                const Eigen::Vector3d point=(1-u)*link->source->get_P()+u*link->sink->get_P();
                const double parentU=(point-a->get_P()).dot(chord)/chord.squaredNorm();
                const double error=(piece.get_rll(u)-parent.get_rll(parentU)).norm();
                maximumError=std::max(maximumError,error);
                require(std::isfinite(error) && error<1.e-10,"Periodic seam subdivision changed curvature");
                require((piece.get_rl(u)-parent.get_rl(parentU)).norm()<1.e-10,"Periodic seam subdivision changed tangent");
            }
            ++pieces;
        }
    }
    std::cout<<"EVOLUTION seam spline pieces="<<pieces<<" maximum curvature error="<<maximumError<<std::endl;
}
// Independent straight-line quadrature and converged image sums at off-line probes.
// This tests the live, cached production stress evaluator after geometry changes.
inline void validateEvolutionStress(DislocationNetwork<3>& dn,const fs::path& folder)
{
    const auto& base=dn.ddBase;
    require(base.periodicLatticeBasis.cols()==1,"Evolution stress reference expects rank 1");
    const auto tree=base.fmmContext->boxTree;
    const std::vector<Eigen::Vector3d> probes{{.11,.31,.61},{.43,.67,.37},{.87,.53,.56},{.98,.45,.43}};
    Eigen::MatrixXd fmm(probes.size(),6);
    for(std::size_t i=0;i<probes.size();++i)
    {
        const Eigen::Matrix3d s=dn.DislocationNetwork<3>::stress(tree->physical(probes[i]),nullptr,nullptr,nullptr);
        fmm.row(i)<<s(0,0),s(0,1),s(0,2),s(1,1),s(1,2),s(2,2);
    }
    const CaiStressParticleKernel cai(base.poly.mu,base.poly.nu,2);
    const LazarStressParticleKernel<LazarPart::full> helmholtz(base.poly.mu,base.poly.nu,2,8);
    const auto sum=[&](int images,int order)
    {
        const SegmentGaussRule rule(order);
        Eigen::MatrixXd result=Eigen::MatrixXd::Zero(probes.size(),6);
#pragma omp parallel for schedule(static)
        for(std::size_t i=0;i<probes.size();++i)
        {
            const Eigen::Vector3d x=tree->physical(probes[i]);
            Eigen::Matrix<long double,6,1> total=Eigen::Matrix<long double,6,1>::Zero();
            for(int image=-images;image<=images;++image)
            {
                const Eigen::Vector3d shift=image*base.periodicLatticeBasis.col(0);
                for(const auto& item:dn.networkLinks())
                {
                    const auto link=item.second.lock();
                    if(link->hasZeroBurgers()) { continue; }
                    const Eigen::Vector3d chord=link->chord();
                    for(std::size_t j=0;j<rule.x.size();++j)
                    {
                        const Eigen::Vector3d r=x+shift-link->source->get_P()-.5*(1+rule.x[j])*chord;
                        double q[9],s[6]={};
                        for(int a=0;a<3;++a)
                        {
                            for(int b=0;b<3;++b) { q[3*a+b]=.5*rule.w[j]*link->burgers()[a]*chord[b]; }
                        }
                        if(dn.multipoleSettings.coreType==CoreType::Cai) { cai.addSymmetric(r.data(),q,s); }
                        else { helmholtz.addSymmetric(r.data(),q,s); }
                        for(int k=0;k<6;++k) { total[k]+=s[k]; }
                    }
                }
            }
            result.row(i)=total.cast<double>();
        }
        return result;
    };
    const Eigen::MatrixXd a=sum(64,16),b=sum(128,16),c=sum(256,16),fine=sum(256,32);
    const double r1=std::pow(128.5/64.5,2),r2=std::pow(256.5/128.5,2);
    const Eigen::MatrixXd e1=(r1*b-a)/(r1-1),e2=(r2*c-b)/(r2-1);
    const double reference=(e2-e1).norm()/e2.norm(),quadrature=(fine-c).norm()/fine.norm();
    // Frobenius tensor norm: count off-diagonal components twice.
    const auto norm=[](Eigen::MatrixXd v)
    { v.col(1)*=std::sqrt(2.);v.col(2)*=std::sqrt(2.);v.col(4)*=std::sqrt(2.);return v.norm(); };
    const double error=norm(fmm-e2)/norm(e2);
    std::ofstream(folder/"stress_accuracy.csv")<<"relative_L2,reference_change,quadrature_change\n"<<std::setprecision(17)<<error<<','<<reference<<','<<quadrature<<'\n';
    std::cout<<"EVOLUTION stress error="<<error<<" reference="<<reference<<" quadrature="<<quadrature<<std::endl;
    require(fmm.allFinite() && std::isfinite(error),"Nonfinite evolution stress");
    require(reference<1.e-6 && quadrature<1.e-8,"Evolution stress reference is not converged");
    require(error<.01,"Evolution stress differs from converged direct reference");
}
#endif
