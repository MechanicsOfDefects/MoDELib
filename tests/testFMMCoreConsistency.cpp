#include <FMM/KokkosFMMInteraction.h>
#include <FMM/CaiStressKernelFamily.h>
#include <FMM/HelmholtzStressKernelFamily.h>
#include <FMM/HelmholtzDiffusionKernel.h>
#include <iostream>
using namespace model;
void require(bool condition,const char* message)
{
    if(!condition) { throw std::runtime_error(message); }
}
template<class Family> void check(const Family& family,const PeriodicGreenKernel& periodic)
{
    double q[Family::sourceComponents];
    for(int c=0;c<Family::sourceComponents;++c) { q[c]=.17*(c+1); }
    for(double distance:{.02,.3,3.,30.})
    {
        const Eigen::Vector3d r(distance,.31*distance,-.27*distance);
        double full[Family::fieldComponents]={},near[Family::fieldComponents]={},far[Family::fieldComponents]={};
        family.fullKernel().add(r.data(),q,full);
        family.withNearKernel([&](const auto& kernel) { kernel.add(r.data(),q,near); });
        family.withFarKernel([&](const auto& kernel) { kernel.add(r.data(),q,far); });
        Eigen::Map<Eigen::Matrix<double,Family::sourceComponents,1>> strength(q);
        const Eigen::VectorXd reference=periodic.freeSpace(r)*strength;
        for(int c=0;c<Family::fieldComponents;++c)
        {
            require(full[c]==near[c] && full[c]==far[c],"Unsplit near/far changed the selected core");
            require(std::abs(full[c]-reference(c))<1e-10*reference.norm(),"Periodic and local physical kernels differ");
        }
    }
}
int main()
{
    try
    {
        Kokkos::ScopeGuard guard;
        auto tree=std::make_shared<BoxTree<3>>(Eigen::Vector3d::Zero(),Eigen::Vector3d::Ones(),1);
        const Eigen::Matrix3d D=Eigen::Vector3d(.7,1.1,1.9).asDiagonal();
        for(int rank=1;rank<=3;++rank)
        {
            const Eigen::MatrixXd lattice=Eigen::Matrix3d::Identity().leftCols(rank);
            const CaiStressKernelFamily cai(1,.3,.04,.16,false);
            const HelmholtzStressKernelFamily helmholtz(1,.3,.04,.16,false);
            check(cai,cai.periodicKernel(lattice,1e-10));
            check(helmholtz,helmholtz.periodicKernel(lattice,1e-10));
            for(auto core:{CoreType::Cai,CoreType::Helmholtz})
            {
                const HelmholtzDiffusionFamily diffusion(D,.04,.16,core,false);
                check(diffusion,diffusion.periodicKernel(lattice,1e-10));
            }
            for(bool stress:{false,true})
            {
                const auto kernel=[&](CoreType core,double width)
                {
                    return stress?PeriodicGreenKernel::stress(lattice,1,.3,width,1e-10,2,core):
                        PeriodicGreenKernel::concentration(lattice,D,width,1e-10,2,core);
                };
                auto c=kernel(CoreType::Cai,.04),h=kernel(CoreType::Helmholtz,.04),wide=kernel(CoreType::Cai,.08);
                const auto images=c.imageShifts(2);
                const auto cm=c.rootOperator(*tree,2,images),hm=h.rootOperator(*tree,2,images),wm=wide.rootOperator(*tree,2,images);
                require(cm->dense.allFinite() && hm->dense.allFinite(),"Nonfinite physical-core closure");
                require(cm!=hm && cm!=wm,"Periodic cache lost core type or width");
                require((cm->dense-hm->dense).norm()>1e-8*cm->dense.norm(),"Periodic closure lost core dependence");
                require((cm->dense-wm->dense).norm()>1e-8*cm->dense.norm(),"Periodic closure lost core-width dependence");
                require(cm==c.rootOperator(*tree,2,images),"Physical-core closure cache not reused");
            }
        }
        bool rejected=false;
        try { PeriodicGreenKernel::stress(Eigen::Matrix3d::Identity(),1,.3,0); }
        catch(const std::invalid_argument&) { rejected=true; }
        require(rejected,"Singular classical core is still accepted");
        std::cout<<"PASS: Cai and Helmholtz near/far/periodic core consistency, anisotropic diffusion and core-specific caches\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;return 1; }
}
