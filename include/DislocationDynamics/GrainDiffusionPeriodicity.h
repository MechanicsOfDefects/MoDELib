#ifndef model_GrainDiffusionPeriodicity_H_
#define model_GrainDiffusionPeriodicity_H_
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <FMM/ShiftedBoxNeighbors.h>
#include <ClusterDynamics/ClusterDynamicsBase.h>
namespace model
{
    // A seam between different grains is a Dirichlet GB, not a periodic tie
    // for the grain's diffusion problem. Keep only same-grain seam generators.
    template<class Base>
    std::map<std::size_t,Eigen::MatrixXd> grainDiffusionPeriodicBases(const Base& base)
    {
        std::map<std::size_t,Eigen::MatrixXd> result;
        for(const auto& grain:base.poly.grains) { result.emplace(grain.first,Eigen::MatrixXd(3,0)); }
        for(const auto& entry:base.mesh.periodicSimplexPairs())
        {
            const auto source=entry.first->parents().begin()->second->region->regionID;
            const auto target=entry.second.partner->parents().begin()->second->region->regionID;
            if(source!=target) { continue; }
            auto& basis=result.at(source);
            const Eigen::Vector3d shift=entry.second.shift;
            if(basis.cols())
            {
                const Eigen::VectorXd coefficients=basis.colPivHouseholderQr().solve(shift);
                if((basis*coefficients-shift).norm()<1.e-10*shift.norm())
                {
                    if((coefficients-coefficients.array().round().matrix()).norm()>1.e-8)
                    { throw std::runtime_error("Grain periodic seams require lattice-basis reduction"); }
                    continue;
                }
            }
            basis.conservativeResize(3,basis.cols()+1);
            basis.col(basis.cols()-1)=shift;
        }
        return result;
    }
    template<class Base>
    void configureGrainDiffusionPeriodicity(const Base& base,ScreenedDislocationOptions& options)
    {
        if(!base.periodicLatticeBasis.cols()) { return; }
        if(options.screened)
        { throw std::runtime_error("Periodic concentration/climb FMM requires unsplit FMM kernels"); }
        if(!base.clusterDynamics().useClusterDynamicsFEM)
        { throw std::runtime_error("Periodic concentration/climb FMM requires the FEM boundary correction"); }
        options.grainPeriodicBases=grainDiffusionPeriodicBases(base);
        for(const auto& entry:options.grainPeriodicBases)
        {
            if(entry.second.cols()==3)
            { throw std::runtime_error("Diffusion grain connects in all three periodic directions; this topology is not supported"); }
        }
    }
}
#endif
