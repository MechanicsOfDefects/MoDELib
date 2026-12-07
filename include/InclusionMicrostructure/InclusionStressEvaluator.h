/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_InclusionStressEvaluator_H_
#define model_InclusionStressEvaluator_H_
#include <InclusionMicrostructure/EshelbyInclusionBase.h>
#include <FMM/FMMContext.h>
namespace model
{
    // Finite-domain, whole-inclusion sources. Each source is owned once, at its
    // deepest enclosing level. Separate level plans reuse the shared FMM engine.
    // Serial preparation publishes locals for subsequent parallel read-only queries.
    class InclusionStressEvaluator
    {
        struct Impl;
        std::unique_ptr<Impl> impl_;
    public:
        using Sources=std::vector<std::shared_ptr<EshelbyInclusionBase<3>>>;
        InclusionStressEvaluator(std::shared_ptr<FMMManager>,std::shared_ptr<const BoxTree<3>>,
            const Sources&,int order,std::size_t cacheBytes,bool svd=false,double svdTolerance=1.e-6,
            const Eigen::MatrixXd& periodicBasis=Eigen::MatrixXd(3,0));
        ~InclusionStressEvaluator();
        bool matches(const BoxTree<3>&,const Sources&) const;
        void registerTargets(const std::vector<Eigen::Vector3d>&);
        bool hasTarget(const Eigen::Vector3d&) const;
        Eigen::Matrix3d stressAt(const Eigen::Vector3d&) const;
        // -1 means protruding beyond the root: compact M2L/direct paths, no ordinary M2L.
        const std::vector<int>& sourceLevels() const;
        std::size_t targetBuildCount() const;
        std::size_t directSourceCount(const Eigen::Vector3d&) const;
        std::size_t compactM2LSourceCount(const Eigen::Vector3d&) const;
    };
}
#endif
