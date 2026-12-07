/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_FMMContext_H_
#define model_FMMContext_H_
#include <FMM/BoxTree.h>
#include <FMM/FMMManager.h>
#include <string>
namespace model
{
    enum class MultipoleMode { none, ewaldFMM, FMM };

    // Shared geometry and host registry for independently registered physics kernels.
    template<int dim>
    struct FMMContext
    {
        using Vector = typename BoxTree<dim>::Vector;
        const std::shared_ptr<FMMManager> manager=std::make_shared<FMMManager>();
        const MultipoleMode multipoleMode;
        bool usesFMM() const { return multipoleMode != MultipoleMode::none; }
        bool usesEwaldFMM() const { return multipoleMode == MultipoleMode::ewaldFMM; }
        const int interpolationOrder;
        const bool m2lUseSVD;
        const double m2lSVDTolerance;
        const std::size_t translationCacheBytes; // Per interaction; excludes work buffers.
        const unsigned fmmTreeDepth;
        const std::shared_ptr<BoxTree<dim>> boxTree;
        FMMContext(const Vector& lower, const Vector& upper, const std::string& inputFile,
                   const Eigen::Matrix<double,dim,Eigen::Dynamic>& periodicBasis=Eigen::Matrix<double,dim,Eigen::Dynamic>(dim,0),
                   const std::map<std::size_t,Vector>& points={});
        FMMContext(const FMMContext&) = delete;
        FMMContext& operator=(const FMMContext&) = delete;
    };
    extern template struct FMMContext<1>;
    extern template struct FMMContext<2>;
    extern template struct FMMContext<3>;
}
#endif
