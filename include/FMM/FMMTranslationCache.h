/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_FMMTranslationCache_H_
#define model_FMMTranslationCache_H_
#include <Eigen/Core>
#include <functional>
#include <memory>
#include <typeindex>
#include <vector>
#include <limits>
namespace model
{
    // Immutable host data, independent of particle geometry and Kokkos lifetimes.
    struct FMMTranslationBlock
    {
        Eigen::MatrixXd dense,left,right;
        bool compressed() const { return right.size()!=0; }
        std::size_t bytes() const { return sizeof(double)*(dense.size()+left.size()+right.size()); }
    };
    struct FMMTranslationCacheStats
    {
        std::size_t hits=0,misses=0,bytes=0,entries=0,compressedEntries=0;
    };
    class FMMTranslationCache
    {
    public:
        using Key=std::pair<std::type_index,std::vector<double>>;
        static std::shared_ptr<const FMMTranslationBlock> get(const Key&,const std::function<FMMTranslationBlock()>&,std::size_t maxBytes=std::numeric_limits<std::size_t>::max());
        static FMMTranslationBlock factor(Eigen::MatrixXd,double tolerance);
        static FMMTranslationCacheStats stats();
        // Removes retained entries; active plans keep their immutable shared blocks.
        static void clear();
        static void erase(const Key&);
    };
}
#endif
