#include <FMM/FMMTranslationCache.h>
#include <Eigen/SVD>
#include <map>
#include <mutex>
#include <cmath>
#include <stdexcept>
namespace model
{
    namespace
    {
        struct Entry { std::shared_ptr<const FMMTranslationBlock> block; std::size_t age; };
        struct Cache
        {
            std::mutex mutex;
            std::map<FMMTranslationCache::Key,Entry> entries;
            std::map<FMMTranslationCache::Key,std::size_t> sizes;
            std::size_t hits=0,misses=0,bytes=0,clock=0;
        };
        Cache& cache() { static Cache value; return value; }
        constexpr std::size_t budget=512u*1024u*1024u;
    }
    std::shared_ptr<const FMMTranslationBlock> FMMTranslationCache::get(const Key& key,const std::function<FMMTranslationBlock()>& build,std::size_t maxBytes)
    {
        for(const double v:key.second)
        {
            if(!std::isfinite(v)) { throw std::invalid_argument("Nonfinite FMM translation cache key"); }
        }
        auto& c=cache();
        // Setup is serialized so two simultaneous plan builds never duplicate an SVD.
        std::lock_guard<std::mutex> lock(c.mutex);
        const auto known=c.sizes.find(key);
        if(known!=c.sizes.end() && known->second>maxBytes)
        {
            ++c.hits;
            return {};
        }
        auto found=c.entries.find(key);
        if(found!=c.entries.end())
        {
            ++c.hits; found->second.age=++c.clock;
            if(found->second.block->bytes()>maxBytes) { return {}; }
            return found->second.block;
        }
        auto block=std::make_shared<const FMMTranslationBlock>(build());
        ++c.misses;
        if(c.sizes.size()>=16384) { c.sizes.clear(); }
        c.sizes[key]=block->bytes();
        if(block->bytes()>maxBytes) { return {}; }
        if(block->bytes()<=budget)
        {
            while(c.bytes+block->bytes()>budget && !c.entries.empty())
            {
                auto victim=c.entries.begin();
                for(auto it=c.entries.begin();it!=c.entries.end();++it)
                {
                    if(it->second.age<victim->second.age) { victim=it; }
                }
                c.bytes-=victim->second.block->bytes(); c.entries.erase(victim);
            }
            c.entries.emplace(key,Entry{block,++c.clock}); c.bytes+=block->bytes();
        }
        return block;
    }
    FMMTranslationBlock FMMTranslationCache::factor(Eigen::MatrixXd matrix,double tolerance)
    {
        if(!matrix.allFinite() || !std::isfinite(tolerance) || tolerance<0 || tolerance>=1)
        { throw std::invalid_argument("Invalid M2L matrix or SVD tolerance"); }
        FMMTranslationBlock result;
        if(tolerance>0 && matrix.squaredNorm()>0)
        {
            Eigen::BDCSVD<Eigen::MatrixXd> svd(matrix,Eigen::ComputeThinU|Eigen::ComputeThinV);
            if(svd.info()!=Eigen::Success) { throw std::runtime_error("M2L SVD failed"); }
            const auto& sigma=svd.singularValues();
            const double limit=tolerance*tolerance*sigma.squaredNorm();
            double tail=0; Eigen::Index rank=sigma.size();
            while(rank>0 && tail+sigma(rank-1)*sigma(rank-1)<=limit)
            { --rank; tail+=sigma(rank)*sigma(rank); }
            // Require at least 20% arithmetic/storage saving; otherwise retain dense GEMM.
            if(rank>0 && rank*(matrix.rows()+matrix.cols())<0.8*matrix.size())
            {
                result.left=svd.matrixU().leftCols(rank)*sigma.head(rank).asDiagonal();
                result.right=svd.matrixV().leftCols(rank).transpose();
                return result;
            }
        }
        result.dense=std::move(matrix); return result;
    }
    FMMTranslationCacheStats FMMTranslationCache::stats()
    {
        auto& c=cache(); std::lock_guard<std::mutex> lock(c.mutex);
        std::size_t compressed=0;
        for(const auto& item:c.entries)
        {
            if(item.second.block->compressed()) { ++compressed; }
        }
        return {c.hits,c.misses,c.bytes,c.entries.size(),compressed};
    }
    void FMMTranslationCache::erase(const Key& key)
    {
        auto& c=cache();std::lock_guard<std::mutex> lock(c.mutex);
        const auto found=c.entries.find(key);
        if(found!=c.entries.end()) { c.bytes-=found->second.block->bytes();c.entries.erase(found); }
    }
    void FMMTranslationCache::clear()
    {
        auto& c=cache(); std::lock_guard<std::mutex> lock(c.mutex);
        c.entries.clear(); c.sizes.clear(); c.bytes=c.hits=c.misses=c.clock=0;
    }
}
