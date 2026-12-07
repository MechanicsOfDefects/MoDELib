#include <FMM/FMMTranslationCache.h>
#include <Eigen/SVD>
#include <map>
#include <mutex>
#include <future>
#include <cmath>
#include <stdexcept>
namespace model
{
    namespace
    {
        struct Entry { std::shared_ptr<const FMMTranslationBlock> block; };
        struct Cache
        {
            std::mutex mutex;
            std::map<FMMTranslationCache::Key,Entry> entries;
            std::map<FMMTranslationCache::Key,std::size_t> sizes;
            std::map<FMMTranslationCache::Key,std::shared_future<std::shared_ptr<const FMMTranslationBlock>>> pending;
            std::size_t hits=0,misses=0,bytes=0,generation=0;
        };
        Cache& cache() { static Cache value; return value; }
    }
    std::shared_ptr<const FMMTranslationBlock> FMMTranslationCache::get(const Key& key,const std::function<FMMTranslationBlock()>& build,std::size_t maxBytes)
    {
        for(const double v:key.second)
        {
            if(!std::isfinite(v)) { throw std::invalid_argument("Nonfinite FMM translation cache key"); }
        }
        auto& c=cache();
        using Block=std::shared_ptr<const FMMTranslationBlock>;
        std::shared_future<Block> future;
        std::shared_ptr<std::promise<Block>> promise;
        std::size_t generation;
        {
            std::lock_guard<std::mutex> lock(c.mutex);
            generation=c.generation;
            const auto known=c.sizes.find(key);
            if(known!=c.sizes.end() && known->second>maxBytes)
            {
                ++c.hits;
                return {};
            }
            const auto found=c.entries.find(key);
            if(found!=c.entries.end())
            {
                ++c.hits;
                if(found->second.block->bytes()>maxBytes) { return {}; }
                return found->second.block;
            }
            const auto pending=c.pending.find(key);
            if(pending!=c.pending.end())
            {
                ++c.hits;
                future=pending->second;
            }
            else
            {
                promise=std::make_shared<std::promise<Block>>();
                future=promise->get_future().share();
                c.pending.emplace(key,future);
            }
        }
        Block block;
        if(promise)
        {
            try
            {
                // Independent keys can build concurrently. Same-key callers wait
                // on one future without holding the global cache mutex.
                block=std::make_shared<const FMMTranslationBlock>(build());
                {
                    std::lock_guard<std::mutex> lock(c.mutex);
                    if(generation==c.generation)
                    {
                        ++c.misses;
                        if(c.sizes.size()>=16384) { c.sizes.clear(); }
                        c.sizes[key]=block->bytes();
                        if(block->bytes()<=maxBytes && c.entries.emplace(key,Entry{block}).second)
                        {
                            c.bytes+=block->bytes();
                        }
                        // Publish before removing the pending entry, including
                        // rejected blocks, so waiters can apply their own budget.
                        promise->set_value(block);
                        c.pending.erase(key);
                    }
                    else
                    {
                        promise->set_value(block);
                    }
                }
            }
            catch(...)
            {
                const auto error=std::current_exception();
                std::lock_guard<std::mutex> lock(c.mutex);
                promise->set_exception(error);
                if(generation==c.generation) { c.pending.erase(key); }
                std::rethrow_exception(error);
            }
        }
        else
        {
            block=future.get();
            if(block->bytes()<=maxBytes)
            {
                std::lock_guard<std::mutex> lock(c.mutex);
                if(generation==c.generation && c.entries.emplace(key,Entry{block}).second)
                {
                    c.bytes+=block->bytes();
                }
            }
        }
        if(block->bytes()>maxBytes) { return {}; }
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
        c.entries.clear(); c.sizes.clear(); c.pending.clear(); ++c.generation; c.bytes=c.hits=c.misses=0;
    }
}
