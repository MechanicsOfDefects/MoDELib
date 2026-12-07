/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_TestParticleSnapshot_H_
#define model_TestParticleSnapshot_H_
#if defined(MODELIB_TEST_EVALUATOR_KOKKOS) || defined(MODELIB_BENCHMARK_KOKKOS) ||                                     \
    defined(MODELIB_FIELD_EVALUATOR_KOKKOS)
#define MODELIB_TEST_PARTICLE_KOKKOS
#endif
#include <cfloat>
#ifdef MODELIB_TEST_PARTICLE_KOKKOS
#include <Kokkos_Core.hpp>
#endif
#include "DislocationFieldBuffers.h"
#include <FMM/BoxParticleIndex.h>
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <memory>
namespace model
{
    template <int dim> class DislocationNetwork;
    // Test-only particle reference data. Never used by production DD evaluators.
    template <int dim> class TestParticleSnapshot
    {
        struct State;
        struct Device;
        const DislocationNetwork<dim> &network_;
        const std::shared_ptr<BoxTree<dim>> tree_;
        std::unique_ptr<State> state_;
        std::unique_ptr<Device> device_;

      public:
        struct Timings
        {
            double samplingMilliseconds, assignmentMilliseconds;
        };
        TestParticleSnapshot(const DislocationNetwork<dim> &, std::shared_ptr<BoxTree<dim>>);
        ~TestParticleSnapshot();
        TestParticleSnapshot(const TestParticleSnapshot &) = delete;
        TestParticleSnapshot &operator=(const TestParticleSnapshot &) = delete;
        Timings rebuild(double sourceDensity, double targetDensity, DislocationTargetPurpose);
        bool hasSnapshot() const;
        const DislocationFieldBuffers<dim> &buffers() const;
        const BoxParticleIndex<dim> &leafIndex() const;
        const BoxTree<dim> &tree() const;
        static bool kokkosEnabled();
        // Lazy device allocation. Caller owns Kokkos lifetime: releaseDevice()
        // (or destroy the network) before finalizing Kokkos.
        void upload();
        void releaseDevice();
        void clear();
    };

} // namespace model

#include <Utilities/ParallelFor.h>
#ifdef MODELIB_TEST_PARTICLE_KOKKOS
#include "KokkosDislocationFieldBuffers.h"
#include <FMM/KokkosBoxParticleIndex.h>
#endif

#include "DislocationFieldSampling.h"
#include <DislocationDynamics/DislocationNetwork.h>
#include <chrono>
namespace model
{
    template <int dim> struct TestParticleSnapshot<dim>::State
    {
        DislocationFieldBuffers<dim> buffers;
        BoxParticleIndex<dim> index;
    };
    template <int dim> struct TestParticleSnapshot<dim>::Device
    {
#ifdef MODELIB_TEST_PARTICLE_KOKKOS
        KokkosDislocationFieldBuffers<dim> buffers;
        KokkosBoxParticleIndex<dim> index;
#endif
    };
    template <int dim>
    TestParticleSnapshot<dim>::TestParticleSnapshot(const DislocationNetwork<dim> &network,
                                                    std::shared_ptr<BoxTree<dim>> tree)
        : network_(network), tree_(std::move(tree))
    {
        if (!tree_)
        {
            throw std::invalid_argument("Field evaluator requires a box tree");
        }
    }
    template <int dim> TestParticleSnapshot<dim>::~TestParticleSnapshot() = default;
    template <int dim>
    typename TestParticleSnapshot<dim>::Timings
    TestParticleSnapshot<dim>::rebuild(double sourceDensity, double targetDensity, DislocationTargetPurpose purpose)
    {
        if (!std::isfinite(sourceDensity) || sourceDensity <= 0 || !std::isfinite(targetDensity) || targetDensity <= 0)
        {
            throw std::invalid_argument("Positive finite quadrature densities required");
        }
        using Clock = std::chrono::steady_clock;
        auto next = std::make_unique<State>();
        const auto start = Clock::now();
        std::vector<std::shared_ptr<DislocationSegment<dim>>> segments;
        segments.reserve(network_.networkLinks().size());
        for (const auto &entry : network_.networkLinks())
        {
            const auto segment = entry.second.lock();
            if (!segment)
            {
                throw std::logic_error("Expired network segment during field sampling");
            }
            segments.push_back(segment);
        }
        using Sampling = DislocationFieldSampling<dim>;
        std::vector<typename Sampling::Prepared> samples(segments.size());
        independentParallelFor(
            segments.size(), [&](std::size_t i)
            { samples[i] = Sampling::prepare(*segments[i], sourceDensity, targetDensity, purpose); });
        std::size_t sources = 0, targets = 0;
        for (const auto &sample : samples)
        {
            sources += sample.sources.size();
            targets += sample.targets.size();
        }
        next->buffers.reserve(sources, targets);
        for (const auto &sample : samples)
        {
            sample.append(next->buffers, purpose);
        }
        const auto sampled = Clock::now();
        next->index.rebuild(*tree_, next->buffers.sources().positions.values, next->buffers.targets().positions.values);
        const auto indexed = Clock::now();
        // Publish only after sampling and assignment both succeed.
        releaseDevice();
        state_ = std::move(next);
        return {std::chrono::duration<double, std::milli>(sampled - start).count(),
                std::chrono::duration<double, std::milli>(indexed - sampled).count()};
    }
    template <int dim> bool TestParticleSnapshot<dim>::hasSnapshot() const { return bool(state_); }
    template <int dim> const DislocationFieldBuffers<dim> &TestParticleSnapshot<dim>::buffers() const
    {
        if (!state_)
        {
            throw std::logic_error("Rebuild field evaluator before accessing its snapshot");
        }
        return state_->buffers;
    }
    template <int dim> const BoxParticleIndex<dim> &TestParticleSnapshot<dim>::leafIndex() const
    {
        if (!state_ || !state_->index.matches(*tree_))
        {
            throw std::logic_error("Missing or stale field leaf index");
        }
        return state_->index;
    }
    template <int dim> const BoxTree<dim> &TestParticleSnapshot<dim>::tree() const { return *tree_; }
    template <int dim> bool TestParticleSnapshot<dim>::kokkosEnabled()
    {
#ifdef MODELIB_TEST_PARTICLE_KOKKOS
        return true;
#else
        return false;
#endif
    }
    template <int dim> void TestParticleSnapshot<dim>::upload()
    {
        leafIndex();
#ifdef MODELIB_TEST_PARTICLE_KOKKOS
        if (!device_)
        {
            device_ = std::make_unique<Device>();
        }
        device_->buffers.uploadSources(buffers().sources());
        device_->buffers.uploadTargets(buffers().targets());
        device_->index.upload(leafIndex(), *tree_);
#else
        throw std::logic_error("MoDELib was built without Kokkos");
#endif
    }
    template <int dim> void TestParticleSnapshot<dim>::releaseDevice() { device_.reset(); }
    template <int dim> void TestParticleSnapshot<dim>::clear()
    {
        releaseDevice();
        state_.reset();
    }

} // namespace model

#endif
