#include <cfloat>
#include <FMM/BoxBoundaryTolerance.h>
#include <Utilities/Profiling.h>
#include <DislocationDynamics/StraightDislocationSegmentFactory.h>
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
#include <DislocationDynamics/StraightDislocationSegmentCai.h>
#include <iostream>
#include <DislocationDynamics/StraightDislocationSegmentHelmholtz.h>
#include <FMM/KokkosFMMInteraction.h>
#include <FMM/HelmholtzDiffusionKernel.h>
#include <DislocationDynamics/SegmentConcentrationPlan.h>
#include <Utilities/SolverStageTimer.h>
#include <FMM/HelmholtzStressKernelFamily.h>
#include <FMM/CaiStressKernelFamily.h>
#endif
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <atomic>
#include <Utilities/ParallelFor.h>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <sstream>
#include <limits>
namespace model
{
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
    namespace
    {
        using Ex = Kokkos::DefaultExecutionSpace;
        using View = Kokkos::View<double **, Kokkos::LayoutLeft, Ex>;
        using Indices = Kokkos::View<std::size_t **, Kokkos::LayoutLeft, Ex>;
        using Positions = std::array<std::vector<double>, 3>;
        struct Registrations
        {
            std::shared_ptr<FMMManager> manager;
            std::string prefix;
            std::vector<std::string> kernels, interactions;
            explicit Registrations(std::shared_ptr<FMMManager> m) : manager(std::move(m))
            {
                if (!manager)
                {
                    throw std::invalid_argument("Missing shared FMM manager");
                }
                if (!Kokkos::is_initialized() || Kokkos::is_finalized())
                {
                    throw std::logic_error("Initialize Kokkos before FMM assembly");
                }
                static std::atomic<std::size_t> serial{0};
                prefix = "DD/fmm/" + std::to_string(serial.fetch_add(1)) + "/";
            }
            ~Registrations()
            {
                for (const auto &n : interactions)
                {
                    manager->unregisterInteraction(n);
                }
                for (const auto &n : kernels)
                {
                    manager->unregisterKernel(n);
                }
            }
            template <class Family> auto addKernel(const std::string &name, Family family)
            {
                const auto full = prefix + name;
                kernels.push_back(full);
                return manager->registerKernel(full, std::move(family));
            }
            template <class Interaction, class Handle, class... Args>
            auto addInteraction(const std::string &name, const Handle &h, Args &&...args)
            {
                const auto full = prefix + name;
                interactions.push_back(full);
                return manager->registerInteraction<Interaction>(full, h, std::forward<Args>(args)...);
            }
        };
        FMMInteractionOptions interactionOptions(const ScreenedDislocationOptions &options)
        {
            FMMInteractionOptions opt;
            opt.localImageShifts = options.localImageShifts;
            opt.periodicBasis = options.periodicBasis;
            opt.periodicTolerance = options.periodicTolerance;
            if (options.periodicBasis.cols())
            {
                opt.boundary = FMMBoundaryMode::periodic;
            }
            opt.m2lUseSVD = options.m2lUseSVD;
            opt.m2lSVDTolerance = options.m2lSVDTolerance;
            opt.boxShortRange = true;
            opt.interpolateScreenedNear = true;
            opt.interpolationOrder = options.interpolationOrder;
            opt.translationCacheBytes = options.translationCacheBytes;
            return opt;
        }
        void validateTargetMaps(const std::vector<ClimbQuadratureMap> &points, std::size_t nodes)
        {
            for (const auto &q : points)
            {
                for (int j = 0; j < 2; ++j)
                {
                    if (q.nodes[j] >= nodes || !std::isfinite(q.weights[j]))
                    {
                        throw std::invalid_argument("Invalid climb quadrature map");
                    }
                }
                for (int c = 0; c < 3; ++c)
                {
                    if (!std::isfinite(q.position[c]))
                    {
                        throw std::invalid_argument("Invalid climb quadrature position");
                    }
                }
            }
        }

    } // namespace
    struct FMMStressEvaluator::Impl
    {
        virtual ~Impl() = default;
        virtual DislocationStressArrays<3> evaluate() = 0;
        virtual Eigen::Matrix3d stressAt(const Eigen::Vector3d &) const = 0;
    };
    template <class Family> struct FMMStressEvaluator::StressImpl : Impl
    {
        Registrations registrations;
        Ex ex;
        using Interaction = KokkosFMMInteraction<Family>;
        std::shared_ptr<Interaction> interaction;
        View strengths, output;
        std::shared_ptr<const BoxTree<3>> tree_;
        std::uint64_t revision_;
        Family family_;
        ScreenedDislocationOptions options_;
        std::size_t originalTargets_;
        std::vector<double> leafLocals_;
        std::vector<bool> activeTargets_;
        std::shared_ptr<const StraightDislocationSegmentBase> segmentKernel_;
        std::vector<std::vector<helmholtzSegment::Segment>> segmentBins_;
        std::unique_ptr<ShiftedBoxNeighbors> nearNeighborhood_;
        DislocationTargetArrays<3> targetSnapshot_;
        StressImpl(std::shared_ptr<FMMManager> m, std::shared_ptr<const BoxTree<3>> tree,
                   const DislocationTargetArrays<3> &tgt, double mu, double nu, const ScreenedDislocationOptions &opt,
                   const std::vector<helmholtzSegment::Segment> &segments)
            : registrations(std::move(m)), tree_(tree), revision_(tree ? tree->revision() : 0),
              family_(mu, nu, opt.coreWidth, opt.screenWidth, opt.screened), options_(opt), originalTargets_(tgt.size())
        {
            if (!tree_)
            {
                throw std::invalid_argument("Missing stress tree");
            }
            targetSnapshot_ = tgt;
            nearNeighborhood_ = std::make_unique<ShiftedBoxNeighbors>(*tree_, options_.localImageShifts);
            {
                SegmentCoreParameters parameters;
                parameters.coreWidth = opt.coreWidth;
                parameters.ewaldWidth = opt.screenWidth;
                parameters.mu = mu;
                parameters.nu = nu;
                parameters.order = opt.segmentChebyshevOrder;
                parameters.resolution = opt.segmentTableResolution;
                parameters.maxDistance = 2 * tree_->cellDiameter(tree_->depth());
                segmentKernel_ = makeStraightDislocationSegmentCore(opt.coreType, opt.screened, parameters);
                if (!options_.segmentSplits)
                {
                    std::vector<SegmentSplitSnapshot::Endpoints> geometry;
                    for (const auto &segment : segments)
                    {
                        geometry.emplace_back(segment.p0, segment.p1);
                    }
                    options_.segmentSplits =
                        std::make_shared<SegmentSplitSnapshot>(*tree_, SegmentSplitSnapshot::geometry(geometry));
                }
                if (!options_.segmentSplits->matches(*tree_))
                {
                    throw std::logic_error("Stale shared stress segment split tree");
                }
                segmentBins_.resize(options_.segmentSplits->leafCount());
                for (const auto &segment : segments)
                {
                    for (const auto &piece : options_.segmentSplits->pieces(segment.p0, segment.p1))
                    {
                        segmentBins_[piece.leaf].push_back({piece.p0, piece.p1, segment.b});
                    }
                }
                std::size_t count = 0;
                for (const auto &bin : segmentBins_)
                {
                    count += bin.size();
                }
                std::cout << (opt.screened ? "  Ewald short stress: " : "  FMM full segment near stress: ")
                          << segments.size() << " segments, " << count
                          << " box pieces";
                if (opt.coreType == CoreType::Helmholtz)
                {
                    std::cout << "; Helmholtz Chebyshev table order=" << opt.segmentChebyshevOrder
                              << ", resolution=" << opt.segmentTableResolution;
                }
                std::cout << std::endl;
            }
            Positions markers;
            {
                // One marker per occupied leaf; source moments are integrated from segments.
                for (std::size_t b = 0; b < segmentBins_.size(); ++b)
                {
                    if (!segmentBins_[b].empty())
                    {
                        const auto point = tree_->cellCenter(tree_->depth(), b);
                        std::array<double, 3> x{point[0], point[1], point[2]};
                        for (int c = 0; c < 3; ++c)
                        {
                            markers[c].push_back(x[c]);
                        }
                    }
                }
                strengths = View("stress occupied leaf markers", markers[0].size(), 9);
            }
            auto targets = tgt.positions.values;
            const int n = 1 << tree_->depth();
            const Eigen::Vector3d width = Eigen::Vector3d::Constant(1.0 / n);
            activeTargets_.assign(std::size_t(n)*n*n,false);
            for(std::size_t t=0;t<tgt.size();++t)
            {
                const Eigen::Vector3d x(targets[0][t],targets[1][t],targets[2][t]);
                const auto q=tree_->fractional(x);
                const auto leaf=std::clamp(int(q[0]*n),0,n-1)+n*(std::clamp(int(q[1]*n),0,n-1)+n*std::clamp(int(q[2]*n),0,n-1));
                activeTargets_[leaf]=true;
            }
            output = View("stress quadrature outputs", targets[0].size(), 6);
            auto kernel = registrations.addKernel("stress", family_);
            auto io = interactionOptions(opt);
            io.buildShortNeighbors = false;
            io.externalNear = !opt.screened;
            interaction = registrations.addInteraction<Interaction>("stress/interaction", kernel, ex, std::move(tree),
                                                                    markers, targets, io);
            Kokkos::deep_copy(ex, strengths, 0.0);
            {
                const int p = opt.interpolationOrder, P = p * p * p;
                View coefficients("segment integrated stress moments", segmentBins_.size() * P, 9);
                auto h = Kokkos::create_mirror(coefficients);
                Kokkos::deep_copy(h, 0.0);
                const SegmentMomentIntegrator helper(p, tree_->inverseBasis());
#ifdef _OPENMP
#pragma omp parallel for
#endif
                for (std::size_t b = 0; b < segmentBins_.size(); ++b)
                {
                    const Eigen::Vector3d center = tree_->cellCenter(tree_->depth(), b);
                    for (const auto &piece : segmentBins_[b])
                    {
                        const auto values = segmentKernel_->stressMoments(helper, piece, center, width);
                        for (int j = 0; j < P; ++j)
                        {
                            for (int c = 0; c < 9; ++c)
                            {
                                h(b * P + j, c) += values(j, c);
                            }
                        }
                    }
                }
                Kokkos::deep_copy(ex, coefficients, h);
                interaction->setIntegratedLeafMoments(coefficients);
                std::cout << "  FMM stress: segment-integrated coefficients, " << markers[0].size()
                          << " occupied leaves, FMM interpolation order=" << opt.interpolationOrder
                          << ", segment-moment Gauss points=" << helper.stressRuleSize() << std::endl;
            }
        }
        DislocationStressArrays<3> evaluate()
        {
            interaction->evaluateLong(strengths, output);
            leafLocals_ = interaction->hostLeafLocals();
            DislocationStressArrays<3> result;
            result.reset(originalTargets_);
            {
#ifdef _OPENMP
#pragma omp parallel for
#endif
                for (std::size_t t = 0; t < originalTargets_; ++t)
                {
                    Eigen::Vector3d x;
                    for (int c = 0; c < 3; ++c)
                    {
                        x[c] = targetSnapshot_.positions.values[c][t];
                    }
                    const auto value = stressAt(x);
                    for (int i = 0; i < 3; ++i)
                    {
                        for (int j = 0; j < 3; ++j)
                        {
                            result.stresses.values[3 * i + j][t] = value(i, j);
                        }
                    }
                }
                return result;
            }
        }
        Eigen::Matrix3d stressAt(const Eigen::Vector3d &position) const
        {
            Eigen::Vector3d x = position;
            if (options_.periodicBasis.cols() && x.allFinite() &&
                !tree_->contains(x, boxBoundaryTolerance(tree_->lower(), tree_->upper())))
            {
                const Eigen::VectorXd coordinates = options_.periodicBasis.colPivHouseholderQr().solve(
                    x - tree_->physical(Eigen::Vector3d::Constant(.5)));
                x -= options_.periodicBasis * (coordinates.array() + .5).floor().matrix();
            }
            if (!x.allFinite() || tree_->revision() != revision_ || leafLocals_.empty())
            {
                throw std::logic_error("Missing or stale FMM stress cache");
            }
            double sum[6] = {};
            const int n = 1 << tree_->depth(), p = options_.interpolationOrder, P = p * p * p;
            const Eigen::Vector3d lo = Eigen::Vector3d::Zero(), width = Eigen::Vector3d::Constant(1.0 / n);
            const Eigen::Vector3d fractional = tree_->fractional(x);
            // FEM face quadrature can round just outside an exact mesh bound.
            const double boundTolerance = boxBoundaryTolerance(tree_->lower(), tree_->upper());
            const bool inside = tree_->contains(x, boundTolerance);
            if (!inside)
            {
                throw std::out_of_range(
                    "Stress target lies outside the prepared FMM tree; rebuild with bounds containing the target");
            }
            int cell[3] = {};
            if (inside)
            {
                double w[3][6] = {};
                for (int c = 0; c < 3; ++c)
                {
                    cell[c] = std::clamp(int(fractional[c] / width[c]), 0, n - 1);
                    const double q = 2 * (fractional[c] - (cell[c] + .5) * width[c]) / width[c];
                    for (int j = 0; j < p; ++j)
                    {
                        const double node = std::cos(3.14159265358979323846 * j / (p - 1));
                        w[c][j] = 1;
                        for (int k = 0; k < p; ++k)
                        {
                            if (j != k)
                            {
                                const double other = std::cos(3.14159265358979323846 * k / (p - 1));
                                w[c][j] *= (q - other) / (node - other);
                            }
                        }
                    }
                }
                const std::size_t leaf = cell[0] + n * (cell[1] + n * cell[2]);
                if(!activeTargets_[leaf])
                { throw std::logic_error("Stress query in unregistered FMM target leaf"); }
                for (int j = 0; j < P; ++j)
                {
                    const double weight = w[0][j % p] * w[1][(j / p) % p] * w[2][j / (p * p)];
                    for (int c = 0; c < 6; ++c)
                    {
                        sum[c] += weight * leafLocals_[(leaf * P + j) * 6 + c];
                    }
                }
            }
            const std::size_t targetLeaf = cell[0] + n * (cell[1] + n * cell[2]);
            for (const auto &entry : nearNeighborhood_->rows[targetLeaf])
            {
                const Eigen::Vector3d shiftedTarget = x - options_.localImageShifts[entry.image];
                Eigen::Matrix3d value = Eigen::Matrix3d::Zero();
                for (const auto &piece : segmentBins_[entry.source])
                {
                    value += segmentKernel_->stressNear(shiftedTarget, piece);
                }
                int c = 0;
                for (int i = 0; i < 3; ++i)
                {
                    for (int j = i; j < 3; ++j)
                    {
                        sum[c++] += value(i, j);
                    }
                }
            }
            Eigen::Matrix3d result;
            int c = 0;
            for (int i = 0; i < 3; ++i)
            {
                for (int j = i; j < 3; ++j)
                {
                    result(i, j) = result(j, i) = sum[c++];
                }
            }
            return result;
        }
    };
    static ScreenedDislocationOptions concentrationSplitOptions(const BoxTree<3> &tree,
                                                                const std::vector<ClimbKernelChannel> &channels,
                                                                const ScreenedDislocationOptions &supplied)
    {
        auto options = supplied;
        if (!options.segmentSplits)
        {
            std::vector<SegmentSplitSnapshot::Endpoints> geometry;
            for (const auto &channel : channels)
            {
                for (const auto &segment : channel.segments)
                {
                    geometry.emplace_back(segment.p0, segment.p1);
                }
            }
            options.segmentSplits =
                std::make_shared<SegmentSplitSnapshot>(tree, SegmentSplitSnapshot::geometry(geometry));
        }
        if (!options.segmentSplits->matches(tree))
        {
            throw std::logic_error("Stale shared segment split tree");
        }
        return options;
    }

    struct DislocationConcentrationEvaluator::Impl
    {
        Registrations registrations;
        Ex ex;
        std::shared_ptr<const BoxTree<3>> tree;
        std::uint64_t revision;
        std::size_t nodes, species, targets;
        bool longOnly, pointQueries;
        int pointOrder;

        struct SparseMap
        {
            Indices offsets, columns;
            View values;
            void upload(const Ex &ex, const Eigen::SparseMatrix<double, Eigen::RowMajor> &matrix)
            {
                offsets = Indices("segment map offsets", matrix.rows() + 1, 1);
                columns = Indices("segment map columns", matrix.nonZeros(), 1);
                values = View("segment map values", matrix.nonZeros(), 1);
                auto o = Kokkos::create_mirror(offsets), c = Kokkos::create_mirror(columns);
                auto w = Kokkos::create_mirror(values);
                for (Eigen::Index i = 0; i <= matrix.rows(); ++i)
                {
                    o(i, 0) = matrix.outerIndexPtr()[i];
                }
                for (Eigen::Index i = 0; i < matrix.nonZeros(); ++i)
                {
                    c(i, 0) = matrix.innerIndexPtr()[i];
                    w(i, 0) = matrix.valuePtr()[i];
                }
                Kokkos::deep_copy(ex, offsets, o);
                Kokkos::deep_copy(ex, columns, c);
                Kokkos::deep_copy(ex, values, w);
            }
            void apply(const Ex &ex, View velocity, View out, bool add = false) const
            {
                const auto o = offsets, c = columns;
                const auto w = values;
                Kokkos::parallel_for(
                    "segment concentration map",
                    Kokkos::RangePolicy<Ex, Kokkos::IndexType<std::size_t>>(ex, 0, out.extent(0)),
                    KOKKOS_LAMBDA(std::size_t i) {
                        double value = 0;
                        for (std::size_t j = o(i, 0); j < o(i + 1, 0); ++j)
                        {
                            value += w(j, 0) * velocity(c(j, 0), 0);
                        }
                        out(i, 0) = value + (add ? out(i, 0) : 0);
                    });
            }
        };
        struct Channel
        {
            std::size_t species, grain;
            std::vector<double> leafLocals;
            Eigen::VectorXd hostVelocity;
            std::unique_ptr<SegmentConcentrationPlan> pointPlan;
            std::vector<std::size_t> rows;
            std::shared_ptr<KokkosFMMInteraction<HelmholtzDiffusionFamily>> interaction;
            View strengths, output, moments, velocity;
            std::vector<std::size_t> nodeIDs;
            SparseMap momentMap, localMap;
            Eigen::SparseMatrix<double, Eigen::RowMajor> assemblyNear;
            bool addLocal = false;
        };
        std::vector<Channel> channels;
        Impl(std::shared_ptr<FMMManager> manager, std::shared_ptr<const BoxTree<3>> t, std::size_t n, std::size_t ns,
             const std::vector<ClimbKernelChannel> &sources, const std::vector<ConcentrationTarget> &points,
             const ScreenedDislocationOptions &supplied, bool filter, bool onlyLong, bool assembleSegmentNear,
             bool queries)
            : registrations(std::move(manager)), tree(std::move(t)), revision(tree ? tree->revision() : 0), nodes(n),
              species(ns), targets(points.size()), longOnly(onlyLong), pointQueries(queries),
              pointOrder(supplied.interpolationOrder)
        {
            if (!tree)
            {
                throw std::invalid_argument("Missing concentration tree");
            }
            const auto sharedOptions = concentrationSplitOptions(*tree, sources, supplied);
            const auto &options = sharedOptions;
            if (options.screened && options.coreType == CoreType::Cai)
            {
                throw std::invalid_argument("ewaldFMM requires coreType=Helmholtz");
            }
            if (!tree || species == 0)
            {
                throw std::invalid_argument("Invalid concentration evaluator geometry");
            }
            for (std::size_t ci = 0; ci < sources.size(); ++ci)
            {
                auto source = sources[ci];
                auto options = sharedOptions;
                if (!options.grainPeriodicBases.empty())
                {
                    options.periodicBasis = options.grainPeriodicBases.at(source.grain);
                    options.localImageShifts = explicitFMMImageNeighborhood(*tree, options.periodicBasis);
                }
                if (source.species >= species)
                {
                    throw std::invalid_argument("Invalid concentration species");
                }
                Channel ch;
                ch.species = source.species;
                ch.grain = source.grain;
                Positions targetPositions;
                for (std::size_t i = 0; i < points.size(); ++i)
                {
                    if (filter && std::find(points[i].grains.begin(), points[i].grains.end(), source.grain) ==
                                      points[i].grains.end())
                    {
                        continue;
                    }
                    ch.rows.push_back(i);
                    for (int c = 0; c < 3; ++c)
                    {
                        targetPositions[c].push_back(points[i].position[c]);
                    }
                }
                if ((ch.rows.empty() && !pointQueries) || source.segments.empty())
                {
                    continue;
                }
                if (pointQueries)
                {
                    if (onlyLong || assembleSegmentNear)
                    {
                        throw std::invalid_argument("Point concentration queries require full segment evaluation");
                    }
                    const std::size_t leaves = std::size_t(1) << (3 * tree->depth());
                    for (std::size_t leaf = 0; leaf < leaves; ++leaf)
                    {
                        const auto x = tree->cellCenter(tree->depth(), leaf);
                        for (int c = 0; c < 3; ++c)
                        {
                            targetPositions[c].push_back(x[c]);
                        }
                    }
                }
                std::set<std::size_t> nodeIDs;
                for (const auto &entry : source.segments)
                {
                    nodeIDs.insert(entry.nodes.begin(), entry.nodes.end());
                }
                ch.nodeIDs.assign(nodeIDs.begin(), nodeIDs.end());
                std::map<std::size_t, std::size_t> localIDs;
                for (std::size_t i = 0; i < ch.nodeIDs.size(); ++i)
                {
                    if (ch.nodeIDs[i] >= nodes)
                    {
                        throw std::invalid_argument("Invalid concentration source node");
                    }
                    localIDs.emplace(ch.nodeIDs[i], i);
                }
                const auto remap = [&](auto &entry)
                {
                    for (auto &node : entry.nodes)
                    {
                        node = localIDs.at(node);
                    }
                };
                for (auto &entry : source.segments)
                {
                    remap(entry);
                }
                ch.velocity = View("grain concentration velocities", ch.nodeIDs.size(), 1);
                ch.addLocal = !assembleSegmentNear && (!onlyLong || !options.screened);
                std::unique_ptr<SegmentConcentrationPlan> segmentPlan;
                Positions src;
                auto opt = interactionOptions(options);
                {
                    segmentPlan = std::make_unique<SegmentConcentrationPlan>(
                        *tree, source, ch.nodeIDs.size(), targetPositions, options,
                        !pointQueries && (ch.addLocal || assembleSegmentNear));
                    src = segmentPlan->markers;
                    if (profilingEnabled())
                    {
                        std::cout << "  FMM concentration: " << source.segments.size() << " source segments, "
                                  << src[0].size() << " occupied leaves, segment-integrated source coefficients"
                                  << std::endl;
                    }
                    opt.buildShortNeighbors = false;
                    opt.externalNear = !options.screened;
                    ch.momentMap.upload(ex, segmentPlan->moments);
                    ch.moments = View("segment concentration moments", segmentPlan->moments.rows(), 1);
                    if (assembleSegmentNear)
                    {
                        ch.assemblyNear = std::move(segmentPlan->local);
                    }
                    if (ch.addLocal && !pointQueries)
                    {
                        ch.localMap.upload(ex, segmentPlan->local);
                    }
                }
                HelmholtzDiffusionFamily family(source.diffusion, options.coreWidth, options.screenWidth,
                                                options.coreType, options.screened);
                auto handle = registrations.addKernel("concentration/" + std::to_string(ci), family);
                ch.interaction = registrations.addInteraction<KokkosFMMInteraction<HelmholtzDiffusionFamily>>(
                    "concentration/interaction/" + std::to_string(ci), handle, ex, tree, src, targetPositions, opt);
                ch.strengths = View("concentration occupied leaf markers", src[0].size(), 1);
                Kokkos::deep_copy(ex, ch.strengths, 0.0);
                ch.output = View("concentration outputs", targetPositions[0].size(), 1);
                if (pointQueries)
                {
                    ch.pointPlan = std::move(segmentPlan);
                }
                channels.push_back(std::move(ch));
            }
        }
        Eigen::VectorXd evaluate(std::size_t speciesID, const Eigen::VectorXd &v)
        {
            // Opt-in because fences perturb asynchronous device execution.
            const bool profile = longOnly && profilingEnabled();
            using Clock = std::chrono::steady_clock;
            auto stamp = Clock::now();
            const auto start = stamp;
            std::array<double, 5> times{}; // upload, source map, long plan, local map, download
            std::array<double, 4> planTimes{};
            std::array<double, 3> translationTimes{};
            const auto checkpoint = [&](std::size_t bucket)
            {
                if (profile)
                {
                    ex.fence();
                    const auto now = Clock::now();
                    times[bucket] += std::chrono::duration<double>(now - stamp).count();
                    stamp = now;
                }
            };
            if (speciesID >= species || v.size() != Eigen::Index(nodes) || !v.allFinite())
            {
                throw std::invalid_argument("Invalid concentration velocities");
            }
            if (tree->revision() != revision)
            {
                throw std::logic_error("Stale concentration geometry");
            }
            Eigen::VectorXd result = Eigen::VectorXd::Zero(targets);
            for (auto &ch : channels)
            {
                if (ch.species == speciesID)
                {
                    auto host = Kokkos::create_mirror(ch.velocity);
                    for (std::size_t i = 0; i < ch.nodeIDs.size(); ++i)
                    {
                        host(i, 0) = v(ch.nodeIDs[i]);
                    }
                    Kokkos::deep_copy(ex, ch.velocity, host);
                    checkpoint(0);
                    ch.interaction->setProfiling(profile);
                    {
                        ch.momentMap.apply(ex, ch.velocity, ch.moments);
                        ch.interaction->setIntegratedLeafMoments(ch.moments);
                        checkpoint(1);
                        ch.interaction->evaluateLong(ch.strengths, ch.output);
                        checkpoint(2);
                        if (ch.addLocal && !pointQueries)
                        {
                            ch.localMap.apply(ex, ch.velocity, ch.output, true);
                        }
                    }
                    checkpoint(3);
                    if (profile)
                    {
                        for (std::size_t j = 0; j < planTimes.size(); ++j)
                        {
                            planTimes[j] += 0.001 * ch.interaction->lastTimings()[j];
                        }
                        for (std::size_t j = 0; j < translationTimes.size(); ++j)
                        {
                            translationTimes[j] += 0.001 * ch.interaction->translationTimings()[j];
                        }
                    }
                    if (pointQueries)
                    {
                        ch.leafLocals = ch.interaction->hostLeafLocals();
                        ch.hostVelocity.resize(ch.nodeIDs.size());
                        for (std::size_t i = 0; i < ch.nodeIDs.size(); ++i)
                        {
                            ch.hostVelocity[i] = v[ch.nodeIDs[i]];
                        }
                    }
                    auto values = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), ch.output);
                    for (std::size_t i = 0; i < ch.rows.size(); ++i)
                    {
                        result(ch.rows[i]) += values(i, 0);
                    }
                    checkpoint(4);
                }
            }
            if (profile)
            {
                std::ostringstream message;
                message << std::scientific << std::setprecision(9) << "\n  FMM operator detail: upload=" << times[0]
                        << ", source_map=" << times[1] << ", plan=" << times[2] << ", local_map=" << times[3]
                        << ", download=" << times[4] << ", cache=" << planTimes[0] << ", upward=" << planTimes[1]
                        << ", m2l=" << translationTimes[0] << ", l2l=" << translationTimes[1]
                        << ", near_m2l=" << translationTimes[2] << ", target=" << planTimes[3]
                        << ", total=" << std::chrono::duration<double>(Clock::now() - start).count();
                std::cout << message.str();
            }
            return result;
        }
    };
    struct ScreenedClimbAssembly::Impl
    {
        Registrations registrations;
        Ex ex;
        std::shared_ptr<const BoxTree<3>> tree;
        std::uint64_t revision;
        std::size_t nodes, species;
        std::vector<Eigen::SparseMatrix<double>> local;
        std::vector<Eigen::VectorXd> rhs;
        std::unique_ptr<DislocationConcentrationEvaluator> evaluator;
        std::vector<ClimbQuadratureMap> targetMaps;
        std::vector<std::vector<std::pair<std::size_t, double>>> targetRows;
        Impl(std::shared_ptr<FMMManager> m, std::shared_ptr<const BoxTree<3>> t, const ClimbAssemblySnapshot &snapshot,
             const ScreenedDislocationOptions &supplied)
            : registrations(std::move(m)), tree(std::move(t)), revision(tree ? tree->revision() : 0),
              nodes(snapshot.nodeCount), species(snapshot.speciesCount), rhs(snapshot.rhs), targetMaps(snapshot.targets)
        {
            if (!tree)
            {
                throw std::invalid_argument("Missing climb tree");
            }
            const auto opt = concentrationSplitOptions(*tree, snapshot.channels, supplied);
            if (!std::isfinite(opt.coreWidth) || !std::isfinite(opt.screenWidth) || opt.coreWidth <= 0 ||
                opt.screenWidth <= 0 || opt.coreWidth / opt.screenWidth > .25 || opt.interpolationOrder < 2 ||
                opt.interpolationOrder > 6)
            {
                throw std::invalid_argument("Invalid screened climb settings");
            }
            if (!tree || species == 0 || rhs.size() != species || nodes > std::size_t(std::numeric_limits<int>::max()))
            {
                throw std::invalid_argument("Invalid climb snapshot dimensions");
            }
            for (const auto &f : rhs)
            {
                if (f.size() != Eigen::Index(nodes) || !f.allFinite())
                {
                    throw std::invalid_argument("Invalid climb RHS");
                }
            }
            validateTargetMaps(snapshot.targets, nodes);
            targetRows.resize(nodes);
            for (std::size_t i = 0; i < targetMaps.size(); ++i)
            {
                for (int k = 0; k < 2; ++k)
                {
                    targetRows.at(targetMaps[i].nodes[k]).emplace_back(i, targetMaps[i].weights[k]);
                }
            }
            std::vector<ConcentrationTarget> fieldPoints;
            for (const auto &point : snapshot.targets)
            {
                ConcentrationTarget target;
                target.position = point.position;
                target.grains = {point.grain};
                fieldPoints.push_back(target);
            }
            SolverStageTimer setupStage("Climb setup: FMM plans", true);
            evaluator = std::make_unique<DislocationConcentrationEvaluator>(
                registrations.manager, tree, nodes, species, snapshot.channels, fieldPoints, opt, true, true, true);
            setupStage.start("Climb setup: local matrix construction");
            std::vector<std::vector<Eigen::Triplet<double>>> entries(species);
            evaluator->appendSegmentNearEntries(snapshot.targets, entries);
            for (auto &triplets : entries)
            {
                Eigen::SparseMatrix<double> matrix(nodes, nodes);
                matrix.setFromTriplets(triplets.begin(), triplets.end());
                matrix.makeCompressed();
                local.push_back(std::move(matrix));
            }
        }
        void check(std::size_t s, const Eigen::VectorXd &v) const
        {
            if (s >= species || v.size() != Eigen::Index(nodes) || !v.allFinite())
            {
                throw std::invalid_argument("Invalid climb operator input");
            }
            if (tree->revision() != revision)
            {
                throw std::logic_error("Climb tree changed; reassemble geometry");
            }
        }
        Eigen::VectorXd applyLong(std::size_t s, const Eigen::VectorXd &v)
        {
            check(s, v);
            const auto concentration = evaluator->evaluate(s, v);
            Eigen::VectorXd out = Eigen::VectorXd::Zero(nodes);
            independentParallelFor(nodes,
                                   [&](std::size_t node)
                                   {
                                       double value = 0.0;
                                       for (const auto &term : targetRows[node])
                                       {
                                           value += term.second * concentration(term.first);
                                       }
                                       out(node) = value;
                                   });
            return out;
        }
    };
#else
    struct FMMStressEvaluator::Impl
    {
    };
    struct ScreenedClimbAssembly::Impl
    {
    };
    struct DislocationConcentrationEvaluator::Impl
    {
    };
#endif
    DislocationConcentrationEvaluator::DislocationConcentrationEvaluator(
        std::shared_ptr<FMMManager> m, std::shared_ptr<const BoxTree<3>> t, std::size_t nodes, std::size_t species,
        const std::vector<ClimbKernelChannel> &sources, const std::vector<ConcentrationTarget> &targets,
        const ScreenedDislocationOptions &options, bool filter, bool longOnly, bool assembleSegmentNear,
        bool pointQueries)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        impl_ = std::make_unique<Impl>(std::move(m), std::move(t), nodes, species, sources, targets, options, filter,
                                       longOnly, assembleSegmentNear, pointQueries);
#else
        throw std::logic_error("Concentration FMM requires Kokkos");
#endif
    }
    void DislocationConcentrationEvaluator::appendSegmentNearEntries(
        const std::vector<ClimbQuadratureMap> &targets, std::vector<std::vector<Eigen::Triplet<double>>> &entries)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        if (targets.size() != impl_->targets || entries.size() != impl_->species)
        {
            throw std::invalid_argument("Invalid near-map projection dimensions");
        }
        for (auto &channel : impl_->channels)
        {
            if (channel.assemblyNear.rows() != Eigen::Index(channel.rows.size()))
            {
                throw std::logic_error("Segment near map unavailable or already consumed");
            }
            std::vector<std::vector<Eigen::Triplet<double>>> rows(channel.rows.size());
            independentParallelFor(
                rows.size(),
                [&](std::size_t row)
                {
                    const auto &target = targets.at(channel.rows[row]);
                    for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(channel.assemblyNear, row); it;
                         ++it)
                    {
                        for (int k = 0; k < 2; ++k)
                        {
                            rows[row].emplace_back(target.nodes[k], channel.nodeIDs.at(it.col()),
                                                   target.weights[k] * it.value());
                        }
                    }
                });
            appendOrderedRows(entries.at(channel.species), rows);
            Eigen::SparseMatrix<double, Eigen::RowMajor> empty;
            channel.assemblyNear.swap(empty);
        }
#else
        throw std::logic_error("Concentration FMM requires Kokkos");
#endif
    }
    DislocationConcentrationEvaluator::~DislocationConcentrationEvaluator() = default;
    Eigen::VectorXd DislocationConcentrationEvaluator::evaluate(std::size_t species, const Eigen::VectorXd &v)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->evaluate(species, v);
#else
        throw std::logic_error("Concentration FMM requires Kokkos");
#endif
    }
    double DislocationConcentrationEvaluator::concentrationAt(std::size_t species, const Eigen::Vector3d &x,
                                                              const std::vector<std::size_t> &grains) const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        if (!impl_->pointQueries || species >= impl_->species || impl_->tree->revision() != impl_->revision)
        {
            throw std::logic_error("Missing or stale point concentration plan");
        }
        const auto &tree = *impl_->tree;
        if (!x.allFinite() || !tree.contains(x, boxBoundaryTolerance(tree.lower(), tree.upper())))
        {
            throw std::out_of_range("Concentration target outside FMM tree");
        }
        const int n = 1 << tree.depth(), p = impl_->pointOrder, P = p * p * p;
        const Eigen::Vector3d fractional = tree.fractional(x);
        Eigen::Vector3i cell;
        double weights[3][6] = {};
        for (int c = 0; c < 3; ++c)
        {
            cell[c] = std::clamp(int(fractional[c] * n), 0, n - 1);
            const double q = 2 * (fractional[c] * n - cell[c]) - 1;
            for (int j = 0; j < p; ++j)
            {
                const double node = std::cos(std::numbers::pi * j / (p - 1));
                weights[c][j] = 1;
                for (int k = 0; k < p; ++k)
                {
                    if (k != j)
                    {
                        const double other = std::cos(std::numbers::pi * k / (p - 1));
                        weights[c][j] *= (q - other) / (node - other);
                    }
                }
            }
        }
        const std::size_t leaf = cell[0] + n * (cell[1] + n * cell[2]);
        double result = 0;
        for (const auto &ch : impl_->channels)
        {
            if (ch.species != species || std::find(grains.begin(), grains.end(), ch.grain) == grains.end())
            {
                continue;
            }
            if (ch.leafLocals.empty())
            {
                throw std::logic_error("Evaluate concentration sources before querying points");
            }
            for (int j = 0; j < P; ++j)
            {
                result +=
                    weights[0][j % p] * weights[1][(j / p) % p] * weights[2][j / (p * p)] * ch.leafLocals[leaf * P + j];
            }
            result += ch.pointPlan->nearAt(tree, x, ch.hostVelocity);
        }
        return result;
#else
        throw std::logic_error("Concentration FMM requires Kokkos");
#endif
    }
    FMMStressEvaluator::FMMStressEvaluator(std::shared_ptr<FMMManager> m, std::shared_ptr<const BoxTree<3>> t,
                                           const DislocationTargetArrays<3> &f, double mu, double nu,
                                           const ScreenedDislocationOptions &o,
                                           const std::vector<helmholtzSegment::Segment> &segments)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        if ((o.coreType == CoreType::Cai))
        {
            if (o.screened)
            {
                throw std::invalid_argument("Cai stress requires multipoleMode=FMM (no Cai Ewald split implemented)");
            }
            impl_ =
                std::make_unique<StressImpl<CaiStressKernelFamily>>(std::move(m), std::move(t), f, mu, nu, o, segments);
        }
        else
        {
            impl_ = std::make_unique<StressImpl<HelmholtzStressKernelFamily>>(std::move(m), std::move(t), f, mu, nu, o,
                                                                              segments);
        }
#else
        throw std::logic_error("FMM stress requires Kokkos");
#endif
    }
    FMMStressEvaluator::~FMMStressEvaluator() = default;
    DislocationStressArrays<3> FMMStressEvaluator::evaluate()
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->evaluate();
#else
        throw std::logic_error("FMM stress requires Kokkos");
#endif
    }
    Eigen::Matrix3d FMMStressEvaluator::stressAt(const Eigen::Vector3d &x) const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->stressAt(x);
#else
        throw std::logic_error("FMM stress requires Kokkos");
#endif
    }
    ScreenedClimbAssembly::ScreenedClimbAssembly(std::shared_ptr<FMMManager> m, std::shared_ptr<const BoxTree<3>> t,
                                                 const ClimbAssemblySnapshot &s, const ScreenedDislocationOptions &o)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        impl_ = std::make_unique<Impl>(std::move(m), std::move(t), s, o);
#else
        throw std::logic_error("FMM climb requires Kokkos");
#endif
    }
    ScreenedClimbAssembly::~ScreenedClimbAssembly() = default;
    std::size_t ScreenedClimbAssembly::nodeCount() const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->nodes;
#else
        return 0;
#endif
    }
    std::size_t ScreenedClimbAssembly::speciesCount() const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->species;
#else
        return 0;
#endif
    }
    const Eigen::SparseMatrix<double> &ScreenedClimbAssembly::shortMatrix(std::size_t s) const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        if (impl_->tree->revision() != impl_->revision)
        {
            throw std::logic_error("Climb tree changed; reassemble geometry");
        }
        return impl_->local.at(s);
#else
        throw std::logic_error("FMM climb requires Kokkos");
#endif
    }
    const Eigen::VectorXd &ScreenedClimbAssembly::rhs(std::size_t s) const
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->rhs.at(s);
#else
        throw std::logic_error("FMM climb requires Kokkos");
#endif
    }
    Eigen::VectorXd ScreenedClimbAssembly::applyLong(std::size_t s, const Eigen::VectorXd &v)
    {
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        return impl_->applyLong(s, v);
#else
        throw std::logic_error("FMM climb requires Kokkos");
#endif
    }
    Eigen::VectorXd ScreenedClimbAssembly::apply(std::size_t s, const Eigen::VectorXd &v)
    {
        auto out = applyLong(s, v);
#ifdef MODELIB_FIELD_EVALUATOR_KOKKOS
        out += shortMatrix(s) * v;
#endif
        return out;
    }
} // namespace model
