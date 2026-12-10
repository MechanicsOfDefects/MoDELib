/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDMarch_H_
#define model_SRCDMarch_H_

#ifdef _MODEL_SUNDIALS_

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Numerics/ForwardDual.h>
#include <SRCDAdmissible.h>
#include <SRCDDoseSchedule.h>
#include <SRCDFaceDistance.h>
#include <SRCDFastStep.h>
#include <SRCDMeanField.h>
#include <SRCDRightHandSide.h>

namespace model
{
    /*! The march's controls (manuscript sec:split, sec:slow, sec:S-average; the plan's PR 9). */
    struct SRCDMarchSettings
    {
        int nFast=1;                          // a fast step every nFast-th substep, counted over the whole march
        int threads=0;                        // OpenMP threads of the slow step; 0: OpenMP's default
        double deduplicationTolerance=1e-8;   // nodes whose rows agree within it are integrated once (sec:S-split)
        bool deduplicate=true;                // false: every node its own case
        int failedNodeLimit=0;                // the march stops when more nodes than this still fail after the profile
        bool warm=true;                       // each fast step from the state's mobile field (false: the pure-diffusion start)
        double neighborAveraging=0.1;         // theta of eq:neighbor-average
        SRCDMeanFieldSettings slow;           // CVODE's controls of the slow step (sec:slow: rtol 1e-6, atol 1e-20)
        SRCDFastStepSettings fast;            // the fast step's (sec:fem, eq:forcing)

        void check() const
        {
            if(nFast<1) throw std::invalid_argument("SRCDMarch: nFast is at least 1");
            if(failedNodeLimit<0) throw std::invalid_argument("SRCDMarch: failedNodeLimit >= 0");
            if(!(deduplicationTolerance>=0.0)) throw std::invalid_argument("SRCDMarch: deduplicationTolerance >= 0");
            if(!(neighborAveraging>=0.0 && neighborAveraging<=1.0))
                throw std::invalid_argument("SRCDMarch: neighborAveraging (theta of eq:neighbor-average) lies in [0, 1]");
            fast.check();
        }
    };

    struct SRCDFastStepRecord
    {
        double time=0.0;
        int newtonIterations=0;
        std::vector<int> gmresIterations;
        int gmresTotal=0;
        bool converged=false;
        std::vector<double> errors;
        int floored=0;
        int coarseFactorizations=0;
        bool warm=true;
        double wallSeconds=0.0;
    };

    struct SRCDSlowStepRecord
    {
        double t0=0.0, t1=0.0;
        int nodes=0, integrated=0, deduplicated=0;
        int failedFirst=0, profileFitted=0, failed=0;
        long cvodeSteps=0, jacobianEvaluations=0, familyResets=0, rhsEvaluations=0;
        long floored=0;          // slow entries below the representation floor, zeroed (the write-back and the averaging)
        int averaged=0;          // free nodes relaxed toward their element patch (eq:neighbor-average)
        double wallSeconds=0.0, integrationSeconds=0.0;
        std::string firstFailure;
    };

    struct SRCDSubstepRecord
    {
        long counter=0;          // the substep's index over the whole march (before it)
        bool fast=false;
        double t0=0.0, t1=0.0;
    };

    /*! The B1 operator-split march of the SRCD (manuscript sec:split, sec:splitting-idea, sec:slow, sec:S-average,
     *  eq:boundary-traffic, eq:neighbor-average, sec:S-robust), on MoDELib's quadratic space and a nodal state of 43
     *  entries per node (SRCDState), written anew from the manuscript with AIMMS's operator_split_march.hpp at 908940e
     *  as the reference (its host path: CVODE on the OpenMP threads).
     *
     *  Over one interval between snapshots, divided into nSub equal substeps (the edges t0 + k (t1 - t0) / nSub):
     *  - every nFast-th substep, counted over the whole march, a fast step solves the steady mobile block on the mesh
     *    (SRCDReactionDiffusion with SRCDMobileReaction, reading the immobile state of the nodes) and writes the
     *    converged field into the mobile entries, warm-started from them;
     *  - a slow step integrates the 39 slow entries of every node over the substep on CVODE (SRCDMeanField with the
     *    mobile block frozen), the nodes dispatched over OpenMP threads, one integrator per thread kept over the cases;
     *    nodes whose rows, boundary distances (and, where a loop family reaches a face, gradients) agree within a
     *    relative tolerance are integrated once; a failed node is integrated again on the mobile profile fitted to the
     *    nodes that succeeded (sec:S-robust), and the march stops past a number of nodes that still fail; slow entries
     *    below the representation floor (1e-100) are set to zero;
     *  - after the slow step every free node's slow entries are relaxed by theta toward the average over its element
     *    patch (eq:neighbor-average).
     *  The first fast step of a march is made on the seed before any slow step (the driver calls it). The accumulators
     *  are reset at the start of each interval; the ledgers are cumulative. The counters (substeps, fast and slow steps)
     *  are state of the march that a checkpoint carries, so that a restart keeps its cadence.
     */
    class SRCDMarch
    {
    public:
        static constexpr int N=SRCDState::size;
        static constexpr int S=SRCDSpecies::size;
        static constexpr int F=SRCDFamilies::size;
        static constexpr int mobileBegin=0;
        static constexpr int slowBegin=S;
        static constexpr int slowCount=N-S;
        typedef std::array<double,N> Row;
        typedef ad::ForwardDual<S> Dual;

        /*! @param problem the fast step's problem on the mesh (its sources are set here per dose rate)
         *  @param state one row of 43 entries per quadratic node (by MoDELib's node ID), the march's buffer
         *  @param options the kinetics' switches (the mobile block is set by each step)
         */
        SRCDMarch(SRCDReactionDiffusion& problem,std::vector<Row>& state,const SRCDKineticInputs& inputs,
                  const SRCDKineticConditions& conditions,const SRCDKineticOptions& options,const SRCDDoseSchedule& schedule,
                  const SRCDMarchSettings& settings) :
        /* init */ p(problem), y(state), in(inputs), cond(conditions), opt(options), sched(schedule), set(settings)
        {
            set.check();
            cond.check(in);
            if(p.n!=S) throw std::invalid_argument("SRCDMarch: the problem holds the four mobile species");
            if(static_cast<int>(y.size())!=p.nodeCount) throw std::invalid_argument("SRCDMarch: one row per quadratic node");
            if(SRCDState::blocks[SRCDState::mobileSpecies].first!=mobileBegin || SRCDState::blocks[SRCDState::mobileSpecies].second!=S)
                throw std::logic_error("SRCDMarch: the mobile block is the state's first four entries");
            hasDirichlet=p.freeNodes<p.nodeCount;
            prepareForRate(sched.segments[sched.segmentAt(0.0)].displacementRate);
            computeBoundaryDistance();
            buildPatches();
#ifdef _OPENMP
            if(set.threads>0) omp_set_num_threads(set.threads);
#endif
        }

        SRCDMarch(const SRCDMarch&)=delete;
        SRCDMarch& operator=(const SRCDMarch&)=delete;

        // ── what a driver reads ──────────────────────────────────────────────────────────────────────────────────
        long counter=0, fastSteps=0, slowSteps=0;
        std::vector<SRCDFastStepRecord> fastRecords;
        std::vector<SRCDSlowStepRecord> slowRecords;
        const std::vector<double>& boundaryDistance() const { return distance; }
        const std::array<double,S>& production() const { return production_; }
        bool absorbing() const { return hasDirichlet; }
        int threads() const
        {
#ifdef _OPENMP
            return omp_get_max_threads();
#else
            return 1;
#endif
        }

        //! The node volumes V_A = sum over the node's elements of V_e / 10 (eq:neighbor-average, the mixtures' weights).
        std::vector<double> nodeVolumes() const
        {
            std::vector<double> v(p.nodeCount,0.0);
            for(const auto& e : p.elements) for(const int& a : e.nodes) v[a]+=e.absDet/6.0/10.0;
            return v;
        }

        //! int N_A dV per node (the exact integral of the quadratic shape functions): the weights of a volume mean.
        std::vector<double> nodeWeights() const
        {
            std::vector<double> w(p.nodeCount,0.0);
            for(const auto& e : p.elements)
            {
                const double V(e.absDet/6.0);
                for(const int& a : e.nodes) w[a]+=isVertex(a)? -V/20.0 : V/5.0;
            }
            return w;
        }

        //! The volume mean of every entry: sum_A w_A y_A / sum_A w_A.
        Row volumeMeans() const
        {
            const std::vector<double> w(nodeWeights());
            Row mean{};
            double total(0.0);
            for(int i=0;i<p.nodeCount;++i)
            {
                total+=w[i];
                for(int e=0;e<N;++e) mean[e]+=w[i]*y[i][e];
            }
            for(int e=0;e<N;++e) mean[e]/=total;
            return mean;
        }

        //! sum_i |w_i y_i| / sum_i w_i per entry: the scale of the volume means' rounding (a sum of n terms in floating
        //! point is within (n - 1) u sum |terms| of the exact sum, whatever the order; the weights have both signs).
        Row volumeMeanMagnitudes() const
        {
            const std::vector<double> w(nodeWeights());
            Row magnitude{};
            double total(0.0);
            for(int i=0;i<p.nodeCount;++i)
            {
                total+=w[i];
                for(int e=0;e<N;++e) magnitude[e]+=std::abs(w[i]*y[i][e]);
            }
            for(int e=0;e<N;++e) magnitude[e]/=total;
            return magnitude;
        }

        // ── the quasi-steady mobile root at a node, the seed of a march on a closed crystal ─────────────────────────
        /*! Newton on the kinetics' mobile right-hand side at the node's immobile state (the function the fast step's
         *  reaction evaluates, with its exact 4 x 4 block), damped: the step halved while a concentration would turn
         *  negative and while the residual norm does not fall. A closed crystal (no absorbing face) has no pure-diffusion
         *  start, and the full-step Newton of the fast step from a zero field diverges there, so the march seeds every
         *  node's mobile entries with this root before its first fast step.
         */
        std::array<double,S> mobileRoot(const int& node,const double& time,int* iterations=nullptr) const
        {
            return mobileRootOf(y[node],time,iterations);
        }

        //! The same root for a row given here (a material point: B25's construction).
        std::array<double,S> mobileRootOf(const Row& row,const double& time,int* iterations=nullptr) const
        {
            Row x(row);
            for(int m=0;m<S;++m) x[m]=std::max(x[m],1e-30);   // an edge whose rate is exactly zero has no derivative
            SRCDKineticOptions o(opt);
            o.mobileBlockFrozen=false;
            const SRCDKineticConditions c(conditionsAt(time));
            const auto residual=[&](const Row& state,std::array<double,S>& f)
            {
                Row z{}, g{};
                SRCDAdmissible::admissible(state.data(),z.data());
                SRCDRightHandSide::evaluate<double>(z.data(),g.data(),in,c,o);
                double norm(0.0);
                for(int m=0;m<S;++m)
                {
                    f[m]=g[m];
                    norm=std::max(norm,std::abs(f[m])/(std::abs(production_[m])+1e-300));
                }
                return norm;
            };
            std::array<double,S> f{};
            double norm(residual(x,f));
            int it(0);
            for(;it<200 && norm>1e-13;++it)
            {
                Row z{};
                SRCDAdmissible::admissible(x.data(),z.data());
                std::array<Dual,N> xd, gd;
                for(int i=0;i<N;++i) xd[i]=Dual(z[i]);
                for(int m=0;m<S;++m) xd[m]=Dual::variable(z[m],static_cast<std::size_t>(m));
                SRCDRightHandSide::evaluate<Dual>(xd.data(),gd.data(),in,c,o);
                double J[S][S+1];
                for(int r=0;r<S;++r)
                {
                    for(int k=0;k<S;++k) J[r][k]=gd[r].derivative(static_cast<std::size_t>(k));
                    J[r][S]=-f[r];
                }
                for(int k=0;k<S;++k)                                    // Gaussian elimination, partial pivoting
                {
                    int pivot(k);
                    for(int r=k+1;r<S;++r) if(std::abs(J[r][k])>std::abs(J[pivot][k])) pivot=r;
                    for(int col=0;col<=S;++col) std::swap(J[k][col],J[pivot][col]);
                    if(J[k][k]==0.0) throw std::runtime_error("SRCDMarch: the mobile root's Jacobian is singular");
                    for(int r=k+1;r<S;++r)
                    {
                        const double factor(J[r][k]/J[k][k]);
                        for(int col=k;col<=S;++col) J[r][col]-=factor*J[k][col];
                    }
                }
                std::array<double,S> d{};
                for(int k=S-1;k>=0;--k)
                {
                    double sum(J[k][S]);
                    for(int col=k+1;col<S;++col) sum-=J[k][col]*d[col];
                    d[k]=sum/J[k][k];
                }
                double alpha(1.0);
                for(int m=0;m<S;++m) while(x[m]+alpha*d[m]<0.0 && alpha>1e-12) alpha*=0.5;
                Row trial(x);
                std::array<double,S> fTrial{};
                double normTrial;
                for(;;)
                {
                    for(int m=0;m<S;++m) trial[m]=x[m]+alpha*d[m];
                    normTrial=residual(trial,fTrial);
                    if(normTrial<norm || alpha<1e-12) break;
                    alpha*=0.5;
                }
                double change(0.0);
                for(int m=0;m<S;++m) change=std::max(change,std::abs(alpha*d[m])/std::max(std::abs(trial[m]),1e-300));
                x=trial;
                f=fTrial;
                norm=normTrial;
                if(change<1e-14) break;
            }
            if(iterations) *iterations=it;
            std::array<double,S> root{};
            for(int m=0;m<S;++m) root[m]=x[m];
            return root;
        }

        //! Every node's mobile entries set to its quasi-steady root; returns the largest Newton count.
        int seedMobile(const double& time)
        {
            prepareForRate(sched.segments[sched.segmentAt(time)].displacementRate);
            std::vector<int> counts(p.nodeCount,0);
            std::vector<std::array<double,S>> roots(p.nodeCount);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,16)
#endif
            for(int i=0;i<p.nodeCount;++i) roots[i]=mobileRoot(i,time,&counts[i]);
            for(int i=0;i<p.nodeCount;++i) for(int m=0;m<S;++m) y[i][m]=roots[i][m];
            return *std::max_element(counts.begin(),counts.end());
        }

        //! The accumulators (sec:S-state) reset at the start of each dose interval.
        void resetAccumulators()
        {
            const auto& block(SRCDState::blocks[SRCDState::accumulators]);
            for(Row& row : y) for(int e=block.first;e<block.second;++e) row[e]=0.0;
        }

        // ── the fast step ─────────────────────────────────────────────────────────────────────────────────────────
        //! warm: from the state's mobile field; else from the pure-diffusion solution (absorbing faces needed).
        SRCDFastStepRecord fastStep(const double& time,const bool& warm)
        {
            const auto started(std::chrono::steady_clock::now());
            prepareForRate(sched.segments[sched.segmentAt(time)].displacementRate);
            SRCDKineticOptions o(opt);
            o.mobileBlockFrozen=false;
            const SRCDMobileReaction reaction(p,y,in,conditionsAt(time),o);
            std::vector<double> field(static_cast<size_t>(p.nodeCount)*S);
            for(int i=0;i<p.nodeCount;++i) for(int m=0;m<S;++m) field[static_cast<size_t>(i)*S+m]=y[i][m];
            const SRCDFastStepResult r(p.solve(reaction,set.fast,warm? &field : nullptr));
            // a Newton iterate that stalls on an unphysical field passes the relative-increment stop as a converged one
            // does: a concentration above one per host atom or a value that is not finite is a divergence
            for(const double& v : r.values)
            {
                if(!std::isfinite(v) || v>1.0)
                {
                    std::ostringstream m;
                    m<<"SRCDMarch: the fast step diverged at t = "<<time<<" s (a mobile concentration of "<<v
                     <<" per host atom after "<<r.iterations<<" Newton iterations)";
                    throw std::runtime_error(m.str());
                }
            }
            for(int i=0;i<p.nodeCount;++i) for(int m=0;m<S;++m) y[i][m]=r.values[static_cast<size_t>(i)*S+m];
            SRCDFastStepRecord record;
            record.time=time;
            record.newtonIterations=r.iterations;
            record.gmresIterations=r.linearIterations;
            record.gmresTotal=std::accumulate(r.linearIterations.begin(),r.linearIterations.end(),0);
            record.converged=r.converged;
            record.errors=r.errors;
            record.floored=r.floored;
            record.coarseFactorizations=r.coarseFactorizations;
            record.warm=warm;
            record.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            ++fastSteps;
            fastRecords.push_back(record);
            return record;
        }

        // ── the slow step ─────────────────────────────────────────────────────────────────────────────────────────
        SRCDSlowStepRecord slowStep(const double& t0,const double& t1)
        {
            const auto started(std::chrono::steady_clock::now());
            if(!(t1>t0)) throw std::invalid_argument("SRCDMarch: a slow step runs forward in time");
            SRCDSlowStepRecord record;
            record.t0=t0;
            record.t1=t1;
            record.nodes=p.nodeCount;
            // 0. the gradient of the mobile field at every node (eq:boundary-traffic)
            computeBoundaryGradient();
            // 1. deduplicate
            std::vector<int> representative, groupOf(p.nodeCount);
            deduplicate(representative,groupOf);
            const int n(static_cast<int>(representative.size()));
            record.integrated=n;
            record.deduplicated=record.nodes-n;
            // 2. integrate the distinct cases in parallel
            std::vector<Row> result(n);
            std::vector<char> completed(n,0);
            std::vector<std::string> message(n);
            std::vector<SRCDMeanFieldStatistics> statistics(n);
            SRCDKineticOptions slow(opt);
            slow.mobileBlockFrozen=true;
            ensureWorkers();
            const auto integrationStarted(std::chrono::steady_clock::now());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1)
#endif
            for(int k=0;k<n;++k)
            {
                const int node(representative[k]);
                completed[k]=integrateNode(worker(),node,y[node].data(),t0,t1,slow,result[k],message[k],statistics[k]);
            }
            record.integrationSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-integrationStarted).count();
            // 3. the failures, on the fitted boundary profile (sec:S-robust)
            std::vector<int> still;
            for(int k=0;k<n;++k) if(!completed[k]) still.push_back(k);
            record.failedFirst=static_cast<int>(still.size());
            if(!still.empty())
            {
                record.firstFailure=message[still.front()];
                std::vector<int> succeeded;
                for(int k=0;k<n;++k) if(completed[k]) succeeded.push_back(representative[k]);
                const Profile profile(fitBoundaryProfile(succeeded));
                const int retries(static_cast<int>(still.size()));
                std::vector<char> rescued(retries,0);
                std::vector<std::array<double,S>> mobile(retries);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1)
#endif
                for(int j=0;j<retries;++j)
                {
                    const int k(still[j]);
                    const int node(representative[k]);
                    Row start(y[node]);
                    for(int m=0;m<S;++m) start[m]=mobile[j][m]=profile.at(m,distance[node]);
                    rescued[j]=integrateNode(worker(),node,start.data(),t0,t1,slow,result[k],message[k],statistics[k]);
                }
                for(int j=0;j<retries;++j)
                {
                    const int k(still[j]);
                    if(rescued[j])
                    {
                        completed[k]=1;
                        ++record.profileFitted;
                        for(int m=0;m<S;++m) y[representative[k]][m]=mobile[j][m];
                    }
                    else ++record.failed;
                }
            }
            // 4. the representation floor (sec:slow)
            for(int k=0;k<n;++k)
            {
                if(!completed[k]) continue;
                for(int e=slowBegin;e<N;++e)
                {
                    double& v(result[k][e]);
                    if(v!=0.0 && std::fabs(v)<SRCDAdmissible::representableFamilyFloor) { v=0.0; ++record.floored; }
                }
            }
            // 5. the write-back: every node of a group takes its representative's slow entries; a failed node keeps t0's
            for(int i=0;i<p.nodeCount;++i)
            {
                const int k(groupOf[i]);
                if(!completed[k]) continue;
                for(int e=slowBegin;e<N;++e) y[i][e]=result[k][e];
            }
            // 6. the averaging over neighboring nodes (eq:neighbor-average)
            averageNeighbors(record);
            for(const SRCDMeanFieldStatistics& s : statistics)
            {
                record.cvodeSteps+=s.steps;
                record.jacobianEvaluations+=s.jacobianEvaluations;
                record.familyResets+=s.familyResets;
                record.rhsEvaluations+=s.rhsEvaluations;
            }
            record.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
            ++slowSteps;
            slowRecords.push_back(record);
            if(record.failed>set.failedNodeLimit)
            {
                std::ostringstream m;
                m<<"SRCDMarch: the slow step over ["<<t0<<", "<<t1<<"] s left "<<record.failed<<" node(s) failed after the "
                   "integration on the fitted boundary profile (the limit is "<<set.failedNodeLimit<<"); the first failure: "
                 <<record.firstFailure;
                throw std::runtime_error(m.str());
            }
            return record;
        }

        // ── one interval between snapshots ───────────────────────────────────────────────────────────────────────
        std::vector<SRCDSubstepRecord> advanceInterval(const double& t0,const double& t1,const int& substeps,
                                                       const std::function<void(int,int,double)>& progress=nullptr)
        {
            if(substeps<1) throw std::invalid_argument("SRCDMarch: nSub is at least 1");
            if(!(t1>t0)) throw std::invalid_argument("SRCDMarch: an interval runs forward in time");
            resetAccumulators();
            const double step((t1-t0)/substeps);
            std::vector<SRCDSubstepRecord> records;
            for(int k=0;k<substeps;++k)
            {
                const double a(k==0? t0 : t0+k*step);
                const double b(k+1==substeps? t1 : t0+(k+1)*step);
                SRCDSubstepRecord r;
                r.counter=counter;
                r.t0=a;
                r.t1=b;
                if(counter%set.nFast==0)
                {
                    fastStep(a,set.warm);
                    r.fast=true;
                }
                slowStep(a,b);
                ++counter;
                records.push_back(r);
                if(progress) progress(k+1,substeps,b);
            }
            return records;
        }

        // ── checkpoints (exact restart) ──────────────────────────────────────────────────────────────────────────
        /*! The state and the counters in a binary file: a header line, then the counts and times as little-endian
         *  integers and doubles, then the rows. The doubles are written as their bits, so that a restart from the file
         *  continues the march bit for bit. `identity` names what the march was made from (the driver's hashes of the
         *  parameter file and the mesh, the controls); a restart refuses a file with another identity.
         */
        void writeCheckpoint(const std::string& path,const double& time,const double& dose,const long& snapshot,
                             const std::string& identity) const
        {
            std::ofstream out(path,std::ios::binary);
            if(!out) throw std::runtime_error("SRCDMarch: cannot write the checkpoint "+path);
            const std::string head("SRCDMarch checkpoint 1\n");
            out.write(head.data(),static_cast<std::streamsize>(head.size()));
            writeString(out,identity);
            const std::int64_t counts[6]={static_cast<std::int64_t>(p.nodeCount),N,counter,fastSteps,slowSteps,snapshot};
            out.write(reinterpret_cast<const char*>(counts),sizeof(counts));
            const double times[2]={time,dose};
            out.write(reinterpret_cast<const char*>(times),sizeof(times));
            for(const Row& row : y) out.write(reinterpret_cast<const char*>(row.data()),sizeof(double)*N);
            if(!out) throw std::runtime_error("SRCDMarch: the checkpoint "+path+" was not written whole");
        }

        struct Checkpoint
        {
            double time=0.0, dose=0.0;
            long snapshot=0;
        };

        //! Restores the state and the counters from a checkpoint written by a march with the same identity.
        Checkpoint readCheckpoint(const std::string& path,const std::string& identity)
        {
            std::ifstream in(path,std::ios::binary);
            if(!in) throw std::runtime_error("SRCDMarch: cannot read the checkpoint "+path);
            std::string head;
            std::getline(in,head);
            if(head!="SRCDMarch checkpoint 1") throw std::runtime_error("SRCDMarch: "+path+" is not a checkpoint of this format");
            const std::string written(readString(in));
            if(written!=identity)
                throw std::invalid_argument("SRCDMarch: the checkpoint was made by another march (its identity `"+written
                                            +"`, this march's `"+identity+"`)");
            std::int64_t counts[6];
            in.read(reinterpret_cast<char*>(counts),sizeof(counts));
            if(counts[0]!=p.nodeCount || counts[1]!=N) throw std::invalid_argument("SRCDMarch: the checkpoint's rows are another mesh's");
            double times[2];
            in.read(reinterpret_cast<char*>(times),sizeof(times));
            for(Row& row : y) in.read(reinterpret_cast<char*>(row.data()),sizeof(double)*N);
            if(!in) throw std::runtime_error("SRCDMarch: the checkpoint "+path+" is short");
            counter=static_cast<long>(counts[2]);
            fastSteps=static_cast<long>(counts[3]);
            slowSteps=static_cast<long>(counts[4]);
            Checkpoint c;
            c.time=times[0];
            c.dose=times[1];
            c.snapshot=static_cast<long>(counts[5]);
            return c;
        }

    private:
        SRCDReactionDiffusion& p;
        std::vector<Row>& y;
        SRCDKineticInputs in;
        SRCDKineticConditions cond;
        SRCDKineticOptions opt;
        SRCDDoseSchedule sched;
        SRCDMarchSettings set;
        bool hasDirichlet=false;
        bool prepared=false;
        double preparedRate=0.0;
        std::array<double,S> production_{}, dirichlet_{};
        std::vector<double> distance;                                   // to the nearest absorbing face [m]
        std::vector<std::array<double,3>> vertexPositions;              // the positions the face index reads
        std::vector<int> patchBegin, patchElement;                      // CSR: the elements of each node, in element order
        std::vector<char> freeNode;
        std::vector<std::array<double,S>> gradient;                     // |grad c^m| per node, eq:boundary-traffic
        mutable std::vector<std::unique_ptr<SRCDMeanField>> workers;    // the slow step's integrators, one per thread

        bool isVertex(const int& node) const { return p.nodeKey[node].first==p.nodeKey[node].second; }

        static void writeString(std::ofstream& out,const std::string& s)
        {
            const std::int64_t n(static_cast<std::int64_t>(s.size()));
            out.write(reinterpret_cast<const char*>(&n),sizeof(n));
            out.write(s.data(),static_cast<std::streamsize>(s.size()));
        }
        static std::string readString(std::ifstream& in)
        {
            std::int64_t n(0);
            in.read(reinterpret_cast<char*>(&n),sizeof(n));
            if(!in || n<0 || n>(1<<20)) throw std::runtime_error("SRCDMarch: a checkpoint's identity is not readable");
            std::string s(static_cast<size_t>(n),'\0');
            in.read(&s[0],n);
            return s;
        }

        //! The production as the fast step's constant source at a dose rate, and the problem's sources set to it.
        void prepareForRate(const double& rate)
        {
            if(prepared && rate==preparedRate) return;
            SRCDKineticConditions c(cond);
            c.displacementRate=rate;
            SRCDKineticOptions o(opt);
            o.mobileBlockFrozen=false;
            production_=SRCDMobileReaction::production(in,c,o);
            dirichlet_=SRCDMobileReaction::dirichletValues(in,c,o);
            p.setSources(std::vector<double>(production_.begin(),production_.end()));
            prepared=true;
            preparedRate=rate;
        }

        SRCDKineticConditions conditionsAt(const double& time) const
        {
            SRCDKineticConditions c(cond);
            c.displacementRate=sched.segments[sched.segmentAt(time)].displacementRate;
            return c;
        }

        //! The distance of every node to the nearest absorbing face (the gate m_gb of P14); infinity without one.
        void computeBoundaryDistance()
        {
            distance.assign(p.nodeCount,std::numeric_limits<double>::infinity());
            vertexPositions.resize(p.nodeCount);
            for(int i=0;i<p.nodeCount;++i) for(int k=0;k<3;++k) vertexPositions[i][k]=p.nodePosition[i](k);
            if(p.absorbingFaces.empty()) return;
            const SRCDFaceDistance index(vertexPositions,p.absorbingFaces);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,256)
#endif
            for(int i=0;i<p.nodeCount;++i) distance[i]=index.nearest(vertexPositions[i]);
        }

        void buildPatches()
        {
            const int n(p.nodeCount);
            std::vector<int> count(n,0);
            for(const auto& e : p.elements) for(const int& a : e.nodes) ++count[a];
            patchBegin.assign(n+1,0);
            for(int i=0;i<n;++i) patchBegin[i+1]=patchBegin[i]+count[i];
            patchElement.assign(patchBegin[n],-1);
            std::vector<int> next(patchBegin.begin(),patchBegin.end()-1);
            for(int m=0;m<static_cast<int>(p.elements.size());++m) for(const int& a : p.elements[m].nodes) patchElement[next[a]++]=m;
            freeNode.assign(n,1);
            for(int i=0;i<n;++i) if(p.fixed[i]) freeNode[i]=0;
            gradient.assign(n,std::array<double,S>{});
        }

        //! eq:boundary-traffic: |grad c^m| at every node: the gradient of the quadratic field averaged over each element's
        //! quadrature points, then over the node's elements with their volumes as weights (the vector, then its norm).
        void computeBoundaryGradient()
        {
            const int elements(static_cast<int>(p.elements.size()));
            std::vector<std::array<std::array<double,3>,S>> elementGradient(elements);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(int m=0;m<elements;++m)
            {
                const SRCDReactionDiffusion::Element& e(p.elements[m]);
                std::array<std::array<double,3>,S> g{};
                for(int q=0;q<SRCDReactionDiffusion::Q;++q)
                    for(int a=0;a<10;++a)
                        for(int s=0;s<S;++s)
                        {
                            const double c(y[e.nodes[a]][mobileBegin+s]);
                            for(int x=0;x<3;++x) g[s][x]+=c*e.gradN[q](x,a);
                        }
                for(auto& gs : g) for(double& v : gs) v/=static_cast<double>(SRCDReactionDiffusion::Q);
                elementGradient[m]=g;
            }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for(int i=0;i<p.nodeCount;++i)
            {
                std::array<std::array<double,3>,S> sum{};
                double volume(0.0);
                for(int k=patchBegin[i];k<patchBegin[i+1];++k)
                {
                    const int m(patchElement[k]);
                    const double v(p.elements[m].absDet/6.0);
                    volume+=v;
                    for(int s=0;s<S;++s) for(int x=0;x<3;++x) sum[s][x]+=v*elementGradient[m][s][x];
                }
                for(int s=0;s<S;++s)
                    gradient[i][s]=std::sqrt(sum[s][0]*sum[s][0]+sum[s][1]*sum[s][1]+sum[s][2]*sum[s][2])/volume;
            }
        }

        /*! eq:neighbor-average: y_A <- y_A + theta (y_bar_A - y_A) for every free node over its slow entries, with
         *  y_bar_A - y_A = sum_{e in A} (V_e / 100) sum_{B free in e} (y_B - y_A) / sum_{e in A} (V_e / 100) n_free(e):
         *  a convex combination with weights symmetric in A and B. The differences are formed before they are summed (a
         *  uniform state is left bit for bit); every node reads the state before the step; an entry that falls below
         *  the representation floor is zeroed.
         */
        void averageNeighbors(SRCDSlowStepRecord& record)
        {
            const double theta(set.neighborAveraging);
            if(theta==0.0) return;
            const int n(p.nodeCount);
            std::vector<std::array<double,slowCount>> update(n);
            std::vector<char> moved(n,0);
            int averaged(0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:averaged)
#endif
            for(int i=0;i<n;++i)
            {
                if(!freeNode[i]) continue;
                std::array<double,slowCount> own{}, sum{};
                for(int s=0;s<slowCount;++s) own[s]=y[i][slowBegin+s];
                double weight(0.0);
                for(int k=patchBegin[i];k<patchBegin[i+1];++k)
                {
                    const SRCDReactionDiffusion::Element& e(p.elements[patchElement[k]]);
                    const double a(e.absDet/6.0/100.0);
                    for(const int& b : e.nodes)
                    {
                        if(!freeNode[b]) continue;
                        weight+=a;
                        if(b==i) continue;
                        for(int s=0;s<slowCount;++s) sum[s]+=a*(y[b][slowBegin+s]-own[s]);
                    }
                }
                if(!(weight>0.0)) continue;
                ++averaged;
                moved[i]=1;
                for(int s=0;s<slowCount;++s) update[i][s]=own[s]+theta*(sum[s]/weight);
            }
            long floored(0);
            for(int i=0;i<n;++i)
            {
                if(!moved[i]) continue;
                for(int s=0;s<slowCount;++s)
                {
                    double v(update[i][s]);
                    if(v!=0.0 && std::fabs(v)<SRCDAdmissible::representableFamilyFloor) { v=0.0; ++floored; }
                    y[i][slowBegin+s]=v;
                }
            }
            record.floored+=floored;
            record.averaged=averaged;
        }

        //! eq:boundary-traffic enters P14 only within R_k of a face: the gradients are part of the compared row only
        //! where a populated loop family of the node reaches the face (d < lambda_k sqrt(c_k / n_k)).
        bool gradientMatters(const int& node) const
        {
            const double d(distance[node]);
            if(!(d<std::numeric_limits<double>::infinity())) return false;
            for(int k=0;k<F;++k)
            {
                if(!SRCDFamilyGeometry::isLoop(k)) continue;
                const double n(y[node][SRCDMeanField::numberIndex(k)]);
                const double c(y[node][SRCDMeanField::contentIndex(k)]);
                if(n>0.0 && c>0.0 && d<in.lambda[k]*std::sqrt(c/n)) return true;
            }
            return false;
        }

        bool sameCase(const int& i,const int& j) const
        {
            const double tol(set.deduplicationTolerance);
            const auto close=[tol](const double& a,const double& b)
            {
                if(a==b) return true;
                return std::abs(a-b)<=tol*std::max(std::abs(a),std::abs(b));
            };
            if(!close(distance[i],distance[j])) return false;
            if(gradientMatters(i) || gradientMatters(j))
                for(int m=0;m<S;++m) if(!close(gradient[i][m],gradient[j][m])) return false;
            for(int e=0;e<N;++e) if(!close(y[i][e],y[j][e])) return false;
            return true;
        }

        void deduplicate(std::vector<int>& representative,std::vector<int>& groupOf) const
        {
            const int n(p.nodeCount);
            representative.clear();
            if(!set.deduplicate)
            {
                representative.resize(n);
                std::iota(representative.begin(),representative.end(),0);
                std::iota(groupOf.begin(),groupOf.end(),0);
                return;
            }
            std::vector<int> order(n);
            std::iota(order.begin(),order.end(),0);
            std::sort(order.begin(),order.end(),[this](const int& a,const int& b)
            {
                if(distance[a]!=distance[b]) return distance[a]<distance[b];
                for(int e=0;e<N;++e) if(y[a][e]!=y[b][e]) return y[a][e]<y[b][e];
                for(int m=0;m<S;++m) if(gradient[a][m]!=gradient[b][m]) return gradient[a][m]<gradient[b][m];
                return a<b;
            });
            for(const int& node : order)
            {
                if(!representative.empty() && sameCase(representative.back(),node))
                {
                    groupOf[node]=static_cast<int>(representative.size())-1;
                }
                else
                {
                    representative.push_back(node);
                    groupOf[node]=static_cast<int>(representative.size())-1;
                }
            }
        }

        void ensureWorkers() const
        {
#ifdef _OPENMP
            const size_t needed(static_cast<size_t>(std::max(omp_get_max_threads(),1)));
#else
            const size_t needed(1);
#endif
            if(workers.size()<needed) workers.resize(needed);
        }

        std::unique_ptr<SRCDMeanField>& worker() const
        {
#ifdef _OPENMP
            return workers[static_cast<size_t>(omp_get_thread_num())];
#else
            return workers[0];
#endif
        }

        //! One node on CVODE over [t0, t1], the mobile four frozen, with the node's boundary distance and gradients.
        bool integrateNode(std::unique_ptr<SRCDMeanField>& integrator,const int& node,const double* y0,const double& t0,
                           const double& t1,const SRCDKineticOptions& slow,Row& out,std::string& message,
                           SRCDMeanFieldStatistics& statistics) const
        {
            SRCDKineticConditions c(cond);
            c.boundaryDistance=distance[node];
            c.boundaryGradient=gradient[node];
            c.hasBoundaryGradient=true;
            try
            {
                if(!integrator)
                {
                    Row start;
                    for(int e=0;e<N;++e) start[e]=y0[e];
                    integrator.reset(new SRCDMeanField(in,c,slow,sched,start,set.slow,t0));
                }
                else integrator->restart(c,y0,t0);
                integrator->advanceTo(t1);
                const double* state(integrator->state());
                for(int e=0;e<N;++e) out[e]=state[e];
                statistics=integrator->statistics();
                return true;
            }
            catch(const std::exception& error)
            {
                message=error.what();
                return false;
            }
        }

        //! The mobile profile c(x) = c_eq + (c_inf - c_eq)(1 - exp(-x / L)) fitted to the nodes that succeeded.
        struct Profile
        {
            std::array<double,S> ceq{}, amplitude{}, length{};
            bool flat=false;
            double at(const int& m,const double& x) const
            {
                if(flat || !std::isfinite(x)) return ceq[m]+amplitude[m];
                return ceq[m]+amplitude[m]*(1.0-std::exp(-x/length[m]));
            }
        };

        Profile fitBoundaryProfile(const std::vector<int>& nodes) const
        {
            Profile f;
            f.ceq=dirichlet_;
            if(nodes.empty()) { f.flat=true; return f; }
            if(!hasDirichlet)
            {
                f.flat=true;
                for(int m=0;m<S;++m)
                {
                    double sum(0.0);
                    for(const int& i : nodes) sum+=y[i][mobileBegin+m];
                    f.ceq[m]=0.0;
                    f.amplitude[m]=sum/static_cast<double>(nodes.size());
                }
                return f;
            }
            double xMin(std::numeric_limits<double>::infinity()), xMax(0.0);
            for(const int& i : nodes)
            {
                const double x(distance[i]);
                if(x>0.0) xMin=std::min(xMin,x);
                xMax=std::max(xMax,x);
            }
            if(!(xMax>0.0) || !std::isfinite(xMin)) xMin=xMax=1e-9;
            for(int m=0;m<S;++m)
            {
                double best(std::numeric_limits<double>::infinity());
                for(int k=0;k<=40;++k)
                {
                    const double L(xMin/10.0*std::pow(100.0*xMax/xMin,k/40.0));
                    double sw2(0.0), swc(0.0);
                    for(const int& i : nodes)
                    {
                        const double w(1.0-std::exp(-distance[i]/L));
                        const double c(y[i][mobileBegin+m]-f.ceq[m]);
                        sw2+=w*w;
                        swc+=w*c;
                    }
                    const double A(sw2>0.0? swc/sw2 : 0.0);
                    double sse(0.0);
                    for(const int& i : nodes)
                    {
                        const double w(1.0-std::exp(-distance[i]/L));
                        const double r(y[i][mobileBegin+m]-f.ceq[m]-A*w);
                        sse+=r*r;
                    }
                    if(sse<best)
                    {
                        best=sse;
                        f.amplitude[m]=A;
                        f.length[m]=L;
                    }
                }
            }
            return f;
        }
    };
}

#endif
#endif
