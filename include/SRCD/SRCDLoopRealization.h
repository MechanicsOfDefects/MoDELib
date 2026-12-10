/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDLoopRealization_H_
#define model_SRCDLoopRealization_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <SRCDFamilyGeometry.h>
#include <SRCDKinetics.h>
#include <SRCDLoopObservables.h>
#include <SRCDState.h>

namespace model
{
    /*! Discrete loops from the nodal fields of a snapshot (manuscript sec:loop-realization, app:loop-realization,
     *  fig:loop-sampling-stages), written anew after AIMMS's postprocessing/discrete_loops.py (the method, not the code).
     *
     *  Per loop family k (the eight loop families; the pyramid and bipyramid are not loops):
     *  - **importance sampling.** The expected loops of a ten-node tetrahedron e are the integral of the quadratic
     *    interpolant of N_k over it, w_e = V_e (-1/20 sum over its vertex nodes + 1/5 sum over its edge nodes) N_A; a
     *    negative w_e counts zero (the clipped amount reported). The family's count is K = round(sum_e w_e), rounded once,
     *    and each of the K loops is given to an element with probability w_e / sum_e w_e;
     *  - **rejection sampling.** In its element a loop's center is a uniform point (barycentric coordinates from four
     *    exponential draws), accepted with probability N_h(x) / max_A N_A of the element, at most 200 tries (a center
     *    never accepted stays at the centroid, counted); the node of the element nearest to the center supplies the
     *    log-normal (eq:lognormal: mu = ln m_bar - s^2 / 2, s^2 = ln Delta);
     *  - **stratified sampling.** The percentile axis is cut into K equal strata, one per loop in a random order, and one
     *    percentile drawn in each, m = exp(mu + s Phi^-1(u)); a loop beside an empty node takes the run's mean size;
     *  - **the common factor.** The family's sizes are multiplied by one factor, c_bar / n_bar of the volume means (the
     *    shape functions' exact integrals as weights) over the average of the chosen nodes' m_bar, so that the family's
     *    mean is kept (the sizes keep their sampling scatter);
     *  - the radius R = lambda_k sqrt(m) (eq:radius); the habit normal and the Burgers vector of the family
     *    (tab:cd-families), rotated by the element's region where a rotation is given.
     *
     *  The generator is std::mt19937_64 seeded by std::seed_seq{seed, snapshot}; every number is drawn from its raw
     *  64-bit output (uniforms (x >> 11) 2^-53, exponentials -log(1 - u), a permutation by Fisher-Yates, the element by
     *  a binary search of the cumulative weights), so that a realization is the same on every platform and compiler.
     */
    struct SRCDLoopRealization
    {
        typedef SRCDFamilyGeometry G;
        static constexpr int maxTries=200;

        struct Loop
        {
            int family=0;
            Eigen::Vector3d center=Eigen::Vector3d::Zero();   // [m]
            double radius=0.0;                                // [m]
            double size=0.0;                                  // point defects stored
            int node=0;                                       // the node whose log-normal gave the size
            int element=0;
            Eigen::Vector3d normal=Eigen::Vector3d::Zero();
            Eigen::Vector3d burgers=Eigen::Vector3d::Zero();  // [m]
        };

        struct FamilyStatistics
        {
            double expectedCount=0.0, clippedNegative=0.0, volumeIntegral=0.0, meanContent=0.0, sizeScale=1.0;
            long count=0, notAccepted=0;
            double meanSize=0.0, storedDefects=0.0, meanDiameter=0.0;
            double nodeMean=0.0;        // the chosen nodes' own mean sizes, averaged (before the scale)
        };

        static std::vector<int> loopFamilies() { return {G::a1,G::a2,G::a3,G::a1v,G::a2v,G::a3v,G::cf,G::cp}; }

        //! The habit normal of a family in the crystal frame (x along 1/3[2-1-10], y along [01-10], z along [0001]).
        static Eigen::Vector3d habitNormal(const int& k)
        {
            const double s3(std::sqrt(3.0));
            switch(k)
            {
                case G::a1: case G::a1v: return Eigen::Vector3d(1.0,0.0,0.0);
                case G::a2: case G::a2v: return Eigen::Vector3d(0.5,s3/2.0,0.0);
                case G::a3: case G::a3v: return Eigen::Vector3d(-0.5,s3/2.0,0.0);
                case G::cf: case G::cp: return Eigen::Vector3d(0.0,0.0,1.0);
                default: throw std::invalid_argument("SRCDLoopRealization: not a loop family");
            }
        }

        //! The Burgers vector [m]: a along the habit normal for the a-loops, 1/6[20-23] (cf), [0001] (cp).
        static Eigen::Vector3d burgersVector(const int& k,const double& a,const double& c)
        {
            if(k==G::cf) return Eigen::Vector3d(a/2.0,a/(2.0*std::sqrt(3.0)),c/2.0);
            if(k==G::cp) return Eigen::Vector3d(0.0,0.0,c);
            return a*habitNormal(k);
        }

        static bool isVacancy(const int& k) { return G::polarityOf(k)<0; }

        // ── the generator ───────────────────────────────────────────────────────────────────────────────────────────
        struct Random
        {
            std::mt19937_64 engine;
            Random(const std::uint32_t& seed,const std::uint32_t& snapshot)
            {
                std::seed_seq s{seed,snapshot};
                engine.seed(s);
            }
            double uniform() { return static_cast<double>(engine()>>11)*0x1.0p-53; }     // [0, 1)
            double exponential() { return -std::log1p(-uniform()); }
            size_t below(const size_t& n) { return std::min(static_cast<size_t>(uniform()*static_cast<double>(n)),n-1); }
        };

        //! Phi^-1(u) for 0 < u < 1: Acklam's rational approximation refined by one Halley step on erfc.
        static double normalQuantile(const double& u)
        {
            if(!(u>0.0 && u<1.0)) throw std::invalid_argument("normalQuantile: u outside (0, 1)");
            static const double a[]={-3.969683028665376e+01,2.209460984245205e+02,-2.759285104469687e+02,
                                     1.383577518672690e+02,-3.066479806614716e+01,2.506628277459239e+00};
            static const double b[]={-5.447609879822406e+01,1.615858368580409e+02,-1.556989798598866e+02,
                                     6.680131188771972e+01,-1.328068155288572e+01};
            static const double c[]={-7.784894002430293e-03,-3.223964580411365e-01,-2.400758277161838e+00,
                                     -2.549732539343734e+00,4.374664141464968e+00,2.938163982698783e+00};
            static const double d[]={7.784695709041462e-03,3.224671290700398e-01,2.445134137142996e+00,3.754408661907416e+00};
            double x;
            if(u<0.02425)
            {
                const double q(std::sqrt(-2.0*std::log(u)));
                x=(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
            }
            else if(u>1.0-0.02425)
            {
                const double q(std::sqrt(-2.0*std::log1p(-u)));
                x=-(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5])/((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1.0);
            }
            else
            {
                const double q(u-0.5), r(q*q);
                x=(((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q/(((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1.0);
            }
            const double e(0.5*std::erfc(-x/std::sqrt(2.0))-u);
            const double g(e*std::sqrt(2.0*M_PI)*std::exp(0.5*x*x));
            return x-g/(1.0+0.5*x*g);
        }

        /*! The loops of one snapshot.
         *  @param problem the mesh's problem (elements with ten nodes and |det|, node positions and topology keys)
         *  @param y the nodal states
         *  @param weights int N_A dV per node (the volume means' weights)
         *  @param rotations C2G per region (none: the crystal frame)
         */
        template <class Problem,class Row>
        static std::vector<Loop> realize(const Problem& problem,const std::vector<Row>& y,const std::vector<double>& weights,
                                         const SRCDKineticInputs& in,const std::uint32_t& seed,const std::uint32_t& snapshot,
                                         std::map<int,FamilyStatistics>& stats,
                                         const std::map<int,Eigen::Matrix3d>& rotations=std::map<int,Eigen::Matrix3d>())
        {
            typedef typename Problem::ElementType ElementType;
            typedef typename ElementType::BaryType BaryType;
            Random rng(seed,snapshot);
            std::vector<SRCDLoopObservables::Population> pop(y.size());
            for(size_t i=0;i<y.size();++i) pop[i]=SRCDLoopObservables::population(y[i].data(),in);
            const int n0(SRCDState::blocks[SRCDState::numberOfClusters].first);
            const int c0(SRCDState::blocks[SRCDState::storedDefects].first);
            std::vector<Loop> loops;
            stats.clear();
            for(const int& k : loopFamilies())
            {
                FamilyStatistics& S(stats[k]);
                std::vector<double> N(y.size());
                double sumN(0.0), sumC(0.0);
                for(size_t i=0;i<y.size();++i)
                {
                    N[i]=pop[i].numberDensity[k];
                    const bool present(N[i]>0.0);
                    S.volumeIntegral+=weights[i]*N[i];
                    sumN+=weights[i]*(present? y[i][n0+k] : 0.0);
                    sumC+=weights[i]*(present? y[i][c0+k] : 0.0);
                }
                S.meanContent=sumN>0.0? sumC/sumN : 0.0;
                std::vector<double> cumulative(problem.elements.size());
                double unclipped(0.0), total(0.0);
                for(size_t e=0;e<problem.elements.size();++e)
                {
                    const auto& E(problem.elements[e]);
                    double s(0.0);
                    for(int a=0;a<10;++a)
                    {
                        const auto& key(problem.nodeKey[E.nodes[a]]);
                        s+=(key.first==key.second? -0.05 : 0.2)*N[E.nodes[a]];
                    }
                    const double w(E.absDet/6.0*s);
                    unclipped+=w;
                    total+=std::max(w,0.0);
                    cumulative[e]=total;
                }
                S.expectedCount=total;
                S.clippedNegative=total-unclipped;
                const long K(std::lround(total));
                S.count=K;
                if(K<=0) continue;
                // importance: the elements
                std::vector<size_t> chosen(K);
                for(long j=0;j<K;++j)
                {
                    const double target(rng.uniform()*total);
                    chosen[j]=std::min<size_t>(std::upper_bound(cumulative.begin(),cumulative.end(),target)-cumulative.begin(),
                                              cumulative.size()-1);
                }
                // rejection: the centers and their nearest nodes
                std::vector<Loop> family(K);
                for(long j=0;j<K;++j)
                {
                    const auto& E(problem.elements[chosen[j]]);
                    double ceiling(1e-300);
                    for(int a=0;a<10;++a) ceiling=std::max(ceiling,N[E.nodes[a]]);
                    BaryType lambda(BaryType::Constant(0.25));
                    bool accepted(false);
                    for(int t=0;t<maxTries && !accepted;++t)
                    {
                        BaryType trial;
                        double sum(0.0);
                        for(int v=0;v<4;++v) { trial(v)=rng.exponential(); sum+=trial(v); }
                        trial/=sum;
                        const Eigen::Matrix<double,1,10> sf(ElementType::sf(trial));
                        double value(0.0);
                        for(int a=0;a<10;++a) value+=sf(a)*N[E.nodes[a]];
                        if(rng.uniform()*ceiling<=std::max(value,0.0)) { lambda=trial; accepted=true; }
                    }
                    if(!accepted) ++S.notAccepted;
                    const Eigen::Matrix<double,1,10> sf(ElementType::sf(lambda));
                    Loop& L(family[j]);
                    for(int a=0;a<10;++a) L.center+=sf(a)*problem.nodePosition[E.nodes[a]];
                    double nearest(std::numeric_limits<double>::infinity());
                    for(int a=0;a<10;++a)
                    {
                        const double r((problem.nodePosition[E.nodes[a]]-L.center).norm());
                        if(r<nearest) { nearest=r; L.node=E.nodes[a]; }
                    }
                    L.family=k;
                    L.element=static_cast<int>(chosen[j]);
                }
                // stratified sizes, then the common factor
                std::vector<size_t> strata(K);
                for(long j=0;j<K;++j) strata[j]=static_cast<size_t>(j);
                for(long j=K-1;j>0;--j) std::swap(strata[j],strata[rng.below(static_cast<size_t>(j)+1)]);
                double meansSum(0.0);
                for(long j=0;j<K;++j)
                {
                    Loop& L(family[j]);
                    const double u((static_cast<double>(strata[j])+rng.uniform())/static_cast<double>(K));
                    const double m(pop[L.node].meanSize[k]);
                    if(m>0.0)
                    {
                        const double s2(std::log(std::max(pop[L.node].width[k],1.0))), s(std::sqrt(s2));
                        L.size=std::exp(std::log(m)-0.5*s2+s*normalQuantile(std::max(u,std::numeric_limits<double>::min())));
                        meansSum+=m;
                    }
                    else
                    {
                        L.size=S.meanContent;
                        meansSum+=S.meanContent;
                    }
                }
                S.nodeMean=meansSum/static_cast<double>(K);
                S.sizeScale=meansSum>0.0? S.meanContent/S.nodeMean : 1.0;
                const Eigen::Vector3d n(habitNormal(k)), b(burgersVector(k,in.latticeA,in.latticeC));
                double sizes(0.0), diameters(0.0);
                for(Loop& L : family)
                {
                    L.size*=S.sizeScale;
                    L.radius=in.lambda[k]*std::sqrt(L.size);
                    const auto it(rotations.find(problem.elements[L.element].region));
                    L.normal=it==rotations.end()? n : (it->second*n).eval();
                    L.burgers=it==rotations.end()? b : (it->second*b).eval();
                    sizes+=L.size;
                    diameters+=2.0*L.radius;
                }
                S.storedDefects=sizes;
                S.meanSize=sizes/static_cast<double>(K);
                S.meanDiameter=diameters/static_cast<double>(K);
                loops.insert(loops.end(),family.begin(),family.end());
            }
            return loops;
        }

        //! The circumradius of the regular polygon of `sides` sides whose area is pi r^2 (AIMMS's polygon_circumradius).
        static double polygonCircumradius(const double& r,const int& sides)
        {
            const double n(sides);
            return r*std::sqrt(2.0*M_PI/(n*std::sin(2.0*M_PI/n)));
        }
    };
}
#endif
