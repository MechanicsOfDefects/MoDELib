/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Written for MoDELib from the zircaloy SRCD manuscript (Overleaf ea6fe45, Zr_SRCD_v7.tex). AIMMS's
 * model/kinetics/basal/gauss_hermite_emission.hpp and the family emission of model/kinetics/rate_kernels.hpp
 * (commit 908940e) were read for the rule's order (the roots, the initial guesses, the summation), so that the two
 * agree to the bit; nothing of them is copied (include/SRCD/COPIED_FROM_AIMMS.md, "Written anew").
 */

#ifndef model_SRCDGaussHermiteEmission_H_
#define model_SRCDGaussHermiteEmission_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#include <SRCDBasalEnergies.h>
#include <SRCDLogNormalClosure.h>

namespace model
{
    /*! The n-point Gauss-Hermite rule for the weight e^{-x^2}: nodes increasing, sum of the weights sqrt(pi). */
    struct SRCDGaussHermiteRule
    {
        static constexpr int defaultCount=16;   // the manuscript's rule (AIMMS's B10)
        static constexpr int maxCount=64;

        int count=0;
        std::array<double,maxCount> nodes{};
        std::array<double,maxCount> weights{};

        /*! Newton's iteration on the normalized Hermite recurrence: the largest root first from the asymptotic guess,
         *  each next root from the previous ones; the weight 2/(H'_n)^2 of the normalized polynomials.
         */
        static SRCDGaussHermiteRule rule(const int& n)
        {
            if(n<1) throw std::invalid_argument("a Gauss-Hermite rule has at least one node");
            if(n>maxCount) throw std::invalid_argument("a Gauss-Hermite rule has at most "+std::to_string(maxCount)+" nodes");
            SRCDGaussHermiteRule r;
            r.count=n;
            const double piQuarter(0.7511255444649424828587030);   // pi^{-1/4}
            const int half((n+1)/2);
            double z(0.0);
            double pp(0.0);
            for(int i=0;i<half;++i)
            {
                if(i==0) z=std::sqrt(2.0*n+1.0)-1.85575*std::pow(2.0*n+1.0,-1.0/6.0);
                else if(i==1) z-=1.14*std::pow(static_cast<double>(n),0.426)/z;
                else if(i==2) z=1.86*z-0.86*r.nodes[0];
                else if(i==3) z=1.91*z-0.91*r.nodes[1];
                else z=2.0*z-r.nodes[static_cast<std::size_t>(i-2)];
                for(int iteration=0;iteration<200;++iteration)
                {
                    double p1(piQuarter);
                    double p2(0.0);
                    for(int j=1;j<=n;++j)
                    {
                        const double p3(p2);
                        p2=p1;
                        p1=z*std::sqrt(2.0/j)*p2-std::sqrt((j-1.0)/j)*p3;
                    }
                    pp=std::sqrt(2.0*n)*p2;
                    const double dz(p1/pp);
                    z-=dz;
                    if(std::abs(dz)<=1e-15*(1.0+std::abs(z)) && iteration>=2) break;
                }
                r.nodes[static_cast<std::size_t>(i)]=z;
                r.nodes[static_cast<std::size_t>(n-1-i)]=-z;
                r.weights[static_cast<std::size_t>(i)]=2.0/(pp*pp);
                r.weights[static_cast<std::size_t>(n-1-i)]=2.0/(pp*pp);
            }
            std::reverse(r.nodes.begin(),r.nodes.begin()+n);
            std::reverse(r.weights.begin(),r.weights.begin()+n);
            return r;
        }
    };

    template <class T>
    struct SRCDEmissionAverages
    {
        T meanRate;             // <alpha_k(n)> [1/s]
        T sizeWeightedRate;     // <n alpha_k(n)> [1/s]
        T equilibriumVacancy;   // the family's effective c^{v,eq}_k (family-level emission = family-level capture)
    };

    /*! The emission of the pyramid and the bipyramid by vacancy binding (manuscript eq:emission, eq:S-Eb,
     *  eq:S-em-moments), averaged over the family's log-normal by Gauss-Hermite quadrature:
     *
     *    xi_k(m) = 4 pi C~_k lambda_k sqrt(m)/Omega                                eq:emission
     *    alpha_k(m) = xi_k(m) Z_{k,v} Dbar^v exp(-E^b_k(m)/kT)                      eq:emission
     *    <g(n)>_k = (1/sqrt pi) sum_i w_i g(exp(mu_k + sqrt2 s_k x_i))              eq:S-em-moments
     *    dc_k/dt = -n_k <alpha_k>, dq_k/dt = -n_k <(2n - 1) alpha_k>               eq:S-em-moments
     *
     *  and the family's effective equilibrium vacancy concentration, <alpha_k>/(Delta^{-1/8} xi_k(m_bar) Z_{k,v}
     *  Dbar^v), at which the family-level emission balances the family-level capture of eq:sinkdensity (a choice of the
     *  code: the manuscript asks that the emission of eq:emission dissolve the family through Sigma^net and J^min).
     *  Templated on the scalar of the family's parameters, so that a model::ad::ForwardDual passes through.
     */
    struct SRCDGaussHermiteEmission
    {
        //! <g(n)> over the log-normal (mu, s): (1/sqrt pi) sum_i w_i g(exp(mu + sqrt2 s x_i)).
        template <class T, class G>
        static T logNormalAverage(const T& logMean, const T& logSd, const SRCDGaussHermiteRule& rule, G&& g)
        {
            using std::exp;
            T sum(0.0);
            for(int i=0;i<rule.count;++i)
            {
                const T size(exp(logMean+SRCDBasalEnergies::sqrtTwo*logSd*rule.nodes[static_cast<std::size_t>(i)]));
                sum=sum+rule.weights[static_cast<std::size_t>(i)]*g(size);
            }
            return sum/std::sqrt(SRCDBasalEnergies::pi);
        }

        //! eq:emission: xi_k(m) = 4 pi C~ lambda_k sqrt(m)/Omega.
        template <class T>
        static T captureStrength(const SRCDBasalEnergies::State& s, const T& m, const double& capacitance,
                                 const double& omega, const SRCDBasalInputs& in)
        {
            return 4.0*SRCDBasalEnergies::pi*capacitance*SRCDBasalEnergies::lengthOfSize(s,m,in)/omega;
        }

        //! eq:emission: alpha_k(m) = xi_k(m) Z_{k,v} Dbar^v exp(-E^b_k(m)/kT) [1/s].
        template <class T>
        static T singleClusterEmissionRate(const SRCDBasalEnergies::State& s, const T& m, const double& capacitance,
                                           const double& omega, const double& captureEfficiency, const double& vacancyDiffusivity,
                                           const double& vacancyFormationEnergyEV, const double& kT, const SRCDBasalInputs& in)
        {
            using std::exp;
            const T binding(SRCDBasalEnergies::bindingEnergyEV(s,m,vacancyFormationEnergyEV,in));
            return captureStrength(s,m,capacitance,omega,in)*captureEfficiency*vacancyDiffusivity*exp(-binding/kT);
        }

        /*! eq:S-em-moments: <alpha_k> and <n alpha_k> of a family of log-normal parameters p, and the effective
         *  c^{v,eq}_k. An empty family emits nothing; a monodisperse one is averaged at its mean size.
         */
        template <class T>
        static SRCDEmissionAverages<T> familyEmission(const SRCDBasalEnergies::State& s, const SRCDLogNormalParameters<T>& p,
                                                      const SRCDGaussHermiteRule& rule, const double& capacitance,
                                                      const double& omega, const double& captureEfficiency,
                                                      const double& vacancyDiffusivity, const double& vacancyFormationEnergyEV,
                                                      const double& kT, const SRCDBasalInputs& in)
        {
            using std::sqrt;
            SRCDEmissionAverages<T> e{T(0.0),T(0.0),T(0.0)};
            if(s!=SRCDBasalEnergies::pyramid && s!=SRCDBasalEnergies::bipyramid)
                throw std::invalid_argument("eq:emission: the binding-energy emission is the pyramid's and the bipyramid's");
            if(p.empty) return e;
            const T logSd(p.monodisperse ? T(0.0) : T(sqrt(p.logVariance)));
            const auto alpha=[&](const T& n)
            {
                return singleClusterEmissionRate(s,n,capacitance,omega,captureEfficiency,vacancyDiffusivity,vacancyFormationEnergyEV,kT,in);
            };
            e.meanRate=logNormalAverage(p.logMean,logSd,rule,alpha);
            e.sizeWeightedRate=logNormalAverage(p.logMean,logSd,rule,[&](const T& n){return n*alpha(n);});
            const T captureAtMean(SRCDLogNormalClosure::perimeterFactor(p)*captureStrength(s,p.meanSize,capacitance,omega,in)
                                  *captureEfficiency*vacancyDiffusivity);
            e.equilibriumVacancy=e.meanRate/captureAtMean;
            return e;
        }
    };
}
#endif
