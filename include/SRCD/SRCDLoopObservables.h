/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDLoopObservables_H_
#define model_SRCDLoopObservables_H_

#include <array>
#include <cmath>
#include <vector>

#include <SRCDFamilyGeometry.h>
#include <SRCDKinetics.h>
#include <SRCDState.h>

namespace model
{
    /*! What a state says about the loop populations, and what a TEM count of them reports (manuscript eq:lognormal,
     *  eq:radius, eq:gate, eq:visible-observables, tab:visibility-cuts).
     *
     *  A family with moments (n, c, q) has the mean size m_bar = c/n, the width Delta = q n / c^2 (at least 1), the
     *  number density N = n / Omega and the length lambda sqrt(m_bar): the loop's radius (its diameter twice it), the
     *  pyramid's and bipyramid's base edge (its "diameter" the edge itself). A family is present when it holds at least
     *  1e-100 clusters and defects per host atom, a positive second moment and at least as many defects as clusters
     *  (the integrator's admissibility, SRCDMeanField::admissible); otherwise its density and size are 0 and its width 1.
     *
     *  eq:visible-observables: a count sees the loops whose diameter exceeds d_cut. Each family's log-normal in the size
     *  is cut at m_cut = (d_cut / (2 lambda))^2, and with Theta^(j)(m_cut) = 1/2 erfc((ln m_cut - mu - j s^2)/(s sqrt 2)),
     *  s^2 = ln Delta, mu = ln m_bar - s^2 / 2 (a step at m_bar when s = 0; 0 for an empty family; 1 at d_cut = 0),
     *
     *      N_vis = sum_k N_k Theta^(0)_k,   d_vis = sum_k N_k d_k Delta_k^(-1/8) Theta^(1/2)_k / N_vis,
     *
     *  with d_k = 2 lambda_k sqrt(m_bar_k): d_k Delta_k^(-1/8) = 2 lambda_k <sqrt m>_k is the mean of the loops' own
     *  diameters, what a count measures. The prismatic habit is the six a-loop families, the basal habit cf and cp.
     */
    struct SRCDLoopObservables
    {
        typedef SRCDFamilyGeometry G;
        static constexpr int F=SRCDFamilies::size;
        static constexpr double familyFloor=1e-100;

        struct Population
        {
            std::array<double,F> numberDensity{};   // [1/m^3]
            std::array<double,F> meanSize{};        // m_bar
            std::array<double,F> width{};           // Delta
            std::array<double,F> length{};          // lambda sqrt(m_bar) [m]
            std::array<double,F> meanDiameter{};    // 2 R for a loop, the base edge for the pyramid and bipyramid [m]
        };

        struct Visible
        {
            double density=0.0;    // N_vis [1/m^3]
            double diameter=0.0;   // d_vis [m]; 0 where no loop is visible
        };

        static Population population(const double* state,const SRCDKineticInputs& in)
        {
            Population p;
            const int n0(SRCDState::blocks[SRCDState::numberOfClusters].first);
            const int c0(SRCDState::blocks[SRCDState::storedDefects].first);
            const int q0(SRCDState::blocks[SRCDState::secondMoment].first);
            for(int k=0;k<F;++k)
            {
                const double n(state[n0+k]), c(state[c0+k]), q(state[q0+k]);
                const bool present(n>=familyFloor && c>=familyFloor && q>0.0 && c>=n);
                p.meanSize[k]=present? c/n : 0.0;
                p.width[k]=present? std::max(q*n/(c*c),1.0) : 1.0;
                p.numberDensity[k]=(present? n : 0.0)/in.omega;
                p.length[k]=in.lambda[k]*std::sqrt(p.meanSize[k]);
                p.meanDiameter[k]=G::isLoop(k)? 2.0*p.length[k] : p.length[k];
            }
            return p;
        }

        //! Theta^(j)(m_cut) of eq:gate for any real j.
        static double thresholdFraction(const double& meanSize,const double& width,const double& cutSize,const double& j)
        {
            if(!(meanSize>0.0)) return 0.0;
            if(cutSize<=0.0) return 1.0;
            const double s2(std::log(std::max(width,1.0)));
            const double s(std::sqrt(s2));
            if(!(s>0.0)) return meanSize>cutSize? 1.0 : 0.0;
            const double mu(std::log(meanSize)-0.5*s2);
            return 0.5*std::erfc((std::log(cutSize)-mu-j*s2)/(s*std::sqrt(2.0)));
        }

        //! eq:visible-observables over the given families at the cut d_cut [m].
        static Visible visible(const Population& p,const SRCDKineticInputs& in,const std::vector<int>& families,
                               const double& cut)
        {
            Visible v;
            double weighted(0.0);
            for(const int& k : families)
            {
                const double diameter(p.meanDiameter[k]*std::pow(p.width[k],-0.125));
                if(cut<=0.0)
                {
                    v.density+=p.numberDensity[k];
                    weighted+=p.numberDensity[k]*diameter;
                    continue;
                }
                const double ratio(cut/(2.0*in.lambda[k]));
                const double mCut(ratio*ratio);
                v.density+=p.numberDensity[k]*thresholdFraction(p.meanSize[k],p.width[k],mCut,0.0);
                weighted+=p.numberDensity[k]*diameter*thresholdFraction(p.meanSize[k],p.width[k],mCut,0.5);
            }
            v.diameter=v.density>0.0? weighted/v.density : 0.0;
            return v;
        }

        static std::vector<int> prismatic() { return {G::a1,G::a2,G::a3,G::a1v,G::a2v,G::a3v}; }
        static std::vector<int> basal() { return {G::cf,G::cp}; }
    };
}
#endif
