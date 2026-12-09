/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Copied from AIMMS at commit 908940e (material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/
 * kinetics/closure/capture_efficiencies.hpp), converted to MoDELib: class SRCDCaptureEfficiencies with static members,
 * species in the order of SRCDSpecies. Added: the nature bias beta_IV of manuscript eq:nature-bias, applied in AIMMS
 * by the rate kernels (rate_kernels.hpp, family_context); here an optional factor of the capture efficiency, 1 by
 * default (the AIMMS function bit for bit). Declared in include/SRCD/COPIED_FROM_AIMMS.md.
 */

#ifndef model_SRCDCaptureEfficiencies_H_
#define model_SRCDCaptureEfficiencies_H_

#include <cmath>

#include <SRCDFamilyGeometry.h>
#include <SRCDLogNormalClosure.h>

namespace model
{
    /*! Capture efficiencies and sink strengths (manuscript eq:Zsk, eq:chi, eq:nature-bias, eq:sinkdensity, eq:KL,
     *  eq:emission, eq:S-Jmin, eq:pm).
     *
     *    Z_{k,m} = Z0_m A_{h(k)}(p^m) X_{s(k),m} Pi_{k,m} [beta]           eq:Zsk
     *    A_a(p) = (p + p^-2)/2 (prismatic),  A_c(p) = p (basal)
     *    X = sqrt(chi) for a species of the family's character, 1 otherwise   eq:chi
     *    beta: beta_IV multiplies the interstitial species' capture on interstitial prismatic loops and divides the
     *          vacancy's capture on vacancy prismatic loops (eq:nature-bias; AIMMS applies it to i, 2i and 3i alike)
     *    S_k = Delta^{-1/8} sigma_k(m_bar) n_k                               eq:sinkdensity
     *    sigma_k(m) = 2 pi lambda sqrt(m)/Omega (loop), 4 pi C lambda sqrt(m)/Omega (pyramid, bipyramid)
     *    k_m^2 = sum_k Z_{k,m} S_k + Z_{N,m} A_a(p^m) rho_N                 eq:KL
     */
    struct SRCDCaptureEfficiencies
    {
        typedef SRCDFamilyGeometry G;
        static constexpr double pi=G::pi;
        static constexpr double boltzmannEVperK=8.617333262e-5;

        enum Species : int {v=0,i,i2,i3};

        static constexpr G::Character speciesCharacter(const int& m)
        {
            return m==v? G::vacancy : G::interstitial;
        }
        static constexpr int signedContentOf(const int& m)
        {
            return m==v? -1 : (m==i? +1 : (m==i2? +2 : +3));
        }
        //! eq:growth: +1 when species m has the character of family k
        static constexpr int characterSign(const int& k, const int& m)
        {
            return G::characterOf(k)==speciesCharacter(m)? +1 : -1;
        }

        //! eq:pm: p^m = exp(-dE/(6 kB T))
        template <class T>
        static T anisotropy(const T& migrationEnergySplitEV, const T& temperatureK)
        {
            using std::exp;
            return exp(-migrationEnergySplitEV/(6.0*boltzmannEVperK*temperatureK));
        }

        template <class T>
        static T orientationFactor(const G::Habit& habit, const T& p)
        {
            if(habit==G::prismatic) return 0.5*(p+1.0/(p*p));
            return p;
        }

        template <class T>
        static T networkOrientationFactor(const T& p) { return orientationFactor(G::prismatic,p); }

        template <class T>
        static T characterFactor(const G::Character& family, const G::Character& species, const T& chi)
        {
            using std::sqrt;
            return family==species? T(sqrt(chi)) : T(1.0);
        }

        template <class T>
        static T elasticBias(const int& m, const T& z0v, const T& z0i) { return m==v? z0v : z0i; }

        //! eq:Zsk (Pi = sipaFactor, 1 at zero stress); without the nature bias, AIMMS's capture_efficiency bit for bit.
        template <class T>
        static T captureEfficiency(const int& k, const int& m, const T& z0v, const T& z0i, const T& pm, const T& chi,
                                   const T& sipaFactor=T(1.0))
        {
            return elasticBias(m,z0v,z0i)*orientationFactor(G::habitOf(k),pm)
                  *characterFactor(G::characterOf(k),speciesCharacter(m),chi)*sipaFactor;
        }

        //! eq:Zsk with the nature bias of eq:nature-bias.
        template <class T>
        static T captureEfficiency(const int& k, const int& m, const T& z0v, const T& z0i, const T& pm, const T& chi,
                                   const T& sipaFactor, const T& natureAsymmetry)
        {
            // As AIMMS's rate kernels apply it (family_context): Z beta or Z / beta, never Z (1 / beta).
            const T z(captureEfficiency(k,m,z0v,z0i,pm,chi,sipaFactor));
            if(natureAsymmetry==1.0 || G::habitOf(k)!=G::prismatic) return z;
            if(G::characterOf(k)==G::interstitial) return m!=v? T(z*natureAsymmetry) : z;
            return m==v? T(z/natureAsymmetry) : z;
        }

        template <class T>
        static T networkBias(const int& m, const T& zN) { return m==v? T(1.0) : zN; }

        //! eq:KL: Z_{N,m} A_N(p^m) rho_N
        template <class T>
        static T networkSink(const int& m, const T& zN, const T& pm, const T& networkDensity)
        {
            return networkBias(m,zN)*networkOrientationFactor(pm)*networkDensity;
        }

        template <class T>
        static T capacitancePerEdge(const int& k, const T& cSfp, const T& cSfbp)
        {
            switch(G::shapeOf(k))
            {
                case G::pyramid: return cSfp;
                case G::bipyramid: return cSfbp;
                default: return T(0.0);
            }
        }

        //! eq:emission, eq:S-Jmin: sigma_k(m)
        template <class T>
        static T singleClusterCaptureStrength(const int& k, const T& size, const T& lambda, const T& omega,
                                              const T& cSfp, const T& cSfbp)
        {
            const T length(G::lengthOfSize(lambda,size));
            if(G::isLoop(k)) return 2.0*pi*length/omega;
            return 4.0*pi*capacitancePerEdge(k,cSfp,cSfbp)*length/omega;
        }

        //! eq:sinkdensity
        template <class T>
        static T sinkDensity(const int& k, const SRCDLogNormalParameters<T>& p, const T& n, const T& lambda, const T& omega,
                             const T& cSfp, const T& cSfbp)
        {
            if(p.empty) return T(0.0);
            return SRCDLogNormalClosure::perimeterFactor(p)*singleClusterCaptureStrength(k,p.meanSize,lambda,omega,cSfp,cSfbp)*n;
        }

        //! eq:KL over the ten families
        template <class T>
        static T sinkStrength(const T captureEfficiencies[10], const T sinkDensities[10], const T& networkTerm)
        {
            T total(networkTerm);
            for(int k=0;k<10;++k) total=total+captureEfficiencies[k]*sinkDensities[k];
            return total;
        }
    };
}
#endif
