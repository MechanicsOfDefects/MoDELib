/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Copied from AIMMS at commit 908940e (material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/
 * kinetics/closure/log_normal_closure.hpp), converted to MoDELib: class SRCDLogNormalClosure with static members, the
 * gate's moment order a real number (manuscript eq:gate, j in R; for j = 0, 1, 2 the arithmetic is AIMMS's). Declared
 * in include/SRCD/COPIED_FROM_AIMMS.md.
 */

#ifndef model_SRCDLogNormalClosure_H_
#define model_SRCDLogNormalClosure_H_

#include <cmath>
#include <limits>

namespace model
{
    /*! The parameters of the log-normal reconstructed from the three moments (n, c, q) of one family
     *  (manuscript eq:lognormal): mean size m_bar = c/n, width Delta = q n / c^2 = exp(s^2), mu = ln m_bar - s^2/2.
     */
    template <class T>
    struct SRCDLogNormalParameters
    {
        T meanSize;        // m_bar
        T width;           // Delta
        T logMean;         // mu
        T logVariance;     // s^2 (0 for a monodisperse family)
        bool empty;        // n <= 0 or c <= 0
        bool monodisperse; // s^2 = 0 after the clamp
    };

    /*! The log-normal moment closure of the zircaloy SRCD (manuscript sec:moments: eq:lognormal-shape,
     *  eq:lognormal, eq:frac-moments, eq:gate, eq:Delta18, eq:S-LN-gen; the smooth closure eq:smooth-width and
     *  eq:smooth-activation).
     *
     *    <n^a> = m_bar^a Delta^{a(a-1)/2}                                  eq:frac-moments
     *    <n^{a+p}>/<n^p> = m_bar^a Delta^{a(a-1)/2 + a p}                  eq:S-LN-gen
     *    <n^{1/2}>/sqrt(m_bar) = Delta^{-1/8}                              eq:Delta18
     *    Theta^(j)(m_theta) = erfc((ln m_theta - mu - j s^2)/(s sqrt 2))/2 eq:gate
     *    s_eps^2 = (x + sqrt(x^2 + 4 eps^2))/2, x = ln Delta               eq:smooth-width
     *    a = h(n/n_on) h((m_bar - 1)/delta)                                 eq:smooth-activation
     *
     *  Templated on the scalar T, so that a model::ad::ForwardDual passes through every function (with
     *  `using std::...` beside the calls, the dual's functions are found by argument-dependent lookup).
     *
     *  Degenerate cases (choices of the code where the manuscript states none; COPIED_FROM_AIMMS.md):
     *   - n <= 0 or c <= 0: the empty family (m_bar 0, Delta 1); every average, gate and density 0, the fraction below
     *     a threshold 1.
     *   - Delta < 1 with eps = 0: s^2 clamped to 0 (a round-off guard).
     *   - s^2 = 0: the gate is the step at m_bar (1/2 at equality), the density 0.
     *   - m_theta <= 0: Theta = 1. A size <= 0 given to the density: 0.
     *   - c^2 below the smallest normal number: Delta = (q/c)(n/c) in place of q n / c^2 (the products underflow).
     */
    struct SRCDLogNormalClosure
    {
        static constexpr double pi=3.14159265358979323846;
        static constexpr double sqrtTwo=1.41421356237309504880;
        static constexpr double sqrtTwoPi=2.50662827463100050242;

        //! eq:smooth-width, written without the cancellation of the sum below Delta = 1.
        template <class T>
        static T smoothLogVariance(const T& x, const double& widthFloor)
        {
            using std::sqrt;
            const T root(sqrt(x*x+4.0*widthFloor*widthFloor));
            if(x>=0.0) return 0.5*(x+root);
            return 2.0*widthFloor*widthFloor/(root-x);
        }

        //! Delta = q n / c^2, with the ratios (q/c)(n/c) only where c^2 is below the smallest normal number.
        template <class T>
        static T widthFromMoments(const T& n, const T& c, const T& q)
        {
            const T numerator(q*n);
            const T denominator(c*c);
            constexpr double smallestNormal=2.2250738585072014e-308;
            if(!(denominator>=smallestNormal)) return (q/c)*(n/c);
            return numerator/denominator;
        }

        //! eq:lognormal. widthFloor = eps > 0 gives the smooth width; 0 the clamp.
        template <class T>
        static SRCDLogNormalParameters<T> parameters(const T& n, const T& c, const T& q, const double& widthFloor=0.0)
        {
            using std::exp;
            using std::log;
            SRCDLogNormalParameters<T> p{T(0.0),T(1.0),T(0.0),T(0.0),false,true};
            if(n<=0.0 || c<=0.0)
            {
                p.empty=true;
                return p;
            }
            p.meanSize=c/n;
            if(widthFloor>0.0 && q>0.0)
            {
                const T s2(smoothLogVariance(T(log(widthFromMoments(n,c,q))),widthFloor));
                p.width=exp(s2);
                p.monodisperse=false;
                p.logVariance=s2;
                p.logMean=log(p.meanSize)-0.5*s2;
                return p;
            }
            p.width=widthFromMoments(n,c,q);
            T s2(log(p.width));
            if(s2<=0.0)
            {
                s2=T(0.0);
                p.width=T(1.0);
                p.monodisperse=true;
            }
            else
            {
                p.monodisperse=false;
            }
            p.logVariance=s2;
            p.logMean=log(p.meanSize)-0.5*s2;
            return p;
        }

        //! eq:smooth-activation: h(z) = f(z)/(f(z)+f(1-z)), f(z) = exp(-1/z); exactly 0 below 1/745, 1 above 1 - 1/745.
        template <class T>
        static T smoothStep(const T& z)
        {
            using std::exp;
            constexpr double underflow=1.0/745.0;
            if(z<=underflow) return T(0.0);
            if(z>=1.0-underflow) return T(1.0);
            const T a(exp(-1.0/z));
            const T b(exp(-1.0/(1.0-z)));
            return a/(a+b);
        }

        //! eq:smooth-activation: a = h(n/n_on) h((m_bar-1)/delta).
        template <class T>
        static T activation(const SRCDLogNormalParameters<T>& p, const T& n, const double& activationNumber, const double& activationWidth)
        {
            if(p.empty) return T(0.0);
            const T bySize(smoothStep(T((p.meanSize-1.0)/activationWidth)));
            if(bySize<=0.0) return bySize;
            return smoothStep(T(n/activationNumber))*bySize;
        }

        //! eq:frac-moments
        template <class T>
        static T fractionalMoment(const SRCDLogNormalParameters<T>& p, const double& a)
        {
            using std::pow;
            if(p.empty) return T(0.0);
            if(a==0.0) return T(1.0);
            if(p.monodisperse) return pow(p.meanSize,a);
            return pow(p.meanSize,a)*pow(p.width,0.5*a*(a-1.0));
        }

        //! eq:S-LN-gen
        template <class T>
        static T weightedMomentRatio(const SRCDLogNormalParameters<T>& p, const double& a, const double& weightExponent)
        {
            using std::pow;
            if(p.empty) return T(0.0);
            if(a==0.0) return T(1.0);
            if(p.monodisperse) return pow(p.meanSize,a);
            return pow(p.meanSize,a)*pow(p.width,0.5*a*(a-1.0)+a*weightExponent);
        }

        //! Delta^e
        template <class T>
        static T widthPower(const SRCDLogNormalParameters<T>& p, const double& exponent)
        {
            using std::pow;
            if(p.empty || p.monodisperse || exponent==0.0) return T(1.0);
            return pow(p.width,exponent);
        }

        //! eq:Delta18: Delta^{-1/8}
        template <class T>
        static T perimeterFactor(const SRCDLogNormalParameters<T>& p)
        {
            return widthPower(p,-0.125);
        }

        //! eq:lognormal-shape: the density phi(n).
        template <class T>
        static T density(const SRCDLogNormalParameters<T>& p, const T& size)
        {
            using std::exp;
            using std::log;
            using std::sqrt;
            if(p.empty || p.monodisperse || size<=0.0) return T(0.0);
            const T s(sqrt(p.logVariance));
            const T z((log(size)-p.logMean)/s);
            return exp(-0.5*z*z)/(size*s*sqrtTwoPi);
        }

        //! mu + j s^2, the mean of ln n of the distribution weighted by n^j.
        template <class T>
        static T shiftedLogMean(const SRCDLogNormalParameters<T>& p, const double& momentOrder)
        {
            return p.logMean+momentOrder*p.logVariance;
        }

        //! eq:gate: Theta^(j)(m_theta), the fraction of the j-th moment above the threshold.
        template <class T>
        static T gateAbove(const SRCDLogNormalParameters<T>& p, const T& threshold, const double& momentOrder)
        {
            using std::erfc;
            using std::log;
            using std::sqrt;
            if(p.empty) return T(0.0);
            if(threshold<=0.0) return T(1.0);
            // an infinite threshold (P14's gate on a crystal with no absorbing face, d = infinity): nothing lies above
            // it, exactly; the quotient below would give the dual numbers' derivative infinity times zero
            if(!(threshold<std::numeric_limits<double>::infinity())) return T(0.0);
            if(p.monodisperse)
            {
                if(threshold<p.meanSize) return T(1.0);
                if(threshold>p.meanSize) return T(0.0);
                return T(0.5);
            }
            const T argument((log(threshold)-shiftedLogMean(p,momentOrder))/(sqrt(p.logVariance)*sqrtTwo));
            return 0.5*erfc(argument);
        }

        //! 1 - Theta^(j)(m_theta), as erfc(-x)/2 so that a small fraction below keeps its digits.
        template <class T>
        static T gateBelow(const SRCDLogNormalParameters<T>& p, const T& threshold, const double& momentOrder)
        {
            using std::erfc;
            using std::log;
            using std::sqrt;
            if(p.empty) return T(1.0);
            if(threshold<=0.0) return T(0.0);
            if(!(threshold<std::numeric_limits<double>::infinity())) return T(1.0);   // gateAbove's infinite threshold
            if(p.monodisperse)
            {
                if(threshold<p.meanSize) return T(0.0);
                if(threshold>p.meanSize) return T(1.0);
                return T(0.5);
            }
            const T argument((log(threshold)-shiftedLogMean(p,momentOrder))/(sqrt(p.logVariance)*sqrtTwo));
            return 0.5*erfc(-argument);
        }

        //! Theta^(j) {n, c, q}_j for j = 0, 1, 2 (above or below the threshold).
        template <class T>
        static void gatedMoments(const SRCDLogNormalParameters<T>& p, const T& n, const T& c, const T& q, const T& threshold,
                                 const bool& above, T out[3])
        {
            const T moments[3]={n,c,q};
            for(int j=0;j<3;++j)
            {
                out[j]=(above? gateAbove(p,threshold,double(j)) : gateBelow(p,threshold,double(j)))*moments[j];
            }
        }
    };
}
#endif
