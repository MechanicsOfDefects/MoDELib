/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Written for MoDELib from the zircaloy SRCD manuscript (Overleaf ea6fe45, Zr_SRCD_v7.tex). AIMMS's
 * model/kinetics/basal/basal_energies.hpp (commit 908940e) was read for the bracketing of the critical sizes and for
 * the order of the arithmetic, so that the two agree to the bit; nothing of it is copied
 * (include/SRCD/COPIED_FROM_AIMMS.md, "Written anew").
 */

#ifndef model_SRCDBasalEnergies_H_
#define model_SRCDBasalEnergies_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include <SRCDParameters.h>

namespace model
{
    /*! Everything the energies of the basal chain read, in SI (energies of the faults in J/m^2, the kink-pair
     *  energy in eV). Gathered from a parameter file by fromParameters(), from the file's own entries (the kernels'
     *  inputs), as AIMMS's kernels read them.
     */
    struct SRCDBasalInputs
    {
        double latticeA=0.0;            // a [m]
        double latticeC=0.0;            // c [m]
        double sTilde=0.0;              // slant-height factor of a {10-11} face (eq:sfp-shape)
        double lTilde=0.0;              // inclined-edge factor (eq:sfp-shape)
        double lambdaSfp=0.0;           // base-edge scale of the pyramid, sqrt(2) a (eq:Rsfp) [m]
        double lambdaSfbp=0.0;          // of the bipyramid, a (eq:Rsfbp) [m]
        double lambdaCf=0.0;            // radius scale of the faulted basal loop (eq:radius) [m]
        double lambdaCp=0.0;            // of the perfect basal loop [m]
        double b_b=0.0;                 // stair-rod partials of the base edges [m]
        double b_pi=0.0;                // Shockley partials of the inclined edges [m]
        double b_e=0.0;                 // equatorial partials of the bipyramid [m]
        double b_cf=0.0;                // |1/6<20-23>| [m]
        double b_cp=0.0;                // |[0001]| = c [m]
        double lineEnergyPrefactor=0.0; // Kbar = mu/(1-nu) [Pa], every partial and loop
        double gammaB=0.0;              // basal I1 fault [J/m^2]
        double gammaPi=0.0;             // pyramidal pi1 fault [J/m^2]
        double kappaP=1.0;              // partial line-energy factor of the pyramid and bipyramid
        double shearModulus=0.0;        // mu [Pa]
        double ledgeHeight=0.0;         // h [m]
        double debyeFrequency=0.0;      // nu_D [1/s]
        double kinkPairEnergy=0.0;      // 2 H_k [eV]

        template<int dim>
        static SRCDBasalInputs fromParameters(const SRCDParameters<dim>& p)
        {
            SRCDBasalInputs in;
            in.latticeA=p.input("lattice_a");
            in.latticeC=p.input("lattice_c");
            in.sTilde=p.input("s_tilde");
            in.lTilde=p.input("l_tilde");
            in.lambdaSfp=p.input("lambda_sfp");
            in.lambdaSfbp=p.input("lambda_sfbp");
            in.lambdaCf=p.input("lambda_cf");
            in.lambdaCp=p.input("lambda_cp");
            in.b_b=p.input("b_b");
            in.b_pi=p.input("b_pi");
            in.b_e=p.input("b_e");
            in.b_cf=p.input("burgers_cf");
            in.b_cp=p.input("burgers_cp");
            in.lineEnergyPrefactor=p.input("line_energy_prefactor");
            in.gammaB=p.input("fault_energy_cf");
            in.gammaPi=p.input("gamma_pi");
            in.kappaP=p.input("kappa_p");
            in.shearModulus=p.input("shear_modulus");
            in.ledgeHeight=p.input("ledge_height");
            in.debyeFrequency=p.input("debye_frequency");
            in.kinkPairEnergy=p.input("kink_pair_energy");
            return in;
        }
    };

    /*! The energies of the basal vacancy chain (manuscript sec:S-basal, sec:S-basal-data, sec:S-binding,
     *  sec:A-emission): the four states, the pyramid sfp, the bipyramid sfbp, the faulted loop cf and the perfect loop
     *  cp, as functions of their vacancy content m.
     *
     *    E_k(m) = f_k m + sqrt(m) Lambda_k(m)                                               eq:Ebasal
     *    f_sfp = a^2 (sqrt3/2 gamma_b + 3 s~ gamma_pi), f_sfbp = 3 s~ a^2 gamma_pi,
     *    f_cf = sqrt3/2 a^2 gamma_b, f_cp = 0
     *    Lambda_sfp  = kappa_p 3 lambda/(4 pi) sum_{j=b,pi} l~_j Kbar b_j^2 ln(lambda sqrt m / b_j)
     *    Lambda_sfbp = kappa_p 3 lambda/(4 pi) [Kbar b_e^2 ln(.. / b_e) + 2 l~ Kbar b_pi^2 ln(.. / b_pi)]
     *    Lambda_loop = Kbar b^2 lambda/2 ln(8 lambda sqrt m / (e^2 b))                       eq:Lbasal
     *    eps_k = dE_k/dm, E^b_k = E^f_v - eps_k                                             eq:S-Eb, eq:eps-loop, eq:eps-sfp
     *    Delta E_col, Delta E_bcol, Delta E_coal                                             eq:dEbasal
     *    m*_t: the largest root of Delta E_t on the vacancy ladder, the floor where there is none   eq:mstar
     *    Delta g_t = gamma_pi (1 - sqrt(m*_t/m))                                             eq:dg
     *    E_t = 2H_k - 2 (mu b_pi^2 h^3 Delta g_t / 8 pi)^{1/2},  nu_t = nu_D 3h/(s~ b_pi) e^{-E_t/kT} [m > m*_t]   eq:nu-col
     *    m_dis,sfp = (R_min/lambda_cf)^2,  m_dis,sfbp = (R_min/lambda_cp)^2, R_min = 1 nm     eq:mdis
     *    E_cav = A_v m^{2/3}, A_v = (36 pi)^{1/3} Omega^{2/3} gamma_s (a reference)          eq:Evc
     *    omega_c = f_adj/6, f_adj = min(1, c/(2 R_LL))                                       eq:omega-c
     *    the moments' changes by coalescence into a perfect loop                             eq:coal-cp
     *
     *  Templated on the scalar T of the size, so that a model::ad::ForwardDual passes through; the inputs are doubles.
     *  Energies in J unless the name ends in EV.
     *
     *  Choices of the code where the manuscript is silent, kept so that the result equals AIMMS's:
     *   - eq:mstar's ladder runs from m^min of the vacancy families (the floor) to 1e6 vacancies (the top). The
     *     function h(m) = Lambda-difference(m)/denominator - sqrt(m) is concave in ln m: its maximum is found by golden
     *     section, the floor is the gate if h < 0 there, else the largest root is bisected on m between the maximum and
     *     the top until the interval stops shrinking.
     *   - the driving force, the barrier and the rate are zero (the rate) or the gate's value at and below the gate.
     *   - the collapse rate the kinetics use is the rate at the gate, nu_D 3h/(s~ b_pi) e^{-2H_k/kT}.
     */
    struct SRCDBasalEnergies
    {
        static constexpr double pi=3.14159265358979323846;
        static constexpr double sqrtTwo=1.41421356237309504880;
        static constexpr double sqrtThree=1.73205080756887729353;
        static constexpr double eSquared=7.38905609893065022723;   // e^2 of the loop's logarithm (eq:Lbasal)
        static constexpr double defaultGateTop=1e6;                // the top of eq:mstar's vacancy ladder
        static constexpr double minimumStableRadius=1e-9;          // R_min [m] (eq:mdis)

        enum State : int {pyramid=0,bipyramid,faultedLoop,perfectLoop};
        enum Transition : int {col=0,bcol,coal};
        static constexpr int stateCount=4;
        static constexpr int transitionCount=3;

        static const char* stateName(const int& s)
        {
            static const char* names[stateCount]={"sfp","sfbp","cf","cp"};
            return names[s];
        }

        static const char* transitionName(const int& t)
        {
            static const char* names[transitionCount]={"col","bcol","coal"};
            return names[t];
        }

        static State stateOf(const std::string& name)
        {
            for(int s=0;s<stateCount;++s) if(name==stateName(s)) return static_cast<State>(s);
            throw std::invalid_argument("unknown basal state '"+name+"': one of sfp sfbp cf cp");
        }

        static Transition transitionOf(const std::string& name)
        {
            for(int t=0;t<transitionCount;++t) if(name==transitionName(t)) return static_cast<Transition>(t);
            throw std::invalid_argument("unknown basal transition '"+name+"': one of col bcol coal");
        }

        static double lengthScale(const State& s, const SRCDBasalInputs& in)
        {
            switch(s)
            {
                case pyramid: return in.lambdaSfp;
                case bipyramid: return in.lambdaSfbp;
                case faultedLoop: return in.lambdaCf;
                default: return in.lambdaCp;
            }
        }

        //! The base edge L of the pyramid and bipyramid, the radius R of a loop: lambda_k sqrt(m).
        template <class T>
        static T lengthOfSize(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            using std::sqrt;
            return lengthScale(s,in)*sqrt(m);
        }

        //! eq:Ebasal: the fault energy per vacancy f_k [J].
        static double faultEnergyPerVacancy(const State& s, const SRCDBasalInputs& in)
        {
            const double a2(in.latticeA*in.latticeA);
            switch(s)
            {
                case pyramid: return a2*(sqrtThree/2.0*in.gammaB+3.0*in.sTilde*in.gammaPi);
                case bipyramid: return 3.0*in.sTilde*a2*in.gammaPi;
                case faultedLoop: return sqrtThree/2.0*a2*in.gammaB;
                default: return 0.0;
            }
        }

        //! The pyramidal fault area per vacancy that a collapse removes, 3 s~ a^2 (eq:dEbasal, eq:mstar).
        static double pyramidalFaultAreaPerVacancy(const SRCDBasalInputs& in)
        {
            return 3.0*in.sTilde*in.latticeA*in.latticeA;
        }

        //! One straight partial per unit edge: l~_j Kbar b_j^2 ln(L/b_j).
        template <class T>
        static T partialLineTerm(const T& length, const double& burgers, const double& lengthFactor, const double& prefactor)
        {
            using std::log;
            return lengthFactor*prefactor*burgers*burgers*log(length/burgers);
        }

        //! Its slope in ln L: l~_j Kbar b_j^2.
        static double partialLineSlope(const double& burgers, const double& lengthFactor, const double& prefactor)
        {
            return lengthFactor*prefactor*burgers*burgers;
        }

        //! eq:Lbasal: the line coefficient Lambda_k(m) [J].
        template <class T>
        static T lineCoefficient(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            using std::log;
            const double K(in.lineEnergyPrefactor);
            const T length(lengthOfSize(s,m,in));
            switch(s)
            {
                case pyramid:
                    return in.kappaP*3.0*in.lambdaSfp/(4.0*pi)*(partialLineTerm(length,in.b_b,1.0,K)+partialLineTerm(length,in.b_pi,in.lTilde,K));
                case bipyramid:
                    return in.kappaP*3.0*in.lambdaSfbp/(4.0*pi)*(partialLineTerm(length,in.b_e,1.0,K)+partialLineTerm(length,in.b_pi,2.0*in.lTilde,K));
                case faultedLoop:
                    return K*in.b_cf*in.b_cf*in.lambdaCf/2.0*log(8.0*length/(eSquared*in.b_cf));
                default:
                    return K*in.b_cp*in.b_cp*in.lambdaCp/2.0*log(8.0*length/(eSquared*in.b_cp));
            }
        }

        //! eq:Ebasal: the formation energy E_k(m) [J].
        template <class T>
        static T formationEnergy(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            using std::sqrt;
            return faultEnergyPerVacancy(s,in)*m+sqrt(m)*lineCoefficient(s,m,in);
        }

        template <class T>
        static T formationEnergyEV(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            return formationEnergy(s,m,in)/SRCDConstants::eV_J;
        }

        /*! The emission energy eps_k(m) = dE_k/dm [J] (eq:eps-sfp for the pyramid and, by the same steps, the
         *  bipyramid; eq:eps-loop for the loops):
         *    f_s + kappa_p 3 lambda_s/(8 pi sqrt m) sum_j l~_j Kbar b_j^2 (1 + ln(lambda_s sqrt m / b_j)),
         *    f_k + Kbar b^2 lambda/(4 sqrt m) (1 + ln(8 lambda sqrt m / (e^2 b))).
         */
        template <class T>
        static T selfEnergySlope(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            using std::log;
            using std::sqrt;
            const double K(in.lineEnergyPrefactor);
            const T length(lengthOfSize(s,m,in));
            const T root(sqrt(m));
            const double fault(faultEnergyPerVacancy(s,in));
            switch(s)
            {
                case pyramid:
                {
                    const T sum(partialLineSlope(in.b_b,1.0,K)*(1.0+log(length/in.b_b))
                                +partialLineSlope(in.b_pi,in.lTilde,K)*(1.0+log(length/in.b_pi)));
                    return fault+in.kappaP*3.0*in.lambdaSfp/(8.0*pi*root)*sum;
                }
                case bipyramid:
                {
                    const T sum(partialLineSlope(in.b_e,1.0,K)*(1.0+log(length/in.b_e))
                                +partialLineSlope(in.b_pi,2.0*in.lTilde,K)*(1.0+log(length/in.b_pi)));
                    return fault+in.kappaP*3.0*in.lambdaSfbp/(8.0*pi*root)*sum;
                }
                case faultedLoop:
                    return fault+K*in.b_cf*in.b_cf*in.lambdaCf/(4.0*root)*(1.0+log(8.0*length/(eSquared*in.b_cf)));
                default:
                    return fault+K*in.b_cp*in.b_cp*in.lambdaCp/(4.0*root)*(1.0+log(8.0*length/(eSquared*in.b_cp)));
            }
        }

        template <class T>
        static T selfEnergySlopeEV(const State& s, const T& m, const SRCDBasalInputs& in)
        {
            return selfEnergySlope(s,m,in)/SRCDConstants::eV_J;
        }

        //! eq:S-Eb: E^b_k(m) = E^f_v - dE_k/dm [eV].
        template <class T>
        static T bindingEnergyEV(const State& s, const T& m, const double& vacancyFormationEnergyEV, const SRCDBasalInputs& in)
        {
            return vacancyFormationEnergyEV-selfEnergySlopeEV(s,m,in);
        }

        //! eq:dEbasal: the energy a transition releases at content m [J] (coal: two loops of content m each).
        template <class T>
        static T transitionEnergy(const Transition& t, const T& m, const SRCDBasalInputs& in)
        {
            switch(t)
            {
                case col: return formationEnergy(faultedLoop,m,in)-formationEnergy(pyramid,m,in);
                case bcol: return formationEnergy(perfectLoop,m,in)-formationEnergy(bipyramid,m,in);
                default: return formationEnergy(perfectLoop,T(2.0*m),in)-2.0*formationEnergy(faultedLoop,m,in);
            }
        }

        //! eq:mstar: the numerator of sqrt(m*), the difference of the line coefficients [J].
        static double gateNumerator(const Transition& t, const double& m, const SRCDBasalInputs& in)
        {
            switch(t)
            {
                case col: return lineCoefficient(faultedLoop,m,in)-lineCoefficient(pyramid,m,in);
                case bcol: return lineCoefficient(perfectLoop,m,in)-lineCoefficient(bipyramid,m,in);
                default: return sqrtTwo*lineCoefficient(perfectLoop,2.0*m,in)-2.0*lineCoefficient(faultedLoop,m,in);
            }
        }

        //! eq:mstar: the denominator, a fault area per vacancy times its fault energy [J].
        static double gateDenominator(const Transition& t, const SRCDBasalInputs& in)
        {
            if(t==coal) return sqrtThree*in.latticeA*in.latticeA*in.gammaB;
            return pyramidalFaultAreaPerVacancy(in)*in.gammaPi;
        }

        struct GateSolution
        {
            double gate=0.0;        // m*_t [vacancies]; the floor of the ladder when Delta E_t < 0 at every size
            int evaluations=0;      // evaluations of h(m), the bracketing's and the bisection's
            bool converged=true;    // false only if the bisection ran out of its count
            bool atFloor=false;     // Delta E_t < 0 over the whole ladder
        };

        /*! eq:mstar: the largest root of Delta E_t on the vacancy ladder [floor, top], by bracketing and bisection.
         *  Delta E_t(m) = sqrt(m) denominator h(m) with h(m) = numerator(m)/denominator - sqrt(m). Every Lambda is
         *  linear in ln m, so h is concave in x = ln m: the maximum by golden section, then the largest root between
         *  the maximum and the top (where h < 0, checked) bisected on m to round-off.
         */
        static GateSolution collapseGate(const Transition& t, const SRCDBasalInputs& in,
                                         const double& top=defaultGateTop, const double& floor=2.0, const int& maxIterations=400)
        {
            GateSolution g;
            const double denominator(gateDenominator(t,in));
            if(!(denominator>0.0)) throw std::invalid_argument("eq:mstar: the denominator (a fault area times a fault energy) must be positive");
            if(!(floor>0.0) || !(top>floor)) throw std::invalid_argument("eq:mstar: the vacancy ladder needs 0 < floor < top");
            const auto h=[&](const double& m)
            {
                ++g.evaluations;
                return gateNumerator(t,m,in)/denominator-std::sqrt(m);
            };
            constexpr double golden=0.61803398874989484820;
            double a(std::log(floor));
            double b(std::log(top));
            double x1(b-golden*(b-a));
            double x2(a+golden*(b-a));
            double h1(h(std::exp(x1)));
            double h2(h(std::exp(x2)));
            while(b-a>1e-12*(1.0+std::abs(a)+std::abs(b)))
            {
                if(h1<h2)
                {
                    a=x1; x1=x2; h1=h2;
                    x2=a+golden*(b-a); h2=h(std::exp(x2));
                }
                else
                {
                    b=x2; x2=x1; h2=h1;
                    x1=b-golden*(b-a); h1=h(std::exp(x1));
                }
            }
            double peak(std::exp(0.5*(a+b)));
            double hPeak(h(peak));
            const double hFloor(h(floor));       // the maximum may lie at the floor, which the search stops short of
            if(hFloor>hPeak)
            {
                peak=floor;
                hPeak=hFloor;
            }
            if(hPeak<0.0)
            {
                g.gate=floor;
                g.atFloor=true;
                return g;
            }
            if(!(h(top)<0.0)) throw std::runtime_error("eq:mstar: Delta E_t is not downhill at the top of the vacancy ladder");
            double lo(peak);
            double hi(top);
            for(int i=0;i<maxIterations;++i)
            {
                const double mid(0.5*(lo+hi));
                if(mid<=lo || mid>=hi)
                {
                    g.gate=0.5*(lo+hi);
                    return g;
                }
                if(h(mid)>=0.0) lo=mid; else hi=mid;
            }
            g.gate=0.5*(lo+hi);
            g.converged=false;
            return g;
        }

        struct CollapseGates
        {
            GateSolution col;
            GateSolution bcol;
            GateSolution coal;
        };

        static CollapseGates collapseGates(const SRCDBasalInputs& in, const double& top=defaultGateTop, const double& floor=2.0)
        {
            return {collapseGate(SRCDBasalEnergies::col,in,top,floor),collapseGate(SRCDBasalEnergies::bcol,in,top,floor),
                    collapseGate(SRCDBasalEnergies::coal,in,top,floor)};
        }

        //! The lower size bounds of the two basal loops: m^min_cf = m*_col, m^min_cp = min(m*_bcol, 2 m*_col).
        static double faultedLoopLowerBound(const CollapseGates& g)
        {
            return g.col.gate;
        }

        static double perfectLoopLowerBound(const CollapseGates& g)
        {
            return std::min(g.bcol.gate,2.0*g.col.gate);
        }

        //! eq:dg: the driving force per unit area of pyramidal fault removed [J/m^2]; 0 at and below the gate.
        template <class T>
        static T drivingForce(const T& m, const double& gate, const SRCDBasalInputs& in)
        {
            using std::max;
            using std::sqrt;
            if(m<=gate) return T(0.0);
            return in.gammaPi*max(1.0-sqrt(gate/m),0.0);
        }

        //! eq:nu-col: the largest reduction of the barrier, 2 (mu b_pi^2 h^3 gamma_pi/8 pi)^{1/2} [eV].
        static double barrierReductionEV(const SRCDBasalInputs& in)
        {
            return 2.0*std::sqrt(in.shearModulus*in.b_pi*in.b_pi*in.ledgeHeight*in.ledgeHeight*in.ledgeHeight
                                 *in.gammaPi/(8.0*pi))/SRCDConstants::eV_J;
        }

        //! eq:nu-col: the prefactor nu_D 3h/(s~ b_pi) [1/s].
        static double ratePrefactor(const SRCDBasalInputs& in)
        {
            return in.debyeFrequency*3.0*in.ledgeHeight/(in.sTilde*in.b_pi);
        }

        //! eq:nu-col: the kink-pair barrier E_t(m) [eV]; 2 H_k at and below the gate.
        template <class T>
        static T collapseBarrierEV(const T& m, const double& gate, const SRCDBasalInputs& in)
        {
            using std::sqrt;
            const T dg(drivingForce(m,gate,in));
            return in.kinkPairEnergy
                  -2.0*sqrt(in.shearModulus*in.b_pi*in.b_pi*in.ledgeHeight*in.ledgeHeight*in.ledgeHeight*dg/(8.0*pi))/SRCDConstants::eV_J;
        }

        //! eq:nu-col: the ledge-collapse rate nu_t(m) [1/s], 0 at and below the gate.
        template <class T>
        static T collapseRate(const T& m, const double& gate, const double& temperature, const SRCDBasalInputs& in)
        {
            using std::exp;
            if(m<=gate) return T(0.0);
            return ratePrefactor(in)*exp(-collapseBarrierEV(m,gate,in)/(SRCDConstants::kB_eV*temperature));
        }

        //! The constant of eq:basal-chain: the rate at the gate, nu_D 3h/(s~ b_pi) e^{-2 H_k/kT} [1/s].
        static double collapseRateAtGate(const double& temperature, const SRCDBasalInputs& in)
        {
            return ratePrefactor(in)*std::exp(-in.kinkPairEnergy/(SRCDConstants::kB_eV*temperature));
        }

        //! eq:mdis: the content of the basal platelet of radius R_min (one layer for sfp, two for sfbp).
        static double minimumStableSize(const State& s, const SRCDBasalInputs& in)
        {
            double scale(0.0);
            if(s==pyramid) scale=in.lambdaCf;
            else if(s==bipyramid) scale=in.lambdaCp;
            else throw std::invalid_argument("eq:mdis: m_dis is defined for the pyramid and the bipyramid");
            if(!(scale>0.0)) throw std::invalid_argument("eq:mdis: the platelet's radius scale must be positive");
            const double root(minimumStableRadius/scale);
            return root*root;
        }

        //! eq:Evc: A_v = (36 pi)^{1/3} Omega^{2/3} gamma_s [eV] (the cavity is a reference, not a state).
        static double cavityEnergyPrefactorEV(const double& omega, const double& surfaceEnergy)
        {
            return std::cbrt(36.0*pi)*std::pow(omega,2.0/3.0)*surfaceEnergy/SRCDConstants::eV_J;
        }

        //! E^b_cav(m) = E^f_v - (2/3) A_v m^{-1/3} [eV].
        template <class T>
        static T cavityBindingEnergyEV(const T& m, const double& vacancyFormationEnergyEV, const double& cavityPrefactorEV)
        {
            using std::pow;
            return vacancyFormationEnergyEV-2.0/3.0*cavityPrefactorEV*pow(m,-1.0/3.0);
        }

        //! The capture strength of a sphere of m atomic volumes, 4 pi r / Omega [1/m^2 per unit concentration].
        template <class T>
        static T cavityCaptureStrength(const T& m, const double& omega)
        {
            using std::cbrt;
            return 4.0*pi*cbrt(3.0*omega*m/(4.0*pi))/omega;
        }

        //! eq:nuc, eq:basal-chain: (1 - zeta) eps_c to the pyramid, zeta eps_c to the bipyramid.
        static std::array<double,2> nucleationSplit(const double& epsilonC, const double& zeta)
        {
            if(zeta<0.0 || zeta>1.0) throw std::invalid_argument("zeta is a fraction, 0 <= zeta <= 1");
            return {(1.0-zeta)*epsilonC,zeta*epsilonC};
        }

        //! eq:omega-c: f_adj = min(1, c/(2 R_LL)); 1 with no reach.
        template <class T>
        static T adjacentPlaneFraction(const double& latticeC, const T& reachRadius)
        {
            using std::min;
            if(reachRadius<=0.0) return T(1.0);
            return min(latticeC/(2.0*reachRadius),1.0);
        }

        //! eq:omega-c: omega_c = f_adj/6.
        template <class T>
        static T perfectLoopFraction(const double& latticeC, const T& reachRadius)
        {
            return adjacentPlaneFraction(latticeC,reachRadius)/6.0;
        }

        /*! eq:coal-cp: the rates of change of (n, c, q) of the faulted and the perfect basal loops by coalescence,
         *  given the rate per loop nu_LL phi_LL and omega_c. Returns {dn_cf, dc_cf, dq_cf, dn_cp, dc_cp, dq_cp}.
         */
        template <class T>
        static std::array<T,6> coalescenceRates(const T& n, const T& c, const T& q, const T& ratePerLoop, const T& omegaC)
        {
            const T r(omegaC*ratePerLoop);
            if(!(n>0.0)) return {T(0.0),T(0.0),T(0.0),T(0.0),T(0.0),T(0.0)};
            return {-2.0*r*n,-2.0*r*c,-2.0*r*q,r*n,r*(2.0*c),r*(2.0*q+2.0*c*c/n)};
        }
    };
}
#endif
