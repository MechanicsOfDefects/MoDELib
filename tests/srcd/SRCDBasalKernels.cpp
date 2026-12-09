/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 4: evaluates the basal chain's energies, critical sizes, collapse rates and Gauss-Hermite emission for
// python/srcd/validation/validate_pr.py, one request a line, one answer a line (numbers as %.17g). The basal inputs
// are read from a parameter file of Library/SRCD/ (SRCDBasalInputs::fromParameters), as AIMMS's kernels read theirs.
//
// Usage: SRCDBasalKernels PARAMETER_FILE REQUEST_FILE OUTPUT_FILE
//
// Requests (states sfp sfbp cf cp; transitions col bcol coal; a kappa of -1 keeps the file's kappa_p):
//   diag T                       -> m*_col m*_bcol m*_coal, their evaluation counts and at_floor flags (3 x 3),
//                                   m_min of a1 ... cp (10), m_dis sfp sfbp, f_k in meV (4), nu_col nu_bcol,
//                                   the rate prefactor and the largest barrier reduction (eV)
//   gates kappa top              -> (gate evaluations converged at_floor) for col bcol coal, floor m_min_vacancy
//   kappafor target lo hi        -> the kappa_p at which m*_col = target, by bisection in [lo, hi]
//   energy state m kappa         -> E_k (eV), Lambda_k (J), dE_k/dm (eV), E^b_k (eV), f_k (eV)
//   energyd state m kappa        -> dE_k/dm (eV) and its derivative in m (model::ad::ForwardDual<1>)
//   trans t m kappa              -> Delta E_t (eV)
//   rate t m T gate              -> Delta g (J/m^2), E_t (eV), nu_t (1/s), nu_t at the gate; gate -1: the file's
//   emit state m T z D           -> alpha_k(m) (1/s)
//   cavity m gamma_s T z D       -> A_v (eV), E^b_cav (eV), alpha_cav (1/s)
//   rule n                       -> the n nodes, then the n weights
//   family state n c q z D T nodes   -> <alpha>, <n alpha>, n <alpha>, <n alpha>/<alpha>, c^{v,eq}_k
//   familyd state n c q z D T nodes  -> <alpha>, <n alpha> and c^{v,eq}_k, each with its derivatives in (n, c, q)
//   zd T                         -> Z_{sfp,v}, Z_{sfbp,v} (eq:Zsk) and Dbar^v (eq:Deff) of the file at T
//   split eps zeta               -> (1 - zeta) eps, zeta eps
//   omegac R                     -> f_adj, omega_c (eq:omega-c)
//   coal n c q rate omega        -> dn dc dq of cf, then of cp (eq:coal-cp)
//   crossing state gamma_s lo hi kappa -> the size at which the state's formation energy equals the cavity's (bisection)
//   kappaflip t lo hi            -> the kappa_p at which the transition's critical size drops to the floor (bisection)
//   nugate T twoHk               -> nu_t at the gate with the kink-pair energy 2 H_k given (eV)
//   emitk state m T z D kappa    -> alpha_k(m) (1/s) at the kappa_p given
//   critical kind cv T kappa gamma_s -> the size at which E^b (kind sfp or cav) equals -kT ln c^v in [1.5, 1e6]
//                                   (tab:S-novc), by bisection; -1 where there is no sign change (stable)

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDBasalEnergies.h>
#include <SRCDCaptureEfficiencies.h>
#include <SRCDFamilyGeometry.h>
#include <SRCDGaussHermiteEmission.h>
#include <SRCDLogNormalClosure.h>
#include <SRCDParameters.h>
#include <SRCDTransport.h>
#include <Numerics/ForwardDual.h>

using namespace model;
typedef ad::ForwardDual<1> Dual1;
typedef ad::ForwardDual<3> Dual3;
typedef SRCDBasalEnergies BE;
typedef SRCDGaussHermiteEmission GH;

namespace
{
    std::string number(const double& x)
    {
        char buffer[40];
        std::snprintf(buffer,sizeof(buffer),"%.17g",x);
        return buffer;
    }

    template <class... Args>
    std::string join(const Args&... xs)
    {
        std::string s;
        for(const double& x : {static_cast<double>(xs)...})
        {
            if(!s.empty()) s+=" ";
            s+=number(x);
        }
        return s;
    }

    std::string withDerivatives(const Dual3& x)
    {
        return join(x.v,x.d[0],x.d[1],x.d[2]);
    }

    struct Context
    {
        const SRCDParameters<3>& p;
        const SRCDBasalInputs basal;
        const double floor;
        const BE::CollapseGates gates;

        explicit Context(const SRCDParameters<3>& p_in)
        /* init */ : p(p_in)
        /* init */,basal(SRCDBasalInputs::fromParameters(p_in))
        /* init */,floor(p_in.input("m_min_vacancy"))
        /* init */,gates(BE::collapseGates(basal,BE::defaultGateTop,floor))
        {
        }

        SRCDBasalInputs withKappa(const double& kappa) const
        {
            SRCDBasalInputs in(basal);
            if(kappa>=0.0) in.kappaP=kappa;
            return in;
        }

        double capacitance(const BE::State& s) const
        {
            return s==BE::pyramid? p.input("c_sfp") : p.input("c_sfbp");
        }
    };

    std::string gateRecord(const BE::GateSolution& g)
    {
        return join(g.gate,g.evaluations,g.converged?1.0:0.0,g.atFloor?1.0:0.0);
    }

    std::string answer(const Context& x, const std::string& line)
    {
        std::istringstream ss(line);
        std::string op;
        ss>>op;
        const SRCDParameters<3>& p(x.p);
        const double omega(p.input("omega"));
        const double efv(p.input("e_f_v"));
        if(op=="diag")
        {
            double T;
            ss>>T;
            std::string s(gateRecord(x.gates.col)+" "+gateRecord(x.gates.bcol)+" "+gateRecord(x.gates.coal));
            for(int k=0;k<SRCDFamilies::size;++k)
            {
                double mMin(SRCDFamilyGeometry::polarityOf(k)>0? p.input("m_min_interstitial") : p.input("m_min_vacancy"));
                if(k==SRCDFamilyGeometry::cf) mMin=BE::faultedLoopLowerBound(x.gates);
                if(k==SRCDFamilyGeometry::cp) mMin=BE::perfectLoopLowerBound(x.gates);
                s+=" "+number(mMin);
            }
            s+=" "+join(BE::minimumStableSize(BE::pyramid,x.basal),BE::minimumStableSize(BE::bipyramid,x.basal));
            for(int st=0;st<BE::stateCount;++st)
                s+=" "+number(BE::faultEnergyPerVacancy(static_cast<BE::State>(st),x.basal)/SRCDConstants::eV_J*1e3);
            s+=" "+join(BE::collapseRateAtGate(T,x.basal),BE::collapseRateAtGate(T,x.basal),BE::ratePrefactor(x.basal),
                        BE::barrierReductionEV(x.basal));
            return s;
        }
        if(op=="gates")
        {
            double kappa,top;
            ss>>kappa>>top;
            const BE::CollapseGates g(BE::collapseGates(x.withKappa(kappa),top,x.floor));
            return gateRecord(g.col)+" "+gateRecord(g.bcol)+" "+gateRecord(g.coal);
        }
        if(op=="kappafor")
        {
            double target,lo,hi;
            ss>>target>>lo>>hi;
            // m*_col falls as kappa_p rises
            for(int i=0;i<200;++i)
            {
                const double mid(0.5*(lo+hi));
                if(mid<=lo || mid>=hi) break;
                if(BE::collapseGate(BE::col,x.withKappa(mid),BE::defaultGateTop,x.floor).gate>target) lo=mid; else hi=mid;
            }
            return number(0.5*(lo+hi));
        }
        if(op=="energy" || op=="energyd")
        {
            std::string name;
            double m,kappa;
            ss>>name>>m>>kappa;
            const BE::State s(BE::stateOf(name));
            const SRCDBasalInputs in(x.withKappa(kappa));
            if(op=="energyd")
            {
                const Dual1 slope(BE::selfEnergySlopeEV(s,Dual1::variable(m,0),in));
                return join(slope.v,slope.d[0]);
            }
            return join(BE::formationEnergyEV(s,m,in),BE::lineCoefficient(s,m,in),BE::selfEnergySlopeEV(s,m,in),
                        BE::bindingEnergyEV(s,m,efv,in),BE::faultEnergyPerVacancy(s,in)/SRCDConstants::eV_J);
        }
        if(op=="trans")
        {
            std::string name;
            double m,kappa;
            ss>>name>>m>>kappa;
            return number(BE::transitionEnergy(BE::transitionOf(name),m,x.withKappa(kappa))/SRCDConstants::eV_J);
        }
        if(op=="rate")
        {
            std::string name;
            double m,T,gate;
            ss>>name>>m>>T>>gate;
            const BE::Transition t(BE::transitionOf(name));
            if(t==BE::coal) throw std::invalid_argument("eq:nu-col is for col or bcol");
            if(gate<0.0) gate=t==BE::col? x.gates.col.gate : x.gates.bcol.gate;
            return join(BE::drivingForce(m,gate,x.basal),BE::collapseBarrierEV(m,gate,x.basal),
                        BE::collapseRate(m,gate,T,x.basal),BE::collapseRateAtGate(T,x.basal));
        }
        if(op=="emit")
        {
            std::string name;
            double m,T,z,D;
            ss>>name>>m>>T>>z>>D;
            const BE::State s(BE::stateOf(name));
            return number(GH::singleClusterEmissionRate(s,m,x.capacitance(s),omega,z,D,efv,SRCDConstants::kB_eV*T,x.basal));
        }
        if(op=="cavity")
        {
            double m,gammaS,T,z,D;
            ss>>m>>gammaS>>T>>z>>D;
            const double av(BE::cavityEnergyPrefactorEV(omega,gammaS));
            const double eb(BE::cavityBindingEnergyEV(m,efv,av));
            return join(av,eb,BE::cavityCaptureStrength(m,omega)*z*D*std::exp(-eb/(SRCDConstants::kB_eV*T)));
        }
        if(op=="rule")
        {
            int n;
            ss>>n;
            const SRCDGaussHermiteRule r(SRCDGaussHermiteRule::rule(n));
            std::string s;
            for(int i=0;i<n;++i) s+=(s.empty()?"":" ")+number(r.nodes[static_cast<std::size_t>(i)]);
            for(int i=0;i<n;++i) s+=" "+number(r.weights[static_cast<std::size_t>(i)]);
            return s;
        }
        if(op=="family" || op=="familyd")
        {
            std::string name;
            double n,c,q,z,D,T;
            int nodes;
            ss>>name>>n>>c>>q>>z>>D>>T>>nodes;
            const BE::State s(BE::stateOf(name));
            const SRCDGaussHermiteRule rule(SRCDGaussHermiteRule::rule(nodes));
            const double kT(SRCDConstants::kB_eV*T);
            if(op=="familyd")
            {
                const SRCDLogNormalParameters<Dual3> pd(SRCDLogNormalClosure::parameters(Dual3::variable(n,0),Dual3::variable(c,1),Dual3::variable(q,2)));
                const SRCDEmissionAverages<Dual3> e(GH::familyEmission(s,pd,rule,x.capacitance(s),omega,z,D,efv,kT,x.basal));
                return withDerivatives(e.meanRate)+" "+withDerivatives(e.sizeWeightedRate)+" "+withDerivatives(e.equilibriumVacancy);
            }
            const SRCDLogNormalParameters<double> pl(SRCDLogNormalClosure::parameters(n,c,q));
            const SRCDEmissionAverages<double> e(GH::familyEmission(s,pl,rule,x.capacitance(s),omega,z,D,efv,kT,x.basal));
            const double size(e.meanRate>0.0? e.sizeWeightedRate/e.meanRate : pl.meanSize);
            return join(e.meanRate,e.sizeWeightedRate,n*e.meanRate,size,e.equilibriumVacancy);
        }
        if(op=="zd")
        {
            double T;
            ss>>T;
            const int v(SRCDSpecies::index("v"));
            const double pv(SRCDCaptureEfficiencies::anisotropy(p.migrationSplit(v),T));
            const double z0v(p.input("z0_v")), z0i(p.input("z0_i")), chi(p.input("chi"));
            return join(SRCDCaptureEfficiencies::captureEfficiency(SRCDFamilyGeometry::sfp,v,z0v,z0i,pv,chi),
                        SRCDCaptureEfficiencies::captureEfficiency(SRCDFamilyGeometry::sfbp,v,z0v,z0i,pv,chi),
                        SRCDTransport::meanDiffusivity(p.d0,p.migrationEnergy(v),T));
        }
        if(op=="split")
        {
            double eps,zeta;
            ss>>eps>>zeta;
            const std::array<double,2> r(BE::nucleationSplit(eps,zeta));
            return join(r[0],r[1]);
        }
        if(op=="omegac")
        {
            double R;
            ss>>R;
            return join(BE::adjacentPlaneFraction(x.basal.latticeC,R),BE::perfectLoopFraction(x.basal.latticeC,R));
        }
        if(op=="coal")
        {
            double n,c,q,rate,om;
            ss>>n>>c>>q>>rate>>om;
            const std::array<double,6> r(BE::coalescenceRates(n,c,q,rate,om));
            return join(r[0],r[1],r[2],r[3],r[4],r[5]);
        }
        if(op=="crossing")
        {
            std::string name;
            double gammaS,lo,hi,kappa;
            ss>>name>>gammaS>>lo>>hi>>kappa;
            const BE::State s(BE::stateOf(name));
            const SRCDBasalInputs in(x.withKappa(kappa));
            const double av(BE::cavityEnergyPrefactorEV(omega,gammaS));
            const auto f=[&](const double& m){return BE::formationEnergyEV(s,m,in)-av*std::pow(m,2.0/3.0);};
            const double flo(f(lo));
            for(int i=0;i<200;++i)
            {
                const double mid(0.5*(lo+hi));
                if(mid<=lo || mid>=hi) break;
                if((f(mid)<0.0)==(flo<0.0)) lo=mid; else hi=mid;
            }
            return number(0.5*(lo+hi));
        }
        if(op=="kappaflip")
        {
            std::string name;
            double lo,hi;
            ss>>name>>lo>>hi;
            const BE::Transition t(BE::transitionOf(name));
            const bool atLo(BE::collapseGate(t,x.withKappa(lo),BE::defaultGateTop,x.floor).atFloor);
            for(int i=0;i<200;++i)
            {
                const double mid(0.5*(lo+hi));
                if(mid<=lo || mid>=hi) break;
                if(BE::collapseGate(t,x.withKappa(mid),BE::defaultGateTop,x.floor).atFloor==atLo) lo=mid; else hi=mid;
            }
            return number(0.5*(lo+hi));
        }
        if(op=="nugate")
        {
            double T,twoHk;
            ss>>T>>twoHk;
            SRCDBasalInputs in(x.basal);
            in.kinkPairEnergy=twoHk;
            return number(BE::collapseRateAtGate(T,in));
        }
        if(op=="emitk")
        {
            std::string name;
            double m,T,z,D,kappa;
            ss>>name>>m>>T>>z>>D>>kappa;
            const BE::State s(BE::stateOf(name));
            return number(GH::singleClusterEmissionRate(s,m,x.capacitance(s),omega,z,D,efv,SRCDConstants::kB_eV*T,x.withKappa(kappa)));
        }
        if(op=="critical")
        {
            std::string kind;
            double cv,T,kappa,gammaS;
            ss>>kind>>cv>>T>>kappa>>gammaS;
            const SRCDBasalInputs in(x.withKappa(kappa));
            const double target(-SRCDConstants::kB_eV*T*std::log(cv));
            const double av(BE::cavityEnergyPrefactorEV(omega,gammaS));
            const auto f=[&](const double& m)
            {
                const double eb(kind=="cav"? BE::cavityBindingEnergyEV(m,efv,av) : BE::bindingEnergyEV(BE::stateOf(kind),m,efv,in));
                return eb-target;
            };
            double lo(1.5), hi(1e6);
            const double flo(f(lo));
            if((flo<0.0)==(f(hi)<0.0)) return number(-1.0);
            for(int i=0;i<200;++i)
            {
                const double mid(0.5*(lo+hi));
                if(mid<=lo || mid>=hi) break;
                if((f(mid)<0.0)==(flo<0.0)) lo=mid; else hi=mid;
            }
            return number(0.5*(lo+hi));
        }
        throw std::invalid_argument("unknown request "+op);
    }
}

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDBasalKernels PARAMETER_FILE REQUEST_FILE OUTPUT_FILE"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> parameters(argv[1]);
        const Context context(parameters);
        std::ifstream in(argv[2]);
        std::ofstream out(argv[3]);
        std::string line;
        std::size_t count(0);
        while(std::getline(in,line))
        {
            ++count;
            if(line.empty()) continue;
            try
            {
                out<<answer(context,line)<<"\n";
            }
            catch(const std::exception& e)
            {
                std::cerr<<"request "<<count<<" ("<<line<<"): "<<e.what()<<std::endl;
                return 1;
            }
        }
        return out.good()?0:1;
    }
    catch(const std::exception& e)
    {
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
