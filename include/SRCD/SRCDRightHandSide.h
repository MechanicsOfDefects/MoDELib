/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDRightHandSide_H_
#define model_SRCDRightHandSide_H_

#include <array>
#include <cmath>

#include <Numerics/ForwardDual.h>
#include <SRCDKinetics.h>
#include <SRCDReactionGraph.h>
#include <SRCDState.h>

namespace model
{
    /*! The right-hand side of the SRCD at one material point (manuscript sec:reduced-network, tab:reduced-walk,
     *  tab:rag-processes, eq:walker-space):
     *
     *      dc/dt = sum_e J_e(c) nu_e(c),   nu_e = sum_d coefficient_d amount_d(c) unit(entry_d),
     *
     *  every edge of SRCDReactionGraph with its firing rate from the rate kernels (SRCDRateKernels) and its deposits.
     *  The same function serves the mean field (the mobile species integrated) and the slow step of the march (sec:slow:
     *  the mobile derivatives reported as zero, everything else, the ledgers included, computed at the frozen values).
     *
     *  The Jacobian of sec:slow is that of the dual numbers (model::ad::ForwardDual<35>) seeded on the 35 unknowns of
     *  eq:Neq: exact to round-off, never a difference quotient.
     */
    struct SRCDRightHandSide
    {
        typedef SRCDReactionGraph R;
        typedef SRCDFamilyGeometry G;
        typedef SRCDRateKernels K;
        static constexpr int N=SRCDState::size;
        static constexpr int U=SRCDState::unknowns;
        static constexpr int P=R::processCount;
        typedef ad::ForwardDual<U> Dual;

        template <class T>
        static T firingRate(const R::Edge& e,const K::Context<T>& X,const SRCDKineticInputs& in,
                            const SRCDKineticConditions& cond,const SRCDKineticOptions& opt)
        {
            const K::Mobile<T>& M(X.mobile);
            const int v(SRCDCaptureEfficiencies::v), i(SRCDCaptureEfficiencies::i);
            const int i2(SRCDCaptureEfficiencies::i2), i3(SRCDCaptureEfficiencies::i3);
            switch(e.rate)
            {
                case R::annihilation:   // eq:rates: v + i -> 0, v + 2i -> i, v + 3i -> 2i
                {
                    const double beta(e.species==i? M.beta_v_i : (e.species==i2? M.beta_v_2i : M.beta_v_3i));
                    return beta*M.c[v]*M.c[e.species];
                }
                case R::clustering:   // i + i at 1/2 beta (c^i)^2; i + 2i at beta c^i c^2i
                    if(e.species==e.species2) return 0.5*M.beta_i_i*M.c[i]*M.c[i];
                    return M.beta_i_2i*M.c[i]*M.c[i2];
                case R::dissociation:   // eq:dissoc
                    return (e.species==i2? M.alpha2 : M.alpha3)*M.c[e.species];
                case R::production:   // G epsilon f_m
                    return T(cond.displacementRate*in.epsilon*in.cascadeShare[e.species]);
                case R::nucleation:   // eq:nuc with eq:eps-T (eq:cascade-fraction-specimen, eq:nucleus-size-material)
                {
                    const double mNuc(X.nucleationSize[e.family]);
                    if(!(mNuc>0.0)) return T(0.0);
                    return T(cond.displacementRate*X.cascadePartition[e.family]/mNuc);
                }
                case R::homogeneousNucleation:   // eq:Rnuc with the share w_k of eq:homnuc
                {
                    T event(0.0);
                    if(e.species==i && e.species2==i3) event=M.beta_i_3i*M.c[i]*M.c[i3];
                    else if(e.species==i2 && e.species2==i2) event=0.5*M.beta_2i_2i*M.c[i2]*M.c[i2];
                    else event=M.beta_2i_3i*M.c[i2]*M.c[i3];
                    return in.homogeneousShare[e.family]*event;
                }
                case R::capture:   // eq:growth
                {
                    const K::Family<T>& F(X.family[e.family]);
                    if(F.empty) return T(0.0);
                    return F.sinkDensity*F.captureEfficiency[e.species]*M.diffusivity[e.species]*M.c[e.species];
                }
                case R::emission:   // eq:ceq, eq:SvL; eq:S-em-moments for the pyramid and the bipyramid
                    return X.family[e.family].empty? T(0.0) : X.family[e.family].emissionRate;
                case R::loopCoalescence:   // eq:avrami; the faulted loops keep 1 - omega_c (eq:omega-c)
                {
                    const K::Family<T>& F(X.family[e.family]);
                    if(F.empty) return T(0.0);
                    const T rate(F.nuLL*F.phiLL*F.n);
                    return e.family==G::cf? T((1.0-X.omegaC)*rate) : rate;
                }
                case R::networkAbsorption:   // eq:avrami, eq:coal
                {
                    const K::Family<T>& F(X.family[e.family]);
                    return F.empty? T(0.0) : T(F.nuLN*F.phiLN*F.n);
                }
                case R::networkRecovery:   // eq:rhoN: the amount carries the excess
                    return T(in.kRecRhoN);
                case R::networkRadiationRecovery:   // eq:vexN, eq:rhoN-rad: the amount carries rho_N^2
                    if(in.yRhoN<=0.0 || X.networkDensity<=0.0) return T(0.0);
                    return in.yRhoN*K::networkExchangeSpeed(M,in);
                case R::networkSink:   // eq:KL
                    if(X.networkDensity<=0.0) return T(0.0);
                    return M.networkFactor[e.species]*X.networkDensity*M.diffusivity[e.species]*M.c[e.species];
                case R::networkEmission:   // eq:SvL at the network
                    if(X.networkDensity<=0.0 || !opt.thermalEmission) return T(0.0);
                    return M.networkFactor[v]*X.networkDensity*M.diffusivity[v]*M.thermalVacancy;
                case R::collapse:   // eq:basal-chain with eq:nu-col at the gate
                    if(!opt.basalChain || X.family[e.family].empty) return T(0.0);
                    return T(X.collapseRate);
                case R::basalCoalescence:   // eq:coal-cp: omega_c nu_LL phi_LL n_cf
                {
                    const K::Family<T>& F(X.family[G::cf]);
                    if(!opt.basalChain || F.empty) return T(0.0);
                    return X.omegaC*F.nuLL*F.phiLL*F.n;
                }
                case R::boundarySink:   // sec:surrogate: Dbar^m k^2_gb c^m
                    if(!opt.grainBoundarySink) return T(0.0);
                    return M.diffusivity[e.species]*cond.grainBoundarySinkStrength*M.c[e.species];
                case R::boundaryEmission:   // eq:bc: the faces hold the vacancy at c^v_th
                    if(!opt.grainBoundarySink || !opt.thermalEmission) return T(0.0);
                    return T(M.diffusivity[v]*cond.grainBoundarySinkStrength*M.thermalVacancy);
                case R::boundaryLoss:   // eq:gate-removal with eq:boundary-traffic
                {
                    const K::Family<T>& F(X.family[e.family]);
                    if(!opt.boundaryLoopRemoval || F.empty) return T(0.0);
                    return F.climbSpeedBoundary/F.radius;
                }
                case R::dissolution:   // eq:gate-removal (nu_van, loops), eq:gate-dissolution-basal (nu_dis,k)
                {
                    const K::Family<T>& F(X.family[e.family]);
                    if(F.empty) return T(0.0);
                    return G::isLoop(e.family)? T(in.nuVan) : F.dissolutionRate;
                }
                case R::removal:   // eq:gate-removal-vacancy-loops
                    return X.family[e.family].empty? T(0.0) : X.family[e.family].removalRate;
                case R::lowerBoundFlux:   // eq:S-Jmin
                    return X.family[e.family].empty? T(0.0) : X.family[e.family].lowerBoundFlux;
            }
            return T(0.0);
        }

        template <class T>
        static T moment(const K::Family<T>& F,const int& j) { return j==0? F.n : (j==1? F.c : F.q); }

        template <class T>
        static T gated(const K::Family<T>& F,const R::Gate& gate,const int& j)
        {
            if(F.empty) return T(0.0);
            switch(gate)
            {
                case R::gateCollapse: return F.gateCollapse[j]*moment(F,j);
                case R::gateBoundary: return F.gateBoundary[j]*moment(F,j);
                case R::gateDissolution: return F.gateDissolution[j]*moment(F,j);
                case R::gateRemoval: return F.gateRemoval[j]*moment(F,j);
                default: return moment(F,j);
            }
        }

        template <class T>
        static T amount(const R::Amount& a,const K::Context<T>& X,const SRCDKineticInputs& in)
        {
            switch(a.kind)
            {
                case R::one: return T(1.0);
                case R::nucleationSize:   // m^nuc_a (every prismatic family shares it) or m^nuc_c
                    return T(a.habit=='a'? X.nucleationSize[G::a1] : X.nucleationSize[G::sfp]);
                case R::nucleationSizeSquared:
                {
                    const double m(a.habit=='a'? X.nucleationSize[G::a1] : X.nucleationSize[G::sfp]);
                    return T(m*m);
                }
                case R::captureSecondMoment:   // eq:q-FP: 2 varsigma |m| m_bar Delta^{1/2} + |m|^2
                {
                    const K::Family<T>& F(X.family[a.family]);
                    const double size(K::contentMagnitude(a.species));
                    if(F.empty) return T(size*size);
                    return 2.0*SRCDCaptureEfficiencies::characterSign(a.family,a.species)*size*F.driftSize+size*size;
                }
                case R::emissionSecondMoment:   // 2 chi_k m_em + 1
                {
                    const K::Family<T>& F(X.family[a.family]);
                    if(F.empty) return T(1.0);
                    return 2.0*G::polarityOf(a.family)*F.emissionSize+1.0;
                }
                case R::secondMomentPerCluster:   // Delta m_bar^2 = q / n
                {
                    const K::Family<T>& F(X.family[a.family]);
                    if(F.empty) return T(0.0);
                    return F.p.width*F.p.meanSize*F.p.meanSize;
                }
                case R::networkContent:   // m_bar Delta^{p_LN}
                {
                    const K::Family<T>& F(X.family[a.family]);
                    return F.empty? T(0.0) : T(F.p.meanSize*F.widthP);
                }
                case R::networkSecondMoment:   // Delta m_bar^2 Delta^{2 p_LN}
                {
                    const K::Family<T>& F(X.family[a.family]);
                    return F.empty? T(0.0) : T(F.p.width*F.p.meanSize*F.p.meanSize*F.width2P);
                }
                case R::networkPerimeter:   // c_rho_N 2 pi R_k Delta^{p_LN/2 - 1/8} / Omega
                {
                    const K::Family<T>& F(X.family[a.family]);
                    return F.empty? T(0.0) : T(in.cRhoN*2.0*K::pi*F.radius*F.perimeterWeight/in.omega);
                }
                case R::networkExcess: return X.networkDensity-X.grownInDensity;
                case R::networkDensitySquared: return X.networkDensity*X.networkDensity;
                case R::gatedNumber: return gated(X.family[a.family],a.gate,0);
                case R::gatedContent: return gated(X.family[a.family],a.gate,1);
                case R::gatedSecondMoment: return gated(X.family[a.family],a.gate,2);
                case R::meanSize: return X.family[a.family].empty? T(0.0) : X.family[a.family].p.meanSize;
                case R::meanSizeSquared:
                {
                    const K::Family<T>& F(X.family[a.family]);
                    return F.empty? T(0.0) : T(F.p.meanSize*F.p.meanSize);
                }
                case R::lowerBound: return T(in.mMin[a.family]);
                case R::lowerBoundSquared: return T(in.mMin[a.family]*in.mMin[a.family]);
            }
            return T(0.0);
        }

        /*! What one evaluation reports besides the derivative: every edge's firing rate, every process's contribution
         *  to every entry, and the inventory and ledger sums of the conservation checks (B03 at run time, B04). */
        template <class T>
        struct Record
        {
            std::array<T,R::edgeCount> edgeRate{};
            std::array<std::array<T,N>,P> processContribution{};
            T hostInventoryRate{};          // u^T dc/dt (u = SRCDState::hostWeights), every edge
            T sourceSinkInventoryRate{};    // the same over the source and sink edges alone
            T hostInventoryScale{};         // sum of |terms|
            std::array<T,2> ledgerRate{};   // w_s^T dc/dt, s = vacancy, interstitial (eq:inventories)
            std::array<T,2> ledgerScale{};
        };

        template <class T>
        static void evaluate(const T* state,T* derivative,const SRCDKineticInputs& in,const SRCDKineticConditions& cond,
                             const SRCDKineticOptions& opt,Record<T>* record=nullptr)
        {
            using std::abs;
            const K::Context<T> X(K::evaluate(state,in,cond,opt));
            for(int k=0;k<N;++k) derivative[k]=T(0.0);
            T inventory(0.0), inventoryOpen(0.0), inventoryScale(0.0);
            for(int e=0;e<R::edgeCount;++e)
            {
                const R::Edge& edge(R::edges[e]);
                const T rate(firingRate(edge,X,in,cond,opt));
                if(record) record->edgeRate[e]=rate;
                if(K::valueOf(rate)==0.0) continue;
                const bool open(edge.role==R::source || edge.role==R::sink);
                for(int d=edge.depositBegin;d<edge.depositBegin+edge.depositCount;++d)
                {
                    const R::Deposit& deposit(R::deposits[d]);
                    const T change(rate*(deposit.coefficient*amount(R::amounts[deposit.amount],X,in)));
                    derivative[deposit.entry]=derivative[deposit.entry]+change;
                    if(record)
                    {
                        record->processContribution[edge.process][deposit.entry]
                            =record->processContribution[edge.process][deposit.entry]+change;
                        const int u(SRCDState::hostWeights[deposit.entry]);
                        if(u!=0)
                        {
                            inventory=inventory+u*change;
                            inventoryScale=inventoryScale+abs(u*change);
                            if(open) inventoryOpen=inventoryOpen+u*change;
                        }
                    }
                }
            }
            if(record)
            {
                record->hostInventoryRate=inventory;
                record->sourceSinkInventoryRate=inventoryOpen;
                record->hostInventoryScale=inventoryScale;
                const std::array<int,N>* weights[2]={&SRCDState::vacancyLedger,&SRCDState::interstitialLedger};
                for(int s=0;s<2;++s)
                {
                    T sum(0.0), scale(0.0);
                    for(int k=0;k<N;++k)
                    {
                        const int w((*weights[s])[k]);
                        if(w==0) continue;
                        sum=sum+w*derivative[k];
                        scale=scale+abs(w*derivative[k]);
                    }
                    record->ledgerRate[s]=sum;
                    record->ledgerScale[s]=scale;
                }
            }
            if(opt.mobileBlockFrozen)
            {
                for(int m=0;m<SRCDSpecies::size;++m) derivative[SRCDState::blocks[SRCDState::mobileSpecies].first+m]=T(0.0);
            }
        }

        /*! The Jacobian d f_i / d c_j, i over the 43 entries and j over the 35 unknowns (sec:slow), row-major. */
        static std::array<double,N*U> jacobian(const double* state,const SRCDKineticInputs& in,
                                               const SRCDKineticConditions& cond,const SRCDKineticOptions& opt,
                                               std::array<double,N>* value=nullptr)
        {
            std::array<Dual,N> x;
            for(int k=0;k<N;++k) x[k]=k<U? Dual::variable(state[k],k) : Dual(state[k]);
            std::array<Dual,N> f;
            evaluate<Dual>(x.data(),f.data(),in,cond,opt);
            std::array<double,N*U> J;
            for(int r=0;r<N;++r)
            {
                for(int c=0;c<U;++c) J[r*U+c]=f[r].derivative(c);
                if(value) (*value)[r]=f[r].value();
            }
            return J;
        }
    };
}
#endif
