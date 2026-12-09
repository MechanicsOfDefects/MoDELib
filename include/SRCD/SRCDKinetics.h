/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDKinetics_H_
#define model_SRCDKinetics_H_

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

#include <Numerics/ForwardDual.h>
#include <SRCDBasalEnergies.h>
#include <SRCDCaptureEfficiencies.h>
#include <SRCDFamilyGeometry.h>
#include <SRCDGaussHermiteEmission.h>
#include <SRCDLogNormalClosure.h>
#include <SRCDParameters.h>
#include <SRCDState.h>
#include <SRCDTransport.h>

namespace model
{
    /*! The inputs of the kinetics of one material (manuscript sec:kernels, app:kernels, tab:S-mobile, tab:basal-atomistic),
     *  in SI with energies in eV, read by name from the parameter file's kernel inputs, and what follows from them
     *  alone: the basal chain's inputs, the gates of eq:mstar, the lower bounds of eq:bin-def and m_dis of eq:mdis.
     *
     *  Every term the manuscript does not state is refused when the file switches it on (k_shadow, k_dis, f_renuc,
     *  f_keep, a trap-site density: AIMMS's options beyond v7, sec:mig-scope of the migration plan).
     */
    struct SRCDKineticInputs
    {
        static constexpr int F=SRCDFamilies::size;
        static constexpr int S=SRCDSpecies::size;
        typedef std::array<double,F> FamilyArray;
        typedef std::array<double,S> SpeciesArray;

        double omega=0.0, latticeA=0.0, latticeC=0.0, cSfp=0.0, cSfbp=0.0;
        FamilyArray lambda{}, edgeComponent{}, burgers{}, faultEnergy{};
        double lineEnergyPrefactor=0.0, d0=0.0;
        SpeciesArray migrationEnergy{}, migrationSplit{};
        double formationEnergyVacancy=0.0;
        double a_v_i=0.0, a_v_2i=0.0, a_v_3i=0.0, a_i_i=0.0, a_i_2i=0.0, a_i_3i=0.0, a_2i_2i=0.0, a_2i_3i=0.0;
        double bindingEnergy2i=0.0, bindingEnergy3i=0.0;
        double epsilon=0.0;
        SpeciesArray cascadeShare{};
        FamilyArray cascadePartition{};
        double referenceTemperature=0.0;
        double partitionReferenceA=0.0, partitionReferenceC=0.0, partitionMaximumA=0.0, partitionMaximumC=0.0;
        double activationEnergyA=0.0, activationEnergyC=0.0;
        double nucleationSizeA=0.0, nucleationSizeC=0.0;
        FamilyArray homogeneousShare{};
        double z0v=0.0, z0i=0.0, zN=0.0, chi=0.0;
        double kappaLL=0.0, kappaLN=0.0;
        FamilyArray cLL{}, cLN{};
        double cRhoN=0.0, kRecRhoN=0.0, rhoN0=0.0, activationEnergyRhoN=0.0, yRhoN=0.0;
        double mVan=0.0, nuVan=0.0;
        double mMinInterstitial=0.0, mMinVacancy=0.0;
        double natureAsymmetry=1.0;

        // derived by finalize()
        SRCDBasalInputs basal;
        SRCDBasalEnergies::CollapseGates gates;
        FamilyArray mMin{};     // eq:bin-def
        FamilyArray mDis{};     // eq:mdis: the pyramid and the bipyramid; 0 for the loops

        static constexpr double minimumLoopSize=2.0;   // m_rem of eq:gate-removal-vacancy-loops

        template<int dim>
        static SRCDKineticInputs fromParameters(const SRCDParameters<dim>& p)
        {
            SRCDKineticInputs in;
            const auto family=[&](const std::string& name,FamilyArray& a)
            {
                for(int k=0;k<F;++k) a[k]=p.input(name+"_"+SRCDFamilies::names[k]);
            };
            const auto species=[&](const std::string& name,SpeciesArray& a)
            {
                for(int m=0;m<S;++m) a[m]=p.input(name+"_"+SRCDSpecies::names[m]);
            };
            in.omega=p.input("omega"); in.latticeA=p.input("lattice_a"); in.latticeC=p.input("lattice_c");
            in.cSfp=p.input("c_sfp"); in.cSfbp=p.input("c_sfbp");
            family("lambda",in.lambda); family("edge_component",in.edgeComponent); family("burgers",in.burgers);
            family("fault_energy",in.faultEnergy);
            in.lineEnergyPrefactor=p.input("line_energy_prefactor"); in.d0=p.input("d0");
            species("migration_energy",in.migrationEnergy); species("migration_split",in.migrationSplit);
            in.formationEnergyVacancy=p.input("e_f_v");
            in.a_v_i=p.input("a_v_i"); in.a_v_2i=p.input("a_v_2i"); in.a_v_3i=p.input("a_v_3i");
            in.a_i_i=p.input("a_i_i"); in.a_i_2i=p.input("a_i_2i"); in.a_i_3i=p.input("a_i_3i");
            in.a_2i_2i=p.input("a_2i_2i"); in.a_2i_3i=p.input("a_2i_3i");
            in.bindingEnergy2i=p.input("e_b_2i"); in.bindingEnergy3i=p.input("e_b_3i");
            in.epsilon=p.input("epsilon");
            species("cascade_share",in.cascadeShare);
            family("cascade_partition",in.cascadePartition);
            in.referenceTemperature=p.input("reference_temperature");
            in.partitionReferenceA=p.input("partition_reference_a"); in.partitionReferenceC=p.input("partition_reference_c");
            in.partitionMaximumA=p.input("partition_maximum_a"); in.partitionMaximumC=p.input("partition_maximum_c");
            in.activationEnergyA=p.input("activation_energy_a"); in.activationEnergyC=p.input("activation_energy_c");
            in.nucleationSizeA=p.input("m_nuc_a"); in.nucleationSizeC=p.input("m_nuc_c");
            family("homogeneous_share",in.homogeneousShare);
            in.z0v=p.input("z0_v"); in.z0i=p.input("z0_i"); in.zN=p.input("z_n"); in.chi=p.input("chi");
            in.kappaLL=p.input("kappa_ll"); in.kappaLN=p.input("kappa_ln");
            family("c_ll",in.cLL); family("c_ln",in.cLN);
            in.cRhoN=p.input("c_rho_n"); in.kRecRhoN=p.input("k_rec_rho_n"); in.rhoN0=p.input("rho_n_0");
            in.activationEnergyRhoN=p.input("activation_energy_rho_n"); in.yRhoN=p.input("y_rho_n");
            in.mVan=p.input("m_van"); in.nuVan=p.input("nu_van");
            in.mMinInterstitial=p.input("m_min_interstitial"); in.mMinVacancy=p.input("m_min_vacancy");
            in.natureAsymmetry=p.input("nature_asymmetry");
            in.basal=SRCDBasalInputs::fromParameters(p);
            // Terms AIMMS carries beyond the manuscript: refused unless off.
            const auto refuse=[&](const std::string& name,const double& off)
            {
                if(p.input(name)!=off)
                {
                    throw std::invalid_argument("SRCDKineticInputs: "+name+" is not a term of the manuscript (Zr_SRCD_v7); "
                                                "the file must hold it at "+std::to_string(off));
                }
            };
            refuse("k_shadow",0.0); refuse("activation_energy_k_dis",0.0); refuse("renucleated_fraction",0.0);
            refuse("retained_content_fraction",1.0);
            for(int k=0;k<F;++k) refuse("k_dis_"+SRCDFamilies::names[k],0.0);
            refuse("trap_site_density_m3",0.0);
            in.finalize();
            return in;
        }

        //! The gates of eq:mstar on the vacancy ladder, the lower bounds of eq:bin-def, m_dis of eq:mdis.
        void finalize()
        {
            typedef SRCDFamilyGeometry G;
            gates=SRCDBasalEnergies::collapseGates(basal,SRCDBasalEnergies::defaultGateTop,mMinVacancy);
            if(!gates.col.converged || !gates.bcol.converged || !gates.coal.converged)
            {
                throw std::runtime_error("SRCDKineticInputs: a collapse gate (eq:mstar) did not converge");
            }
            if(!(referenceTemperature>0.0)) throw std::invalid_argument("eq:eps-T: T_ref must be positive");
            if(!(activationEnergyA>=0.0) || !(activationEnergyC>=0.0) || !(activationEnergyRhoN>=0.0))
            {
                throw std::invalid_argument("eq:eps-T, eq:rhoN0-T: the activation energies are nonnegative");
            }
            if(!(partitionReferenceA<=partitionMaximumA) || !(partitionReferenceC<=partitionMaximumC))
            {
                throw std::invalid_argument("eq:eps-T: a partition at T_ref exceeds its upper bound");
            }
            if(!(natureAsymmetry>0.0) || !std::isfinite(natureAsymmetry))
            {
                throw std::invalid_argument("eq:nature-bias: beta_IV is a positive number");
            }
            for(int k=0;k<F;++k)
            {
                if(k==G::cf) mMin[k]=SRCDBasalEnergies::faultedLoopLowerBound(gates);
                else if(k==G::cp) mMin[k]=SRCDBasalEnergies::perfectLoopLowerBound(gates);
                else mMin[k]=G::polarityOf(k)>0? mMinInterstitial : mMinVacancy;
                if(k==G::sfp) mDis[k]=SRCDBasalEnergies::minimumStableSize(SRCDBasalEnergies::pyramid,basal);
                else if(k==G::sfbp) mDis[k]=SRCDBasalEnergies::minimumStableSize(SRCDBasalEnergies::bipyramid,basal);
                else mDis[k]=0.0;
            }
        }

        static bool hasCascadePartition(const int& k)
        {
            return k!=SRCDFamilyGeometry::cf && k!=SRCDFamilyGeometry::cp;
        }

        //! exp[(Q/k_B)(1/T - 1/T_ref)] of eq:eps-T and eq:rhoN0-T, exactly 1 at Q = 0.
        double arrhenius(const double& q,const double& T) const
        {
            return std::exp(q/SRCDConstants::kB_eV*(1.0/T-1.0/referenceTemperature));
        }

        //! eq:eps-T: epsilon_k(T), the family's share of min{epsilon_h(T_ref) exp(...), epsilon^max_h}.
        double cascadePartitionAt(const int& k,const double& T) const
        {
            if(!hasCascadePartition(k)) return 0.0;
            const bool prismatic(SRCDFamilyGeometry::habitOf(k)==SRCDFamilyGeometry::prismatic);
            const double reference(prismatic? partitionReferenceA : partitionReferenceC);
            if(!(reference>0.0)) return cascadePartition[k];
            const double maximum(prismatic? partitionMaximumA : partitionMaximumC);
            const double q(prismatic? activationEnergyA : activationEnergyC);
            const double atT(std::min(reference*arrhenius(q,T),maximum));
            return cascadePartition[k]*(atT/reference);
        }

        //! eq:rhoN0-T
        double grownInDensityAt(const double& T) const { return rhoN0*arrhenius(activationEnergyRhoN,T); }

        //! m^nuc_k of eq:nuc: m^nuc_a for the six prismatic families, m^nuc_c for the pyramid and bipyramid, none else.
        double nucleationSize(const int& k) const
        {
            if(!hasCascadePartition(k)) return 0.0;
            return SRCDFamilyGeometry::habitOf(k)==SRCDFamilyGeometry::prismatic? nucleationSizeA : nucleationSizeC;
        }
    };

    /*! The conditions of a material point. */
    struct SRCDKineticConditions
    {
        double temperature=573.0;              // T [K]
        double displacementRate=0.0;           // G [dpa/s]
        double boundaryDistance=0.0;           // d(x) [m]: the gate m_gb of P14 and eq:boundary-traffic
        double grainBoundarySinkStrength=0.0;  // k^2_gb [1/m^2] of the mean field's P13 (sec:surrogate)
        double networkDensityMultiplier=1.0;   // s of eq:rhoN0-group
        std::array<double,SRCDSpecies::size> boundaryGradient{};   // |grad c^m| at the node (eq:boundary-traffic)
        bool hasBoundaryGradient=false;
        // the material's prismatic cascade route (eq:cascade-fraction-specimen, eq:nucleus-size-material), where given
        bool hasPrismaticCascadePartition=false;
        double prismaticCascadePartition=0.0;
        bool hasPrismaticCascadeActivationEnergy=false;
        double prismaticCascadeActivationEnergy=0.0;
        bool hasPrismaticNucleusSize=false;
        double prismaticNucleusSize=0.0;

        //! eq:cascade-fraction-specimen: the cascade partition of family k for the material the conditions name.
        double cascadePartition(const SRCDKineticInputs& in,const int& k) const
        {
            const bool prismatic(SRCDFamilyGeometry::habitOf(k)==SRCDFamilyGeometry::prismatic);
            if(!prismatic || !(hasPrismaticCascadePartition || hasPrismaticCascadeActivationEnergy))
            {
                return in.cascadePartitionAt(k,temperature);
            }
            if(!SRCDKineticInputs::hasCascadePartition(k)) return 0.0;
            const double reference(in.partitionReferenceA);
            if(!(reference>0.0)) return in.cascadePartition[k];
            const double partition(hasPrismaticCascadePartition? prismaticCascadePartition : reference);
            const double q(hasPrismaticCascadeActivationEnergy? prismaticCascadeActivationEnergy : in.activationEnergyA);
            const double atT(std::min(partition*in.arrhenius(q,temperature),in.partitionMaximumA));
            return in.cascadePartition[k]*(atT/reference);
        }

        //! eq:nucleus-size-material
        double nucleationSize(const SRCDKineticInputs& in,const int& k) const
        {
            if(hasPrismaticNucleusSize && SRCDKineticInputs::hasCascadePartition(k)
               && SRCDFamilyGeometry::habitOf(k)==SRCDFamilyGeometry::prismatic)
            {
                return prismaticNucleusSize;
            }
            return in.nucleationSize(k);
        }

        void check(const SRCDKineticInputs& in) const
        {
            if(!(temperature>0.0)) throw std::invalid_argument("SRCDKineticConditions: the temperature must be positive");
            if(!(networkDensityMultiplier>0.0)) throw std::invalid_argument("eq:rhoN0-group: s must be positive");
            if((hasPrismaticCascadePartition || hasPrismaticCascadeActivationEnergy) && !(in.partitionReferenceA>0.0))
            {
                throw std::invalid_argument("eq:cascade-fraction-specimen: no prismatic share to scale");
            }
            if(hasPrismaticCascadePartition && prismaticCascadePartition>in.partitionMaximumA)
            {
                throw std::invalid_argument("eq:cascade-fraction-specimen: a partition above epsilon^max_a");
            }
        }
    };

    /*! The model controls (the switches of tab:rag-processes' process classes and the closure of eq:smooth-width). */
    struct SRCDKineticOptions
    {
        bool mobileBlockFrozen=false;       // the slow step (sec:slow): the mobile derivatives reported as zero
        bool grainBoundarySink=false;       // P13, the mean field's grain-boundary sink (sec:surrogate)
        bool boundaryLoopRemoval=false;     // P14 (eq:gate-removal)
        bool thermalEmission=true;          // P8 and the thermal vacancy of P11, P13 (eq:ceq, eq:SvL, eq:bc)
        bool basalChain=true;               // P12 (eq:basal-chain, eq:coal-cp)
        bool smoothClosure=false;           // eq:smooth-width and eq:smooth-activation (else the clamped closure)
        double closureWidthFloor=0.0;       // epsilon of eq:smooth-width
        double closureActivationNumber=1e-18;   // n_on of eq:smooth-activation
        double closureActivationWidth=0.1;      // delta of eq:smooth-activation
        SRCDGaussHermiteRule rule=SRCDGaussHermiteRule::rule(SRCDGaussHermiteRule::defaultCount);   // eq:S-em-moments

        //! The slow step of the march (sec:slow) and the mean field (sec:surrogate), with the file's closure.
        template<int dim>
        static SRCDKineticOptions slowStep(const SRCDParameters<dim>& p)
        {
            SRCDKineticOptions o(closureOf(p));
            o.mobileBlockFrozen=true; o.grainBoundarySink=false; o.boundaryLoopRemoval=true;
            return o;
        }
        template<int dim>
        static SRCDKineticOptions meanField(const SRCDParameters<dim>& p)
        {
            SRCDKineticOptions o(closureOf(p));
            o.mobileBlockFrozen=false; o.grainBoundarySink=true; o.boundaryLoopRemoval=false;
            return o;
        }
        template<int dim>
        static SRCDKineticOptions closureOf(const SRCDParameters<dim>& p)
        {
            SRCDKineticOptions o;
            o.smoothClosure=p.closure=="smooth";
            o.closureWidthFloor=p.closureWidthFloor;
            o.closureActivationNumber=p.closureActivationNumber;
            o.closureActivationWidth=p.closureActivationWidth;
            return o;
        }
    };

    /*! The rate kernels (manuscript sec:kernels, app:kernels): what the firing rates and amounts of the reaction graph
     *  read, evaluated once per right-hand side. Templated on the scalar T (double or model::ad::ForwardDual).
     */
    struct SRCDRateKernels
    {
        typedef SRCDFamilyGeometry G;
        typedef SRCDCaptureEfficiencies C;
        typedef SRCDLogNormalClosure L;
        static constexpr int F=SRCDFamilies::size;
        static constexpr int S=SRCDSpecies::size;
        static constexpr double pi=G::pi;
        static constexpr double eSquared=7.38905609893065022723;   // e^2 of eq:eps-loop

        static double valueOf(const double& x) { return x; }
        template<int N> static double valueOf(const ad::ForwardDual<N>& x) { return x.value(); }

        static int contentMagnitude(const int& m) { const int s(C::signedContentOf(m)); return s<0? -s : s; }

        template <class T>
        struct Mobile
        {
            std::array<T,S> c{};                  // the mobile concentrations
            std::array<double,S> gradient{};      // |grad c^m| (eq:boundary-traffic)
            bool layered=false;
            std::array<double,S> diffusivity{};   // Dbar^m (eq:Deff)
            std::array<double,S> anisotropy{};    // p^m (eq:pm)
            std::array<double,S> captureRadius{}; // r^m (eq:rates)
            std::array<double,S> networkFactor{}; // Z_{N,m} A_N(p^m) (eq:KL)
            double beta_v_i=0, beta_v_2i=0, beta_v_3i=0, beta_i_i=0, beta_i_2i=0, beta_i_3i=0, beta_2i_2i=0, beta_2i_3i=0;
            double alpha2=0, alpha3=0;            // eq:dissoc
            double thermalVacancy=0;              // c^v_th (eq:bc), 0 with the thermal emission off
            double kT=0;
        };

        //! eq:rates: beta^{m,m'} = 4 pi a_mm' / Omega (Dbar^m + Dbar^m') (r^m + r^m').
        static double encounter(const double& a,const double& omega,const double& d1,const double& d2,
                                const double& r1,const double& r2)
        {
            return 4.0*pi*a/omega*(d1+d2)*(r1+r2);
        }

        template <class T>
        static Mobile<T> mobile(const T* state,const SRCDKineticInputs& in,const SRCDKineticConditions& cond,
                                const SRCDKineticOptions& opt)
        {
            Mobile<T> M;
            M.kT=SRCDConstants::kB_eV*cond.temperature;
            M.layered=cond.hasBoundaryGradient;
            for(int m=0;m<S;++m)
            {
                M.c[m]=state[m];
                M.gradient[m]=cond.hasBoundaryGradient? cond.boundaryGradient[m] : 0.0;
                M.diffusivity[m]=SRCDTransport::meanDiffusivity(in.d0,in.migrationEnergy[m],cond.temperature);
                M.anisotropy[m]=SRCDTransport::anisotropy(in.migrationSplit[m],cond.temperature);
                const int size(contentMagnitude(m));
                M.captureRadius[m]=size==1? std::pow(3.0*in.omega/(4.0*pi),1.0/3.0)
                                          : std::sqrt(size*in.omega/(pi*in.latticeA));
                M.networkFactor[m]=C::networkBias(m,in.zN)*C::networkOrientationFactor(M.anisotropy[m]);
            }
            const double* D(M.diffusivity.data());
            const double* r(M.captureRadius.data());
            M.beta_v_i=encounter(in.a_v_i,in.omega,D[0],D[1],r[0],r[1]);
            M.beta_v_2i=encounter(in.a_v_2i,in.omega,D[0],D[2],r[0],r[2]);
            M.beta_v_3i=encounter(in.a_v_3i,in.omega,D[0],D[3],r[0],r[3]);
            M.beta_i_i=encounter(in.a_i_i,in.omega,D[1],D[1],r[1],r[1]);
            M.beta_i_2i=encounter(in.a_i_2i,in.omega,D[1],D[2],r[1],r[2]);
            M.beta_i_3i=encounter(in.a_i_3i,in.omega,D[1],D[3],r[1],r[3]);
            M.beta_2i_2i=encounter(in.a_2i_2i,in.omega,D[2],D[2],r[2],r[2]);
            M.beta_2i_3i=encounter(in.a_2i_3i,in.omega,D[2],D[3],r[2],r[3]);
            // eq:dissoc: alpha^+_j = 8 pi a_{1,j-1} / Omega r^+_1 Dbar^+_1 exp(-E^b_j / k_B T)
            const double monomer(8.0*pi/in.omega*r[1]*D[1]);
            M.alpha2=monomer*in.a_i_i*std::exp(-in.bindingEnergy2i/M.kT);
            M.alpha3=monomer*in.a_i_2i*std::exp(-in.bindingEnergy3i/M.kT);
            M.thermalVacancy=opt.thermalEmission? std::exp(-in.formationEnergyVacancy/M.kT) : 0.0;
            return M;
        }

        //! eq:vexN: v_ex,N = (1/a) sum_m |m^m| Z_{N,m} A_N(p^m) Dbar^m (c^m + delta_{m,v} c^v_th).
        template <class T>
        static T networkExchangeSpeed(const Mobile<T>& M,const SRCDKineticInputs& in)
        {
            T traffic(0.0);
            for(int m=0;m<S;++m)
            {
                const double size(contentMagnitude(m));
                const T emitted(m==C::v? T(M.thermalVacancy) : T(0.0));
                traffic=traffic+size*M.networkFactor[m]*M.diffusivity[m]*(M.c[m]+emitted);
            }
            return traffic/in.latticeA;
        }

        //! eq:eps-loop at the mean size, eV: gamma_k Omega/(b.n)_k + Kbar b_k^2 lambda_k^2/(4 R_k)(1 + ln(8 R_k/(e^2 b_k))).
        template <class T>
        static T loopSelfEnergySlopeEV(const int& k,const T& meanSize,const SRCDKineticInputs& in)
        {
            using std::log; using std::sqrt;
            const double lambda(in.lambda[k]), b(in.burgers[k]);
            const T radius(lambda*sqrt(meanSize));
            const double fault(in.faultEnergy[k]*in.omega/in.edgeComponent[k]);
            const T line(in.lineEnergyPrefactor*b*b*lambda*lambda/(4.0*radius)*(1.0+log(8.0*radius/(eSquared*b))));
            return (fault+line)/SRCDConstants::eV_J;
        }

        template <class T>
        struct Family
        {
            SRCDLogNormalParameters<T> p;
            T n{}, c{}, q{};                     // the moments as the rates read them (times the activation)
            T activation{1.0};
            bool empty=true;
            T radius{};                          // R_k or L_k = lambda_k sqrt(m_bar)
            T numberDensity{};                   // N_k = n_k / Omega
            T sinkDensity{};                     // S_k (eq:sinkdensity)
            std::array<double,S> captureEfficiency{};   // Z_{k,m} (eq:Zsk, eq:nature-bias)
            T equilibriumVacancy{};              // c^{v,eq}_k (eq:ceq; eq:S-em-moments for sfp, sfbp)
            T sigmaNet{}, sigmaGross{};          // eq:S-sigmas
            T driftSize{};                       // m_bar Delta^{1/2} (eq:q-FP)
            T emissionRate{};                    // the P8 firing rate
            T emissionSize{};                    // the size an emission removes a vacancy from
            T climbSpeed{};                      // v_ex,k (eq:vabs)
            T climbSpeedBoundary{};              // v_ex,k on the layer's traffic (eq:boundary-traffic)
            T phiLL{}, nuLL{}, phiLN{}, nuLN{}, pLN{};   // eq:avrami, eq:S-pLN
            T widthP{}, width2P{}, perimeterWeight{};   // Delta^p, Delta^{2p}, Delta^{p/2 - 1/8}
            T reachRadiusLL{};                   // min(R_k, N_k^{-1/3})
            std::array<T,3> gateCollapse{}, gateBoundary{}, gateDissolution{}, gateRemoval{};
            T dissolutionRate{};                 // nu_dis,k (eq:gate-dissolution-basal)
            T removalRate{};                     // max[0, nu_rem,k - nu_van] (eq:gate-removal-vacancy-loops)
            T lowerBoundFlux{};                  // J^min_k (eq:S-Jmin)
        };

        //! 1 - e^{-x} (eq:avrami), as -expm1(-x).
        template <class T> static T avrami(const T& x) { using std::expm1; return -expm1(-x); }

        //! x / (e^x - 1) of eq:S-pLN, 1 at x <= 0.
        template <class T> static T biasExponent(const T& x)
        {
            using std::expm1;
            if(x<=0.0) return T(1.0);
            return x/expm1(x);
        }

        template <class T>
        static Family<T> family(const int& k,const T* state,const Mobile<T>& M,const T& networkDensity,
                                const SRCDKineticInputs& in,const SRCDKineticConditions& cond,const SRCDKineticOptions& opt)
        {
            using std::exp; using std::pow; using std::sqrt; using std::max; using std::min;
            Family<T> Fk;
            Fk.n=state[SRCDState::blocks[SRCDState::numberOfClusters].first+k];
            Fk.c=state[SRCDState::blocks[SRCDState::storedDefects].first+k];
            Fk.q=state[SRCDState::blocks[SRCDState::secondMoment].first+k];
            Fk.p=L::parameters(Fk.n,Fk.c,Fk.q,opt.smoothClosure? opt.closureWidthFloor : 0.0);
            Fk.empty=Fk.p.empty;
            const bool loop(G::isLoop(k));
            for(int m=0;m<S;++m)
            {
                Fk.captureEfficiency[m]=C::captureEfficiency(k,m,in.z0v,in.z0i,M.anisotropy[m],in.chi,1.0,in.natureAsymmetry);
            }
            if(Fk.empty) return Fk;
            if(opt.smoothClosure)
            {
                // eq:smooth-activation: the rates read a {n, c, q}; a <= 0 is the empty family.
                Fk.activation=L::activation(Fk.p,Fk.n,opt.closureActivationNumber,opt.closureActivationWidth);
                if(Fk.activation<=0.0)
                {
                    Fk.empty=true;
                    return Fk;
                }
                if(Fk.activation<1.0)
                {
                    Fk.n=Fk.activation*Fk.n;
                    Fk.c=Fk.activation*Fk.c;
                    Fk.q=Fk.activation*Fk.q;
                }
            }
            const T lambda(in.lambda[k]);
            Fk.radius=G::lengthOfSize(lambda,Fk.p.meanSize);
            Fk.numberDensity=Fk.n/in.omega;
            Fk.sinkDensity=C::sinkDensity(k,Fk.p,Fk.n,lambda,T(in.omega),T(in.cSfp),T(in.cSfbp));
            Fk.driftSize=Fk.p.meanSize*L::widthPower(Fk.p,0.5);
            if(!loop)
            {
                // eq:emission, eq:S-em-moments: the family's averaged emission and its effective c^{v,eq}_k
                if(opt.thermalEmission)
                {
                    const SRCDBasalEnergies::State s(k==G::sfp? SRCDBasalEnergies::pyramid : SRCDBasalEnergies::bipyramid);
                    const SRCDEmissionAverages<T> e(SRCDGaussHermiteEmission::familyEmission(s,Fk.p,opt.rule,
                                                    k==G::sfp? in.cSfp : in.cSfbp,in.omega,Fk.captureEfficiency[C::v],
                                                    M.diffusivity[C::v],in.formationEnergyVacancy,M.kT,in.basal));
                    Fk.equilibriumVacancy=e.equilibriumVacancy;
                    Fk.emissionRate=Fk.n*e.meanRate;
                    Fk.emissionSize=e.meanRate>0.0? T(e.sizeWeightedRate/e.meanRate) : Fk.driftSize;
                }
                else
                {
                    Fk.equilibriumVacancy=T(0.0);
                    Fk.emissionRate=T(0.0);
                    Fk.emissionSize=Fk.driftSize;
                }
            }
            else
            {
                // eq:ceq with eq:eps-loop at the mean size
                Fk.equilibriumVacancy=opt.thermalEmission? T(exp(-(in.formationEnergyVacancy
                                       +G::polarityOf(k)*loopSelfEnergySlopeEV(k,Fk.p.meanSize,in))/M.kT)) : T(0.0);
            }
            // eq:S-sigmas and the traffic of eq:vabs
            T net(0.0), gross(0.0), traffic(0.0);
            for(int m=0;m<S;++m)
            {
                const double size(contentMagnitude(m));
                const double zd(Fk.captureEfficiency[m]*M.diffusivity[m]);
                const T emitted(m==C::v? Fk.equilibriumVacancy : T(0.0));
                net=net+C::characterSign(k,m)*size*zd*(M.c[m]-emitted);
                gross=gross+size*size*zd*(M.c[m]+emitted);
                traffic=traffic+size*zd*(M.c[m]+emitted);
            }
            Fk.sigmaNet=net;
            Fk.sigmaGross=gross;
            if(loop)
            {
                // eq:SvL at the mean size, emitting at the drift size
                Fk.emissionRate=Fk.sinkDensity*Fk.captureEfficiency[C::v]*M.diffusivity[C::v]*Fk.equilibriumVacancy;
                Fk.emissionSize=Fk.driftSize;
            }
            // eq:S-Jmin: J^min_k = n_k phi_k(m_min) max[0, -sigma_k(m_min) Sigma^net_k]
            const double mMin(in.mMin[k]);
            const T sigmaMin(C::singleClusterCaptureStrength(k,T(mMin),lambda,T(in.omega),T(in.cSfp),T(in.cSfbp)));
            Fk.lowerBoundFlux=Fk.n*L::density(Fk.p,T(mMin))*max(T(-sigmaMin*Fk.sigmaNet),T(0.0));
            if(!loop)
            {
                // eq:basal-chain: the collapse gates; eq:gate-dissolution-basal: below m_dis,k
                const double gate(k==G::sfp? in.gates.col.gate : in.gates.bcol.gate);
                for(int j=0;j<3;++j) Fk.gateCollapse[j]=L::gateAbove(Fk.p,T(gate),double(j));
                const double mDis(in.mDis[k]);
                const T sigmaDis(C::singleClusterCaptureStrength(k,T(mDis),lambda,T(in.omega),T(in.cSfp),T(in.cSfbp)));
                Fk.dissolutionRate=max(T(-sigmaDis*Fk.sigmaNet),T(0.0));
                for(int j=0;j<3;++j) Fk.gateDissolution[j]=L::gateBelow(Fk.p,T(mDis),double(j));
                return Fk;
            }
            // eq:vabs
            Fk.climbSpeed=L::perimeterFactor(Fk.p)/in.edgeComponent[k]*traffic;
            // eq:boundary-traffic: within R_k of an absorbing face the edge sees the layer's mean concentration
            T trafficBoundary(traffic);
            if(M.layered && cond.boundaryDistance<valueOf(Fk.radius))
            {
                const T w(T(1.0)-cond.boundaryDistance/Fk.radius);
                trafficBoundary=T(0.0);
                for(int m=0;m<S;++m)
                {
                    const double size(contentMagnitude(m));
                    const double zd(Fk.captureEfficiency[m]*M.diffusivity[m]);
                    const T emitted(m==C::v? Fk.equilibriumVacancy : T(0.0));
                    const T seen(M.c[m]+0.5*w*max(T(Fk.radius*M.gradient[m]-M.c[m]),T(0.0)));
                    trafficBoundary=trafficBoundary+size*zd*(seen+emitted);
                }
            }
            Fk.climbSpeedBoundary=L::perimeterFactor(Fk.p)/in.edgeComponent[k]*trafficBoundary;
            // eq:avrami with the capped reaches
            const T spacingLL(pow(Fk.numberDensity,-1.0/3.0));
            Fk.reachRadiusLL=min(Fk.radius,spacingLL);
            Fk.phiLL=avrami(T(in.kappaLL*4.0/3.0*pi*Fk.reachRadiusLL*Fk.reachRadiusLL*Fk.reachRadiusLL*Fk.numberDensity));
            Fk.nuLL=in.cLL[k]*Fk.climbSpeed*pow(Fk.numberDensity,1.0/3.0);
            if(networkDensity>0.0)
            {
                const T spacingLN(1.0/sqrt(networkDensity));
                const T reachLN(min(Fk.radius,spacingLN));
                Fk.phiLN=avrami(T(in.kappaLN*pi*reachLN*reachLN*networkDensity));
                Fk.nuLN=in.cLN[k]*Fk.climbSpeed*sqrt(networkDensity);
                // eq:S-pLN below the cap R_k < rho_N^{-1/2}; 0 at and above it
                const T bias(biasExponent(T(in.kappaLN*pi*Fk.radius*Fk.radius*networkDensity)));
                Fk.pLN=Fk.radius<spacingLN? bias : T(0.0);
            }
            else
            {
                Fk.phiLN=T(0.0);
                Fk.nuLN=T(0.0);
                Fk.pLN=T(0.0);
            }
            Fk.widthP=pow(Fk.p.width,Fk.pLN);
            Fk.width2P=pow(Fk.p.width,T(2.0*Fk.pLN));
            Fk.perimeterWeight=pow(Fk.p.width,T(0.5*Fk.pLN-0.125));
            // eq:gate-removal: the boundary gate m_gb(x) and the complement at m_van
            if(opt.boundaryLoopRemoval)
            {
                const T mGb(G::boundaryGateSize(T(cond.boundaryDistance),lambda));
                for(int j=0;j<3;++j) Fk.gateBoundary[j]=L::gateAbove(Fk.p,mGb,double(j));
            }
            for(int j=0;j<3;++j) Fk.gateDissolution[j]=L::gateBelow(Fk.p,T(in.mVan),double(j));
            // eq:gate-removal-vacancy-loops: the vacancy loops below m_rem = 2
            if(G::polarityOf(k)<0)
            {
                const T sigmaRem(C::singleClusterCaptureStrength(k,T(SRCDKineticInputs::minimumLoopSize),lambda,
                                                                 T(in.omega),T(in.cSfp),T(in.cSfbp)));
                const T nuRem(max(T(-sigmaRem*Fk.sigmaNet),T(0.0)));
                Fk.removalRate=max(T(nuRem-in.nuVan),T(0.0));
                for(int j=0;j<3;++j) Fk.gateRemoval[j]=L::gateBelow(Fk.p,T(SRCDKineticInputs::minimumLoopSize),double(j));
            }
            return Fk;
        }

        template <class T>
        struct Context
        {
            Mobile<T> mobile;
            std::array<Family<T>,F> family;
            T networkDensity{};
            T omegaC{};                          // eq:omega-c
            double collapseRate=0.0;             // nu_col = nu_bcol at the gate (eq:nu-col)
            std::array<double,F> cascadePartition{};   // epsilon_k(T) (eq:eps-T, eq:cascade-fraction-specimen)
            std::array<double,F> nucleationSize{};     // m^nuc_k (eq:nuc, eq:nucleus-size-material)
            double grownInDensity=0.0;           // s rho_N^0(T) (eq:rhoN0-T, eq:rhoN0-group)
        };

        template <class T>
        static Context<T> evaluate(const T* state,const SRCDKineticInputs& in,const SRCDKineticConditions& cond,
                                   const SRCDKineticOptions& opt)
        {
            Context<T> X;
            X.mobile=mobile(state,in,cond,opt);
            X.networkDensity=state[SRCDState::blocks[SRCDState::network].first];
            for(int k=0;k<F;++k) X.family[k]=family(k,state,X.mobile,X.networkDensity,in,cond,opt);
            // eq:omega-c: f_adj / 6 of the faulted loops; 1/6 when they are empty
            X.omegaC=X.family[G::cf].empty? T(1.0/6.0)
                                           : SRCDBasalEnergies::perfectLoopFraction(in.latticeC,X.family[G::cf].reachRadiusLL);
            X.collapseRate=SRCDBasalEnergies::collapseRateAtGate(cond.temperature,in.basal);
            for(int k=0;k<F;++k)
            {
                X.cascadePartition[k]=cond.cascadePartition(in,k);
                X.nucleationSize[k]=cond.nucleationSize(in,k);
            }
            X.grownInDensity=in.grownInDensityAt(cond.temperature);
            if(cond.networkDensityMultiplier!=1.0) X.grownInDensity=cond.networkDensityMultiplier*X.grownInDensity;
            return X;
        }
    };
}
#endif
