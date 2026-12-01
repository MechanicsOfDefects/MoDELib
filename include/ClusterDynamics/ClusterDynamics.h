/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_ClusterDynamics_H_
#define model_ClusterDynamics_H_

#include <DislocationDynamics/ScreenedDislocationAssembly.h>
#include <DefectiveCrystal/MicrostructureContainer.h>
#include <ClusterDynamics/ClusterDynamicsParameters.h>
#include <ClusterDynamicsFEM.h>
//#include <SimpleNullSpaceSolver.h>
#include <DefectiveCrystal/UniformController.h>
//#include <SecondOrderReaction.h>

namespace model
{

    template<int dim>
    struct ClusterDynamics : public MicrostructureBase<dim>
    {
        
//        typedef Eigen::SparseMatrix<double> SparseMatrixType;
//    #ifdef _MODEL_PARDISO_SOLVER_
//        typedef Eigen::PardisoLLT<SparseMatrixType> DirectSPDSolverType;
//        typedef Eigen::PardisoLU<SparseMatrixType> DirectSquareSolverType;
//    #else
//        typedef Eigen::SimplicialLLT<SparseMatrixType> DirectSPDSolverType;
//        typedef Eigen::SparseLU<SparseMatrixType> DirectSquareSolverType;
//    #endif
//        typedef Eigen::ConjugateGradient<SparseMatrixType> IterativeSPDSolverType;
//        typedef Eigen::BiCGSTAB<SparseMatrixType> IterativeSquareSolverType;

        typedef typename MicrostructureBase<dim>::MatrixDim MatrixDim;
        typedef typename MicrostructureBase<dim>::VectorDim VectorDim;
        typedef MicrostructureContainer<dim> MicrostructureContainerType;

        static constexpr int mSize=ClusterDynamicsParameters<dim>::mSize;
        static constexpr int iSize=ClusterDynamicsParameters<dim>::iSize;

        typedef typename MicrostructureBase<dim>::ElementType ElementType;
        typedef typename MicrostructureBase<dim>::SimplexDim SimplexDim;
        typedef typename MicrostructureBase<dim>::NodeType NodeType;
        typedef typename MicrostructureBase<dim>::VectorMSize VectorMSize;
        typedef typename MicrostructureBase<dim>::MobileClusterFluxType MobileClusterFluxType;
        typedef typename MicrostructureBase<dim>::VectorISize VectorISize;


//        typedef typename ClusterDynamicsFEM<dim>::FiniteElementType FiniteElementType;
//        static constexpr int mSize=ClusterDynamicsParameters<dim>::mSize;
//        static constexpr int dVorder=4;
//        typedef IntegrationDomain<FiniteElementType,0,dVorder,GaussLegendre> VolumeIntegrationDomainType;
        
//        typedef typename ClusterDynamicsFEM<dim>::MobileTrialType MobileTrialType;
//        typedef typename ClusterDynamicsFEM<dim>::MobileGradType MobileGradType;
//        typedef typename ClusterDynamicsFEM<dim>::MobileFluxType MobileFluxType;
//        typedef BilinearForm<MobileGradType,TrialProd<Constant<double,1,1>,MobileFluxType>> MobileBilinearFormType;
//        typedef BilinearWeakForm<MobileBilinearFormType,VolumeIntegrationDomainType> MobileBilinearWeakFormType;
//
//        typedef TrialFunction<'d',mSize,FiniteElementType> MobileIncrementTrialType;
//        typedef TrialGrad<MobileIncrementTrialType> MobileIncrementGradType;
//        typedef TrialProd<FluxMatrix<dim>,MobileIncrementGradType> MobileIncrementFluxType;
//        typedef BilinearForm<MobileIncrementGradType,TrialProd<Constant<double,1,1>,MobileIncrementFluxType>> MobileIncrementBilinearFormType;
//        typedef BilinearWeakForm<MobileIncrementBilinearFormType,VolumeIntegrationDomainType> MobileIncrementBilinearWeakFormType;

//        typedef typename ClusterDynamicsFEM<dim>::ImmobileTrialType ImmobileTrialType;

        
        typedef UniformController<mSize*dim> UniformControllerType;
        typedef std::map<size_t,const std::unique_ptr<UniformControllerType>> UniformControllerContainerType; // one per each grain
        
        ClusterDynamics(MicrostructureContainerType& mc);
        
        const ClusterDynamicsParameters<dim>& cdp;
        const double concentrationAbsoluteFraction;

        const bool useClusterDynamicsFEM;
        const std::unique_ptr<ClusterDynamicsFEM<dim>> clusterDynamicsFEM;
        UniformControllerContainerType uniformControllers;

        
//        const int nodeListInternalExternal;
//        MobileIncrementTrialType mobileClustersIncrement;
//        VolumeIntegrationDomainType dV;
//        MobileBilinearWeakFormType mBWF;
//        MobileIncrementBilinearWeakFormType dmBWF;
//
////        FixedDirichletSolver<MobileBilinearWeakFormType> mSolver;
//        FixedDirichletSolver mSolver;
//
//        const Eigen::VectorXd cascadeGlobalProduction;
        
        void initializeConfiguration(const DefectiveCrystalConfigIO<dim>& configIO,const std::ofstream& f_file,const std::ofstream& F_labels) override;
        void registerSolvedQuantities(SolvedQuantityRegistry&) override;
        void solve() override;
        double getDt() const override;
        void output(DefectiveCrystalConfigIO<dim>& configIO,DefectiveCrystalAuxIO<dim>& auxIO,std::ofstream& f_file,std::ofstream& F_labels) const override;
        void updateConfiguration() override;
        MatrixDim averagePlasticDistortion() const override ;
        MatrixDim averagePlasticDistortionRate() const override;
        VectorDim displacement(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const override;
        MatrixDim stress(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const override;
        MatrixDim averageStress() const override;
        VectorDim inelasticDisplacementRate(const VectorDim&, const NodeType* const, const ElementType* const,const SimplexDim* const) const override;
        VectorMSize mobileConcentration(const VectorDim&, const NodeType* const, const ElementType* const,const SimplexDim* const) const override;
        MobileClusterFluxType mobileClusterFlux(const VectorDim&, const NodeType* const, const ElementType* const,const SimplexDim* const) const override;
        VectorISize immobileClusters(const VectorDim&, const NodeType* const, const ElementType* const,const SimplexDim* const) const override;

        void applyBoundaryConditions();
        double climbSourceConvergenceError(const Eigen::VectorXd& before,const Eigen::VectorXd& after,
                                           double relativeTolerance);
        bool solvedQuantityBoundaryCache=false;
        std::map<size_t,VectorMSize> solvedQuantitySinkConcentrations;
        // Geometry-only influence matrices, valid within one coupled solve.
        std::shared_ptr<DislocationConcentrationEvaluator> solvedQuantityConcentrationEvaluator;
        std::vector<Eigen::MatrixXd> solvedQuantityInfluence;
        std::vector<size_t> solvedQuantitySourceIDs;
        std::map<size_t,size_t> solvedQuantityTargetRows;
        size_t solvedQuantityInfluenceBuilds=0;



        // std::set<const Simplex<dim,dim>*> vertexSetNeighbors(const std::set<const Simplex<dim,dim>*>& inSet, const std::set<const Simplex<dim,dim>*>& usedEle) const;
        // std::pair<double,double> groupNi(const std::set<const Simplex<dim,dim>*>& inSet, const int &k) const;
        // void initializeDiscreteClimbLoops();
        
        
        static UniformControllerContainerType getUniformControllers(const DefectiveCrystalBase<dim>& ddBase,const ClusterDynamicsParameters<dim>& cdp);

    };



    
}
#endif

