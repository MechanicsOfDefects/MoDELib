#ifndef model_CoupledClimbSolve_H_
#define model_CoupledClimbSolve_H_
#include <Eigen/Dense>
#include <Eigen/SparseLU>
#include <memory>
#include <functional>
#include <string>
namespace model
{
    struct ClimbGMRESOptions
    {
        double physicalRelativeTolerance=1.e-10;
        static ClimbGMRESOptions fromFile(const std::string&);
        void validate() const;
    };
    // Dense physical operator, sparse local right preconditioner. No interaction
    // is dropped from the balance. Constraint reduction precedes preconditioning.
    class CoupledClimbSolve
    {
        const ClimbGMRESOptions options;
        Eigen::MatrixXd matrix;
        std::function<Eigen::VectorXd(const Eigen::VectorXd&)> physicalOperator;
        Eigen::VectorXd product(const Eigen::VectorXd&) const;
        Eigen::SparseMatrix<double> map;
        Eigen::SparseMatrix<double> inactiveMap;
        Eigen::VectorXd scale;
        Eigen::SparseLU<Eigen::SparseMatrix<double>> localSolver;
        Eigen::Index physicalSize=0;
        bool ready=false;
        // Scaled reduced solution, valid only for the current operator and constraints.
        mutable Eigen::VectorXd previousSolution;
        mutable std::unique_ptr<Eigen::PartialPivLU<Eigen::MatrixXd>> directFallback;
    public:
        explicit CoupledClimbSolve(ClimbGMRESOptions optionsIn={});
        void compute(const Eigen::MatrixXd&,const Eigen::SparseMatrix<double>& local,
                     const Eigen::SparseMatrix<double>& constraints);
        // Matrix-free path: no dense materialization or dense LU fallback.
        void computeOperator(std::function<Eigen::VectorXd(const Eigen::VectorXd&)>,
                             const Eigen::SparseMatrix<double>& local,const Eigen::SparseMatrix<double>& constraints);
        Eigen::VectorXd solve(const Eigen::VectorXd&) const;
        bool usesDirectFallback() const
        {
            return bool(directFallback);
        }
    };
}
#endif
