/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_DislocationFieldEvaluator_H_
#define model_DislocationFieldEvaluator_H_
#include <DislocationDynamics/ScreenedDislocationAssembly.h>
namespace model
{
    template <int dim> class DislocationNetwork;
    template <int dim> class DislocationFieldEvaluator
    {
        const DislocationNetwork<dim> &network_;
        const std::shared_ptr<BoxTree<dim>> tree_;
        std::unique_ptr<FMMStressEvaluator> stress_;
        std::map<std::size_t,Eigen::Matrix<double,dim,1>> targets_;
        std::uint64_t targetRevision_=0;
        std::size_t targetLeaf(const Eigen::Matrix<double,dim,1>&) const;

      public:
        DislocationFieldEvaluator(const DislocationNetwork<dim> &, std::shared_ptr<BoxTree<dim>>);
        ~DislocationFieldEvaluator();
        void prepareFMMStress(double mu, double nu, const ScreenedDislocationOptions &);
        Eigen::Matrix<double, dim, dim> fmmStressAt(const Eigen::Matrix<double, dim, 1> &) const;
        bool hasFMMStress() const;
        bool containsTarget(const Eigen::Matrix<double,dim,1>&) const;
        void registerTargets(const std::vector<Eigen::Matrix<double,dim,1>>&);
        void clear();
    };
    extern template class DislocationFieldEvaluator<3>;
} // namespace model
#endif
