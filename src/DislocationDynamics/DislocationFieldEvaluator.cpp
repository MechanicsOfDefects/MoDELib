#include <cfloat>
#include <FMM/BoxBoundaryTolerance.h>
#include <DislocationDynamics/DislocationFieldEvaluator.h>
#include <DislocationDynamics/DislocationNetwork.h>
namespace model
{
    template <int dim>
    DislocationFieldEvaluator<dim>::DislocationFieldEvaluator(const DislocationNetwork<dim> &network,
                                                              std::shared_ptr<BoxTree<dim>> tree)
        : network_(network), tree_(std::move(tree))
    {
        if (!tree_)
        {
            throw std::invalid_argument("Field evaluator requires a box tree");
        }
    }
    template <int dim> DislocationFieldEvaluator<dim>::~DislocationFieldEvaluator() = default;
    template <int dim>
    void DislocationFieldEvaluator<dim>::prepareFMMStress(double mu, double nu,
                                                          const ScreenedDislocationOptions &options)
    {
        if (network_.ddBase.periodicLatticeBasis.cols() != 0 &&
            (options.screened || options.periodicBasis.rows() != 3 ||
             options.periodicBasis.cols() != network_.ddBase.periodicLatticeBasis.cols() ||
             !options.periodicBasis.isApprox(network_.ddBase.periodicLatticeBasis)))
        {
            throw std::logic_error("Periodic stress requires a matching exterior operator");
        }
        if(targets_.empty()) { return; }
        std::vector<helmholtzSegment::Segment> segments;
        for (const auto &entry : network_.networkLinks())
        {
            const auto segment = entry.second.lock();
            if (!segment)
            {
                throw std::logic_error("Expired stress segment");
            }
            if (!segment->hasZeroBurgers())
            {
                segments.push_back({segment->source->get_P(), segment->sink->get_P(), segment->burgers()});
            }
        }
        auto sharedOptions = options;
        sharedOptions.segmentSplits = network_.segmentSplits();
        DislocationTargetArrays<dim> targets;
        for(const auto& entry:targets_) { const auto& x=entry.second; targets.positions.append({x[0],x[1],x[2]}); }
        auto next =
            std::make_unique<FMMStressEvaluator>(network_.ddBase.fmmContext->manager, tree_,
                                                 targets, mu, nu, sharedOptions, segments);
        next->evaluate();
        stress_ = std::move(next);
    }
    template <int dim> bool DislocationFieldEvaluator<dim>::hasFMMStress() const
    { return bool(stress_) && targetRevision_==tree_->revision(); }
    template <int dim> std::size_t DislocationFieldEvaluator<dim>::targetLeaf(const Eigen::Matrix<double,dim,1>& point) const
    {
        auto x=point;
        const auto& lattice=network_.ddBase.periodicLatticeBasis;
        const auto tolerance=boxBoundaryTolerance(tree_->lower(),tree_->upper());
        if(lattice.cols() && x.allFinite() && !tree_->contains(x,tolerance))
        {
            const Eigen::VectorXd q=lattice.colPivHouseholderQr().solve(x-tree_->physical(Eigen::Vector3d::Constant(.5)));
            x-=lattice*(q.array()+.5).floor().matrix();
        }
        if(!x.allFinite() || !tree_->contains(x,tolerance))
        { throw std::out_of_range("Stress target outside FMM root"); }
        const auto q=tree_->fractional(x);const int n=1<<tree_->depth();
        return std::clamp(int(q[0]*n),0,n-1)+n*(std::clamp(int(q[1]*n),0,n-1)+n*std::clamp(int(q[2]*n),0,n-1));
    }
    template <int dim> bool DislocationFieldEvaluator<dim>::containsTarget(const Eigen::Matrix<double,dim,1>& x) const
    { return targetRevision_==tree_->revision() && targets_.count(targetLeaf(x)); }
    template <int dim> void DislocationFieldEvaluator<dim>::registerTargets(const std::vector<Eigen::Matrix<double,dim,1>>& points)
    {
        if(targetRevision_!=tree_->revision()) { clear();targetRevision_=tree_->revision(); }
        // Validate the whole batch before changing a prepared plan.
        std::vector<std::size_t> leaves;leaves.reserve(points.size());
        for(const auto& x:points) { leaves.push_back(targetLeaf(x)); }
        bool changed=false;
        for(const auto leaf:leaves)
        { changed=targets_.emplace(leaf,tree_->cellCenter(tree_->depth(),leaf)).second || changed; }
        if(changed) { stress_.reset(); }
    }
    template <int dim>
    Eigen::Matrix<double, dim, dim>
    DislocationFieldEvaluator<dim>::fmmStressAt(const Eigen::Matrix<double, dim, 1> &x) const
    {
        if (!stress_)
        {
            throw std::logic_error("Prepare FMM stress before field queries");
        }
        return stress_->stressAt(x);
    }
    template <int dim> void DislocationFieldEvaluator<dim>::clear() { stress_.reset();targets_.clear(); }
    template class DislocationFieldEvaluator<3>;
} // namespace model
