/* This file is part of MoDELib, distributed under GNU GPL v2. */
#ifndef model_PeriodicGreenKernel_H_
#define model_PeriodicGreenKernel_H_
#include <cfloat>
#include <DislocationDynamics/CoreType.h>
#include <Eigen/Dense>
#include <FMM/BoxTree.h>
#include <FMM/FMMTranslationCache.h>
#include <vector>
#include <array>
namespace model
{
    // Initialization-only periodic Green function. Gaussian Ewald splitting here
    // constructs the exterior operator; it does not change the selected physical core.
    // Rank 1/2: free-space open directions, finite-part potential gauge.
    // Rank 3: zero-mean concentration and zero homogeneous stress.
    // tolerance controls lattice tails; quadrature and FMM interpolation errors
    // must be checked separately (it is not a total relative-error guarantee).
    class PeriodicGreenKernel
    {
        Eigen::MatrixXd lattice_,reciprocal_,inverse_;
        Eigen::Matrix3d transform_=Eigen::Matrix3d::Identity(),projector_;
        double core_,eta_,volume_,factor_=1,mu_=1,nu_=0.3,tolerance_;
        bool stress_;
        CoreType coreType_;
        double gaussianWeight(double) const;
        double realHelmholtzConcentration(double) const;
        std::array<double,27> realHelmholtzStress(const Eigen::Vector3d&) const;
        int realRadius_,waveRadius_;
        std::vector<Eigen::Vector3d> realShifts_,waves_;
        std::vector<std::array<double,4>> waveIntegrals_;
        double scalarConstant_=0;
        PeriodicGreenKernel(const Eigen::MatrixXd&,double,double,bool,const Eigen::Matrix3d&,double,double,double,CoreType);
    public:
        static PeriodicGreenKernel stress(const Eigen::MatrixXd& lattice,double mu,double nu,double core,double tolerance=1.e-10,double ewaldScale=2,CoreType coreType=CoreType::Cai);
        static PeriodicGreenKernel concentration(const Eigen::MatrixXd& lattice,const Eigen::Matrix3d& diffusion,double core,double tolerance=1.e-10,double ewaldScale=2,CoreType coreType=CoreType::Cai);
        Eigen::MatrixXd value(const Eigen::Vector3d&) const;
        Eigen::MatrixXd freeSpace(const Eigen::Vector3d&) const;
        std::vector<Eigen::Vector3d> imageShifts(unsigned radius) const;
        std::shared_ptr<const FMMTranslationBlock> rootOperator(const BoxTree<3>&,int order,const std::vector<Eigen::Vector3d>& explicitShifts) const;
        int periodicRank() const { return lattice_.cols(); }
        int sourceComponents() const { return stress_?9:1; }
        int fieldComponents() const { return stress_?6:1; }
    };
}
#endif
