/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_DispersedObstaclesBase_H_
#define model_DispersedObstaclesBase_H_

#include <map>
#include <memory>
#include <vector>
#include <cmath>   // Wendland C2 kernel
#include <cfloat>  // Wendland C2 kernel
#include <algorithm> // std::max, std::min

#include <atomic>  // debug
#include <mutex>   // debug
#include <iostream>   // debug

#include <DefectiveCrystal/DefectiveCrystalBase.h>
#include <LinearInterpolant.h>
#include <SimplexTraits.h>

namespace model 
{
// obstacle species; selects the G(d,h/R) fit in DispersedObstacleBase::G
enum class ObstacleSpecies { Sigma, Void, Loops1, Loops2 };

struct DispersedObstacleStrength 
{
  ObstacleSpecies species = ObstacleSpecies::Sigma; // [ADDED]
  Eigen::Vector<double, 2> sizeLimits;
  Eigen::Vector<double, 2> numberDensityLimits;
  std::array<std::shared_ptr<LinearInterpolant>, 4> strengthCurves;
  double d0 = 0.0; // reference diameter of G, in b (3 nm); assumes d0 = 2*sizeLimits(0)
  // h/R at which G(d0,h/R) = 1, i.e. where tau_c,0 is read from the curves:
  //   0 for sigma, voids, loops2;  x0,ref = 0.833 for loops1
  double hR0 = 0.0;

  // reference strength of Eq. (21), defined as tau_c,0(N) = tau_c(N,d0,0)
  // taken at h/R=0 from curves 0 (Nmin) and 3 (Nmax), interpolated in log N
  double tauc0(const double &N) const
  {
    const double f0(std::max(strengthCurves[0]->f(hR0), 0.0));               
    // Below the lowest calibrated density N_min = numberDensityLimits(0):
    // tau_c,0(N) = tau_c,0(N_min) (N/N_min)^(1/3), i.e. tau ~ 1/L with L = N^(-1/3).
    // Continuous at N_min and zero at N = 0, so an obstacle at the edge of the kernel
    // support (N -> 0 when it is alone) no longer gives a finite threshold.
    const double N0(numberDensityLimits(0));
    if (N0 > 0.0 && N < N0)
    {
      return f0 * std::cbrt(std::max(N, 0.0) / N0);
    }
    if (!strengthCurves[3] || numberDensityLimits(1) <= numberDensityLimits(0))  // loops2
    {                                                                          
      return f0;                                                              
    }                                                                            
    const double nC(std::min(std::max(N, numberDensityLimits(0)), numberDensityLimits(1)));
    const double w(std::log(nC / numberDensityLimits(0)) / std::log(numberDensityLimits(1) / numberDensityLimits(0)));
    return (1.0 - w) * f0 + w * std::max(strengthCurves[3]->f(hR0), 0.0);      
  }
};

template <int dim> struct DispersedObstacleBase
{
  typedef typename DefectiveCrystalBase<dim>::VectorDim VectorDim;
  typedef typename DefectiveCrystalBase<dim>::MatrixDim MatrixDim;

  const VectorDim P;                  // obstacle position 
  const SimplexID<dim + 1> simplexID; // simplex containing the obstacle
  const double radius;                // obstacle radius

  std::shared_ptr<DispersedObstacleStrength> strength;

  DispersedObstacleBase(const VectorDim &P_in, const SimplexID<dim + 1> &simplexID_in, const double &radius_in, std::shared_ptr<DispersedObstacleStrength> &strength_in)
 
      : P(P_in), simplexID(simplexID_in), radius(radius_in), strength(strength_in) {}

  // species-dependent G(d,h/R); h = |(P-x).n|, d = 2*radius
  double G(const VectorDim &x, const VectorDim &n) const
  {
    if (radius < FLT_EPSILON)
    {
      return 0.0;
    }
    const double hR(std::fabs((this->P - x).dot(n)) / radius);
    switch (strength->species)
    {
      case ObstacleSpecies::Sigma:
      {// G = (d/d0)^nG * exp[-((h/R)/alphaG)^betaG], d0 = 3 nm (unchanged)
        if (strength->d0 < FLT_EPSILON) return 0.0;
        constexpr double nG(1.183);     // size exponent
        constexpr double alphaG(0.987); // h/R scale
        constexpr double betaG(3.634);  // h/R shape exponent
        return std::pow(2.0 * radius / strength->d0, nG) * std::exp(-std::pow(hR / alphaG, betaG));
      }
      case ObstacleSpecies::Void:
      {// G = (d/d0)^nG * [1-(h/R)^aG]^bG for h/R < 1, G = 0 for h/R >= 1, d0 = 2 nm
        if (strength->d0 < FLT_EPSILON || hR >= 1.0) return 0.0;
        constexpr double nG(0.1595);
        constexpr double aG(4.147);
        constexpr double bG(0.0989);
        return std::pow(2.0 * radius / strength->d0, nG) * std::pow(1.0 - std::pow(hR, aG), bG);
      }
      case ObstacleSpecies::Loops1:
      {// G = (d/d0)^nG * (p+r) u^p / (r + p u^(p+r)),  u = (h/R)/x0(d),  x0(d) = x0ref (d/d0)^s, d0 = 2 nm
        if (strength->d0 < FLT_EPSILON) return 0.0;
        constexpr double nG(0.517);
        constexpr double x0ref(0.833); // must equal strength->hR0 set in DispersedObstacles.cpp
        constexpr double s(0.062);
        constexpr double p(1.554);
        constexpr double r(6.818);
        const double dRatio(2.0 * radius / strength->d0);
        const double u(hR / (x0ref * std::pow(dRatio, s)));
        return std::pow(dRatio, nG) * (p + r) * std::pow(u, p) / (r + p * std::pow(u, p + r));
      }
      case ObstacleSpecies::Loops2:
      {// G = S + (1-S) k max(0, 2-h/R),  S = 1/(1+(h/R)^m); no size dependence
        constexpr double m(60.0);
        constexpr double k(0.196);
        const double S(1.0 / (1.0 + std::pow(hR, m)));
        return S + (1.0 - S) * k * std::max(0.0, 2.0 - hR);
      }
    }
    return 0.0;
  }
};
 
template <int dim> struct DispersedObstaclesBase 
{
  typedef typename DefectiveCrystalBase<dim>::VectorDim VectorDim;
  typedef typename DefectiveCrystalBase<dim>::MatrixDim MatrixDim;
  // typedef Simplex<dim,dim> SimplexType;
 
  typedef std::shared_ptr<DispersedObstacleBase<dim>> ObstaclePtrType;
  typedef std::vector<ObstaclePtrType> ObstacleVectorType;
  typedef std::map<SimplexID<dim+1>, ObstacleVectorType> ObstacleContainerType;
 
  DefectiveCrystalBase<dim> &ddBase;
  ObstacleContainerType obstacleMap;

  /* Wendland C2 capture radius cgL (kernel support radius), in code
   * units of b. Set from cgL_SI in
   * DispersedObstacles::initializeConfiguration. */
  double cgL;

  mutable std::atomic<int> dbgTotal{0};        //debug
  mutable std::atomic<int> dbgActive{0};        //debug
  mutable std::atomic<int> dbgPinned{0};
  mutable std::mutex dbgMutex;
  mutable double dbgMaxTauObs{0.0};
  mutable double dbgMaxTau{0.0};
  mutable double dbgSumAbsTau{0.0};
  mutable double dbgSumTauB{0.0};
  mutable double dbgTauObsAtMaxTau{0.0};
  // coarse-graining output: (count,N) per qPoint for the step 
  mutable std::vector<std::pair<size_t, double>> qpDensity;
  mutable long long qpDensityRunID{-1}; // step of the records currently held

  void recordDensity(const size_t &count, const double &N) const 
  {
    std::lock_guard<std::mutex> lock(dbgMutex);
    // drop the previous step's records, so only the current step is held
    if (static_cast<long long>(ddBase.simulationParameters.runID) != qpDensityRunID)
    {
      qpDensity.clear();
      qpDensityRunID = static_cast<long long>(ddBase.simulationParameters.runID);
    }
    qpDensity.emplace_back(count, N);
  }

  void dbgRecord(const double& tauObs, const double& tau) const
  {
    dbgTotal++;
    if(tauObs > 0.0)
    {
      dbgActive++;
      if(tauObs >= std::fabs(tau)) dbgPinned++;
    }
    std::lock_guard<std::mutex> lock(dbgMutex);
    dbgSumAbsTau += std::fabs(tau);
    dbgSumTauB   += std::min(tauObs, std::fabs(tau));
    if(std::fabs(tau) >= dbgMaxTau) dbgTauObsAtMaxTau = tauObs;
    if(tauObs > dbgMaxTauObs) dbgMaxTauObs = tauObs;
    if(std::fabs(tau) > dbgMaxTau) dbgMaxTau = std::fabs(tau);
  }

  void dbgPrintAndReset() const
  {
    std::cout<<"[OBS] qPts="<<dbgTotal<<" active="<<dbgActive
             <<" pinned="<<dbgPinned<<" maxTauObs="<<dbgMaxTauObs
             <<" maxTau="<<dbgMaxTau
             <<" resistFrac="<<(dbgSumAbsTau>0.0? dbgSumTauB/dbgSumAbsTau : 0.0)
             <<" tauObsAtDriver="<<dbgTauObsAtMaxTau<<std::endl;                     //debug
    dbgTotal=0; dbgActive=0; dbgPinned=0; dbgMaxTauObs=0.0; dbgMaxTau=0.0;          //debug
  }                                                                                 //debug

   DispersedObstaclesBase(DefectiveCrystalBase<dim> &ddBase_in)
      : ddBase(ddBase_in), cgL(0.0) {}

 
  /* Wendland C2 kernel of support radius cgL, normalized
   *  integral of W over the sphere d <= cgL equals one:
   *   W(d) = 21/(2*pi*cgL^3) * (1-q)^4 * (1+4q),  q = d/cgL <= 1
   *   W(d) = 0,                                   d > cgL      */
  double kernelW(const double &d) const 
  {
    if (cgL < FLT_EPSILON || d >= cgL) 
    {
      return 0.0;
    }
    const double q(d / cgL);
    const double p(1.0 - q);
    return (21.0 / (2.0 * M_PI * cgL * cgL * cgL)) * p * p * p * p * (1.0 + 4.0 * q);
  }

  ObstacleContainerType &obstacles() { return obstacleMap; }
 
  const ObstacleContainerType &obstacles() const { return obstacleMap; }
 
  void clear() { obstacleMap.clear(); }
};

} // namespace model
#endif