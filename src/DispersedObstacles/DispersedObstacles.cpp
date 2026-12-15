/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */
 
#ifndef model_DispersedObstacles_cpp_
#define model_DispersedObstacles_cpp_
 
#include <DispersedObstacles.h>
#include <InterpolantBase.h>
#include <LinearInterpolant.h>

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
 
namespace model {
template <int dim>
DispersedObstacles<dim>::DispersedObstacles(MicrostructureContainerType &mc)
    : /* init */ MicrostructureBase<dim>("DispersedObstacles", mc)
      /* init */,
      DispersedObstaclesBase<dim>(this->microstructures.ddBase)
// /* init */ ,ddBase(mc.ddBase)
{
  
}
 
template <int dim>
Eigen::MatrixXd
DispersedObstacles<dim>::normalizedStrength(Eigen::MatrixXd strength) 
{
  // strength.col(0) /= this->microstructures.ddBase.poly.b_SI;
  // col(0) is now h/R (dimensionless)  
  strength.col(1) /= this->microstructures.ddBase.poly.mu_SI;
  return strength;
}
 
template <int dim>
void DispersedObstacles<dim>::initializeConfiguration(const DefectiveCrystalConfigIO<dim> &configIO, const std::ofstream &f_file,const std::ofstream &F_labels) 
{
  this->lastUpdateTime = this->ddBase.simulationParameters.totalTime;
  this->clear();
  this->obstacleFileWritten = false;
  if (!seedObstacles)
  {
    return;
  }

  const std::string inputFolder(this->microstructures.ddBase.simulationParameters.traitsIO.inputFilesFolder);
  const double b_SI(this->microstructures.ddBase.poly.b_SI);
 
  // Common Wendland C2 capture radius cgL 
  TextFileParser commonParser(inputFolder + "/DispersedObstaclesCommon.txt");
  this->cgL = commonParser.readScalar<double>("cgL_SI", true) / b_SI;
  const auto seedSpecies = [this, &inputFolder, &b_SI](const std::string &fileName,
                                                       const ObstacleSpecies &species,
                                                       const double &d0_SI,
                                                       const double &hR0,
                                                       const bool &singleCurve)
  {
    TextFileParser parser(inputFolder + "/" + fileName);
    const int numberOfObstacles(static_cast<int>(parser.readScalar<double>("numberOfObstacles", true)));
 
    std::shared_ptr<DispersedObstacleStrength> strength(new DispersedObstacleStrength());
    strength->species = species;
    strength->d0 = d0_SI / b_SI;
    strength->hR0 = hR0;
 
    if (singleCurve)
    {
      const double R(parser.readScalar<double>("sizeLimits_SI", true) / b_SI);
      const double N(parser.readScalar<double>("numberDensityLimits_SI", true) * std::pow(b_SI, 3));
      strength->sizeLimits << R, R;
      strength->numberDensityLimits << N, N;
      strength->strengthCurves[0].reset(new LinearInterpolant(normalizedStrength(parser.readMatrixCols<double>("strength0_SI", 2, true)), ExtrapolationMethod(0, 0)));
    }
    else
    {
      strength->sizeLimits = parser.template readMatrix<double, 1, 2>("sizeLimits_SI", true) / b_SI;
      strength->numberDensityLimits = parser.template readMatrix<double, 1, 2>("numberDensityLimits_SI", true) * std::pow(b_SI, 3);
      for (int c = 0; c < 4; ++c)
      {
        strength->strengthCurves[c].reset(new LinearInterpolant(normalizedStrength(parser.readMatrixCols<double>("strength" + std::to_string(c) + "_SI", 2, true)), ExtrapolationMethod(0, 0)));
      }
    }
 
    int seeded(0);
    for (int n = 0; n < numberOfObstacles; ++n)
    {
      const VectorDim &P(this->ddBase.poly.randomLatticePointInMesh().first.cartesian());
      const std::pair<bool, const Simplex<dim, dim> *> searchPair(this->ddBase.mesh.search(P));
 
      if (searchPair.first && searchPair.second != nullptr)
      {
        const double obstacleRadius = strength->sizeLimits[0] + (strength->sizeLimits[1] - strength->sizeLimits[0]) * (static_cast<double>(rand()) / RAND_MAX);
 
        this->obstacles()[searchPair.second->xID].push_back(std::make_shared<DispersedObstacleBase<dim>>(P, searchPair.second->xID, obstacleRadius, strength));
        ++seeded;
      }
    }
    std::cout << "DispersedObstacles: " << fileName << " seeded " << seeded << " of " << numberOfObstacles << std::endl;
  };
 
  //          file                          species                   d0_SI  hR0    singleCurve
  seedSpecies("SigmaInclusionStrength.txt", ObstacleSpecies::Sigma,  3e-9,  0.0,   false);
  seedSpecies("VoidStrength.txt",           ObstacleSpecies::Void,   2e-9,  0.0,   false);
  seedSpecies("Loops1Strength.txt",         ObstacleSpecies::Loops1, 2e-9,  0.833, false); // hR0 = x0,ref
  seedSpecies("Loops2Strength.txt",         ObstacleSpecies::Loops2, 0.0,   0.0,   true);  // G has no size term
  // 
}

template <int dim> void DispersedObstacles<dim>::solve() 
{

}

template <int dim> void DispersedObstacles<dim>::updateConfiguration() 
{
  this->lastUpdateTime = this->ddBase.simulationParameters.totalTime;
  this->dbgPrintAndReset();            // debug
}

template <int dim> double DispersedObstacles<dim>::getDt() const 
{
  return this->ddBase.simulationParameters.dtMax;
}

template <int dim>
void DispersedObstacles<dim>::output(DefectiveCrystalConfigIO<dim> &configIO, DefectiveCrystalAuxIO<dim> &auxIO, std::ofstream &f_file, std::ofstream &F_labels) const 
{
  if (!this->obstacleFileWritten)
  {
    const std::string obstacleFileName(this->ddBase.simulationParameters.traitsIO.auxFolder
                                       + "/dispersedObstacles_"
                                       + std::to_string(this->ddBase.simulationParameters.runID)
                                       + ".txt");
    std::ofstream obstacleFile(obstacleFileName);
    if (!obstacleFile.is_open())
    {
      throw std::runtime_error("Cannot open file " + obstacleFileName);
    }
    obstacleFile << "# x y z radius species (units of b; species: 0=Sigma 1=Void 2=Loops1 3=Loops2)\n";
    obstacleFile << std::setprecision(10);
    for (const auto &simplexObs : this->obstacles())
    {
      for (const auto &obs : simplexObs.second)
      {
        for (int d = 0; d < dim; ++d)
        {
          obstacleFile << obs->P(d) << " ";
        }
        obstacleFile << obs->radius << " " << static_cast<int>(obs->strength->species) << "\n";
      }
    }
    this->obstacleFileWritten = true;
  }

  // Coarse-graining output: one line per qPoint, "count N", where
  // count is the number of obstacles inside |P_i-r| < cgL and
  // N = sum_i W_cgL is the kernel density in 1/b^3. 
  const double bCubed(std::pow(this->microstructures.ddBase.poly.b_SI, 3));
  const std::string densityFile(this->ddBase.simulationParameters.traitsIO.auxFolder
                                + "/qpDensity_"
                                + std::to_string(this->ddBase.simulationParameters.runID)
                                + ".txt");
  std::ofstream nFile(densityFile);
  for (const auto &qp : this->qpDensity) 
  {
    nFile << qp.first << " " << std::setprecision(15) << qp.second / bCubed << "\n";
  }
  this->qpDensity.clear();
}

template <int dim>
typename DispersedObstacles<dim>::VectorDim
DispersedObstacles<dim>::inelasticDisplacementRate(const VectorDim &x, const NodeType *const node, const ElementType *const ele, const SimplexDim *const guess) const 
{
  return VectorDim::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::MatrixDim
DispersedObstacles<dim>::averagePlasticDistortion() const 
{
  return MatrixDim::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::MatrixDim
DispersedObstacles<dim>::averagePlasticDistortionRate() const 
{
  return MatrixDim::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::VectorDim
DispersedObstacles<dim>::displacement(const VectorDim &, const NodeType *const, const ElementType *const, const SimplexDim *const) const 
{
  return VectorDim::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::MatrixDim
DispersedObstacles<dim>::stress(const VectorDim &x, const NodeType *const, const ElementType *const, const SimplexDim *const) const 

{
  return MatrixDim::Zero();
}


template <int dim>
typename DispersedObstacles<dim>::VectorMSize
DispersedObstacles<dim>::mobileConcentration(const VectorDim &,const NodeType *const, const ElementType *const, const SimplexDim *const) const 
{
  return VectorMSize::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::MobileClusterFluxType
DispersedObstacles<dim>::mobileClusterFlux(const VectorDim &,const NodeType *const, const ElementType *const, const SimplexDim *const) const 
{
  return MobileClusterFluxType::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::VectorISize
DispersedObstacles<dim>::immobileClusters(const VectorDim &,const NodeType *const, const ElementType *const, const SimplexDim *const) const 
{
  return VectorISize::Zero();
}

template <int dim>
typename DispersedObstacles<dim>::MatrixDim
DispersedObstacles<dim>::averageStress() const 
{
  return MatrixDim::Zero();
}

template struct DispersedObstacles<3>;
} // namespace model
#endif