/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SphericalInclusionIndividualSpecification_cpp_
#define model_SphericalInclusionIndividualSpecification_cpp_

#include <SphericalInclusionIndividualSpecification.h>

namespace model
{
    SphericalInclusionIndividualSpecification::SphericalInclusionIndividualSpecification():
    /* init */ MicrostructureSpecificationBase("SphericalInclusion","Individual") 
//    /* init */,allowOverlap(false)
//    /* init */,allowOutside(false)
    {
        
    }

    SphericalInclusionIndividualSpecification::SphericalInclusionIndividualSpecification(const std::string& fileName):
    /* init */ MicrostructureSpecificationBase("SphericalInclusion","Individual",fileName)
    /* init */,radii_SI(this->parser->readArray<double>("radii_SI",true))
    /* init */,centers(radii_SI.size()? this->parser->readMatrix<double>("centers",radii_SI.size(),3,true) : Eigen::Matrix<double,Eigen::Dynamic,3>::Zero(0,3))
    /* init */,crystalEigenDistortions(radii_SI.size()? this->parser->readMatrix<double>("crystalEigenDistortions",radii_SI.size(),3*3,true) : Eigen::Matrix<double,Eigen::Dynamic,3>::Zero(0,3))
    /* init */,velocityReductionFactors(radii_SI.size()? this->parser->readArray<double>("velocityReductionFactors",true) : std::vector<double>())
    /* init */,phaseNames(radii_SI.size()? this->parser->readArray<std::string>("phaseNames",true) : std::vector<std::string>())
    /* init */,allowOverlap(radii_SI.size()? this->parser->readScalar<int>("allowOverlap",true) : false)
    /* init */,allowOutside(radii_SI.size()? this->parser->readScalar<int>("allowOutside",true) : false)
    {
        if(radii_SI.size())
        {
//            const std::vector<int> periodicDipoleExitFaceIDs(this->parser->readArray<int>("periodicDipoleExitFaceIDs",true));
//            const Eigen::Matrix<double,Eigen::Dynamic,3> centers(this->parser->readMatrix<double>("centers",radii_SI.size(),3,true));
//            const Eigen::Matrix<double,Eigen::Dynamic,3*3> crystalEigenDistortions(this->parser->readMatrix<double>("crystalEigenDistortions",radii_SI.size(),3*3,true));
//            const std::vector<double> velocityReductionFactors(this->parser->readArray<double>("inclusionVelocityReductionFactors",true));
//            const std::vector<std::string> phaseNames(this->parser->readArray<std::string>("phaseNames",true));

            if(int(radii_SI.size())!=centers.rows())
            {
                throw std::runtime_error("radii_SI.size()="+std::to_string(radii_SI.size())+" NOT EQUAL TO centers.rows()="+std::to_string(centers.rows()));
            }
            if(int(radii_SI.size())!=crystalEigenDistortions.rows())
            {
                throw std::runtime_error("radii_SI.size()="+std::to_string(radii_SI.size())+" NOT EQUAL TO crystalEigenDistortions.rows()="+std::to_string(crystalEigenDistortions.rows()));
            }
            if(radii_SI.size()!=velocityReductionFactors.size())
            {
                throw std::runtime_error("radii_SI.size()="+std::to_string(radii_SI.size())+" NOT EQUAL TO velocityReductionFactors.size()="+std::to_string(velocityReductionFactors.size()));
            }
            if(radii_SI.size()!=phaseNames.size())
            {
                throw std::runtime_error("radii_SI.size()="+std::to_string(radii_SI.size())+" NOT EQUAL TO phaseNames.size()="+std::to_string(phaseNames.size()));
            }
        }
    }
}
#endif
