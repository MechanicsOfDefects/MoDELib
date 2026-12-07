/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */


#ifndef model_SecondPhase_cpp_
#define model_SecondPhase_cpp_

#include <limits>
#include <cmath>
#include <stdexcept>
#include <memory>
//#include <LatticePlaneBase.h>
//#include <LatticeVector.h>
//#include <RationalLatticeDirection.h>
#include <SecondPhase.h>
#include <TerminalColors.h>

namespace model
{
    
    template<int dim>
    SecondPhase<dim>::SecondPhase(const std::string& _name,
                                  const std::map<const GlidePlaneBase*,std::shared_ptr<GammaSurface>>& _gsMap,
                                  const PlaneNormalContainerType& planes_in, const double obstacleEnergy) :
    /* init */ name(_name)
    /* init */,gammaObstacle(obstacleEnergy)
    /* init */,gsMap(_gsMap)
    /* init */,planes(planes_in)
    {
        if(!std::isfinite(gammaObstacle) || (gammaObstacle!=-1.0 && gammaObstacle<=0.0))
        {
            throw std::invalid_argument("gammaObstacle must be finite and positive (in units mu*b)");
        }
        std::cout<<greenBoldColor<<"Creating SecondPhase "<<name<<", instance ID= "<<this->sID<<defaultColor<<std::endl;
        
    }

    template<int dim>
    double SecondPhase<dim>::misfitEnergy(const VectorDim& b,const GlidePlaneBase* const gpb) const
    {
        if(gammaObstacle>0.0)
        {
            // Slip vectors are in Burgers units; retain a roundoff tolerance for cancellation.
            const double tol=std::numeric_limits<float>::epsilon();
            return b.squaredNorm()>tol*tol ? gammaObstacle : 0.0;
        }
        const auto gammaIter(gsMap.find(gpb));
        if(gammaIter!=gsMap.end())
        {
            const VectorDim bL(gpb->G2L*b);
            if(std::fabs(bL(2))>std::numeric_limits<float>::epsilon())
            {
                throw std::runtime_error("SLIP VECTOR NOT ON GlidePlaneBase");
            }
            return gammaIter->second->operator()(bL.template segment<2>(0));
        }
        else
        {
            return 0.0;
        }

    }

template<int dim>
double SecondPhase<dim>::misfitEnergy(const VectorDim& b,const size_t& planeID) const
{
    return misfitEnergy(b,planes.at(planeID).get());
}

template<int dim>
std::shared_ptr<GammaSurface> SecondPhase<dim>::gammaSurface(const size_t& planeID) const
{
    if(gammaObstacle>0.0)
    {
        return nullptr; // A nonperiodic barrier has no gamma surface.
    }
    return gsMap.at(planes.at(planeID).get());
}
    
template struct SecondPhase<3>;
}
#endif
