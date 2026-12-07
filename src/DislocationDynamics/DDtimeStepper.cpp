#include <Utilities/Profiling.h>
/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_DDtimeStepper_cpp_
#define model_DDtimeStepper_cpp_

#include <limits>
#include <DDtimeStepper.h>

#include <DislocationNetwork.h>

namespace model
{

    template <int dim>
    DDtimeStepper<dim>::DDtimeStepper(const DislocationNetwork<dim>& DN_in):
    /* init */ DN(DN_in)
    /* init */,timeSteppingMethod(TextFileParser(DN.ddBase.simulationParameters.traitsIO.inputFilesFolder+"/DD.txt").readString("timeSteppingMethod", true))
    /* init */,dxMax(TextFileParser(DN.ddBase.simulationParameters.traitsIO.inputFilesFolder+"/DD.txt").readScalar<double>("dxMax", true))
    {
        if (dxMax < std::numeric_limits<float>::epsilon())
        {
            throw std::runtime_error("dxMax must be > std::numeric_limits<float>::epsilon().");
        }
    }

    template <int dim>
    double DDtimeStepper<dim>::getDt(const double& vRef, const double& vFactor) const
    {
        if(timeSteppingMethod=="fixed" || timeSteppingMethod=="Fixed" || timeSteppingMethod=="FIXED")
        {
            return DN.ddBase.simulationParameters.dtMax;
        }
        else if(timeSteppingMethod=="adaptive" || timeSteppingMethod=="Adaptive" || timeSteppingMethod=="ADAPTIVE")
        {
            double vmax = 0.0;
            long int vmaxID=-1;
            for (const auto &nodeIter : DN.networkNodes())
            {
                if(  !nodeIter.second.lock()->isBoundaryNode()
                   && nodeIter.second.lock()->glidePlanes().size()==1)
                {
                    const double vNorm(nodeIter.second.lock()->get_V().stableNorm());
                    if(!std::isfinite(vNorm))
                    {
                        throw std::runtime_error("Nonfinite velocity at timestep-controlling node "+
                            std::to_string(nodeIter.second.lock()->sID));
                    }
                    if (vNorm > vmax)
                    {
                        vmax = vNorm;
                        vmaxID=nodeIter.second.lock()->sID;
                    }
                }
            }
//            const double vRef(1.0);
            // Keep the velocity in double precision: narrowing a finite climb rate
            // to float can overflow and turn a positive timestep into zero.
            const double vEff(vmax+vRef*std::exp(-vmax/(vRef*vFactor)));
            if(profilingEnabled())
            {
                std::cout<<" (vMax="<<vmax<<", vMaxID="<<vmaxID<<", vRef="<<vRef<<", vEff="<<vEff<<")"<<std::flush;
            }
            return std::min(dxMax / vEff,DN.ddBase.simulationParameters.dtMax);
        }
        else
        {
            throw std::runtime_error("Unkonwn timeSteppingMethod "+timeSteppingMethod);
            return 0.0;
        }
    }

template struct DDtimeStepper<3>;

} // end namespace
#endif

