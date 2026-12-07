/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */


#ifndef model_SingleCrystalBase_cpp_
#define model_SingleCrystalBase_cpp_

#include <cmath>
#include <string>
#include <vector>
#include <tuple>
#include <iterator>
#include <sstream>
#include <mutex>
#include <TextFileParser.h>

#include <SingleCrystalBase.h>

namespace model
{
namespace
{
    std::mutex phaseConstructionMutex; // Also protects the legacy global SecondPhase ID counter.
    // Persistent IDs used by saved configurations. Add new entries without renumbering.
    const std::map<std::string,size_t>& inclusionPhaseIDs(const std::string& structure)
    {
        static const std::map<std::string,std::map<std::string,size_t>> registry{
            {"BCC", {{"incoherent",0},{"chi",1},{"sigma",2}}},
            {"FCC", {{"incoherent",0},{"L12",1}}},
            {"HEX", {{"incoherent",0}}},
            {"CubicFluorite", {{"incoherent",0}}}
        };
        const auto found=registry.find(structure);
        if(found==registry.end())
        {
            throw std::invalid_argument("No inclusion phase registry for crystal structure "+structure);
        }
        return found->second;
    }
}


template<int dim>
typename SingleCrystalSelector<dim>::MatrixDim SingleCrystalSelector<dim>::latticeBasis(const PolycrystallineMaterialBase& mat)
{
    if(mat.crystalStructure=="BCC")
    {
        return BCClattice<dim>::getLatticeBasis();
    }
    else if(mat.crystalStructure=="FCC")
    {
        return FCClattice<dim>::getLatticeBasis();
    }
    else if(mat.crystalStructure=="HEX")
    {
        return HEXlattice<dim>::getLatticeBasis();
    }
    else if(mat.crystalStructure=="CubicFluorite")
    {
        return CubicFluoriteCrystal<dim>::getLatticeBasis();
    }
    else
    {
        throw std::runtime_error("SingleCrystalSelector::latticeBasis: unknown crystal structure "+mat.crystalStructure);
        return MatrixDim::Identity();
    }
}

template<int dim>
typename SingleCrystalSelector<dim>::PlaneNormalContainerType SingleCrystalSelector<dim>::planeNormals(const PolycrystallineMaterialBase& mat, const LatticeType& lat)
{
    if(mat.crystalStructure=="BCC")
    {
        return BCClattice<dim>::planeNormals(mat,lat);
    }
    else if(mat.crystalStructure=="FCC")
    {
        return FCClattice<dim>::planeNormals(mat,lat);
    }
    else if(mat.crystalStructure=="HEX")
    {
        return HEXlattice<dim>::planeNormals(mat,lat);
    }
    else if(mat.crystalStructure=="CubicFluorite")
    {
        return CubicFluoriteCrystal<dim>::planeNormals(mat,lat);
    }
    else
    {
        throw std::runtime_error("SingleCrystalSelector::planeNormals: unknown crystal structure "+mat.crystalStructure);
        return PlaneNormalContainerType();
    }
}

template<int dim>
typename SingleCrystalSelector<dim>::SlipSystemContainerType SingleCrystalSelector<dim>::slipSystems(const PolycrystallineMaterialBase& mat, const LatticeType& lat,const PlaneNormalContainerType& pnc)
{
    if(mat.crystalStructure=="BCC")
    {
        return BCClattice<dim>::slipSystems(mat,lat,pnc);
    }
    else if(mat.crystalStructure=="FCC")
    {
        return FCClattice<dim>::slipSystems(mat,lat,pnc);
    }
    else if(mat.crystalStructure=="HEX")
    {
        return HEXlattice<dim>::slipSystems(mat,lat,pnc);
    }
    else if(mat.crystalStructure=="CubicFluorite")
    {
        return CubicFluoriteCrystal<dim>::slipSystems(mat,lat,pnc);
    }
    else
    {
        throw std::runtime_error("SingleCrystalSelector::slipSystems: unknown crystal structure "+mat.crystalStructure);
        return SlipSystemContainerType();
    }
}

template<int dim>
std::shared_ptr<SecondPhase<dim>> SingleCrystalSelector<dim>::createPhase(const PolycrystallineMaterialBase& mat, const LatticeType& lat,const PlaneNormalContainerType& pnc,const std::string& name)
{
    if(name=="incoherent")
    {
        double gammaObstacle=1.0;
        const auto values=TextFileParser(mat.materialFile).readStringVector("gammaObstacle");
        if(!values.empty())
        {
            std::string extra;
            std::istringstream stream(values.front().first);
            if(values.size()!=1 || !(stream>>gammaObstacle) || (stream>>extra) ||
               !std::isfinite(gammaObstacle) || gammaObstacle<=0.0)
            {
                throw std::invalid_argument("gammaObstacle must be a finite positive scalar in units mu*b");
            }
        }
        return std::make_shared<SecondPhase<dim>>(name,std::map<const GlidePlaneBase*,std::shared_ptr<GammaSurface>>{},pnc,gammaObstacle);
    }
    SecondPhaseContainerType phases;
    if(mat.crystalStructure=="BCC")
    {
        phases=BCClattice<dim>::secondPhases(mat,lat,pnc,name);
    }
    else if(mat.crystalStructure=="FCC")
    {
        phases=FCClattice<dim>::secondPhases(mat,lat,pnc,name);
    }
    else
    {
        throw std::invalid_argument("Unknown phase "+name+" for "+mat.crystalStructure);
    }
    if(phases.size()!=1 || phases.begin()->second->name!=name)
    {
        throw std::runtime_error("Phase factory did not construct requested phase "+name);
    }
    return phases.begin()->second;
}

template<int dim>
std::shared_ptr<SecondPhase<dim>> SingleCrystalBase<dim>::secondPhasePtr(const size_t& id) const
{
    std::lock_guard<std::mutex> lock(phaseConstructionMutex);
    const auto cached=phaseCache.find(id);
    if(cached!=phaseCache.end())
    {
        return cached->second;
    }
    const auto& registry=inclusionPhaseIDs(phaseMaterial.crystalStructure);
    for(const auto& entry : registry)
    {
        if(entry.second==id)
        {
            try
            {
                auto phase=SingleCrystalSelector<dim>::createPhase(phaseMaterial,*this,planeNormals(),entry.first);
                phaseCache.emplace(id,phase);
                return phase;
            }
            catch(const std::exception& error)
            {
                throw std::runtime_error("Cannot construct inclusion phase '"+entry.first+"' from "+phaseMaterial.materialFile+": "+error.what());
            }
        }
    }
    throw std::runtime_error("Unknown inclusion phaseID "+std::to_string(id)+" for "+phaseMaterial.crystalStructure);
}

template<int dim>
size_t SingleCrystalBase<dim>::phaseID(const std::string& input) const
{
    const auto first=input.find_first_not_of(" \t\r\n");
    const auto last=input.find_last_not_of(" \t\r\n");
    std::string name=first==std::string::npos ? std::string() : input.substr(first,last-first+1);
    if(name.size()>=2 && name.front()=='"' && name.back()=='"')
    {
        name=name.substr(1,name.size()-2);
    }
    std::string allowed;
    for(const auto& phase : inclusionPhaseIDs(phaseMaterial.crystalStructure))
    {
        if(phase.first==name)
        {
            secondPhasePtr(phase.second);
            return phase.second;
        }
        allowed+=(allowed.empty()?"":", ")+phase.first;
    }
    throw std::invalid_argument("Unknown inclusion phase '"+input+"'; available phases: "+allowed);
}

template<int dim>
SingleCrystalBase<dim>::SingleCrystalBase(const PolycrystallineMaterialBase& material,
                                          const MatrixDim& Q) :
/* init */ LatticeType(SingleCrystalSelector<dim>::latticeBasis(material),Q)
/* init */,PlaneNormalContainerType(SingleCrystalSelector<dim>::planeNormals(material,*this))
/* init */,SlipSystemContainerType(SingleCrystalSelector<dim>::slipSystems(material,*this,planeNormals()))
/* init */,phaseMaterial(material)
{
    secondPhasePtr(0);
}

template<int dim>
const typename SingleCrystalBase<dim>::PlaneNormalContainerType& SingleCrystalBase<dim>::planeNormals() const
{
    return *this;
}

template<int dim>
const typename SingleCrystalBase<dim>::SlipSystemContainerType& SingleCrystalBase<dim>::slipSystems() const
{
    return *this;
}

template<int dim>
typename SingleCrystalBase<dim>::SecondPhaseContainerType SingleCrystalBase<dim>::secondPhases() const
{
    std::lock_guard<std::mutex> lock(phaseConstructionMutex);
    return phaseCache;
}

template<int dim>
const GlidePlaneBase& SingleCrystalBase<dim>:: planeBase(const size_t& planeID) const
{
    return *planeNormals().at(planeID);
}

template<int dim>
const SlipSystem& SingleCrystalBase<dim>:: slipSystem(const size_t& ssID) const
{
    return *slipSystems().at(ssID);
}

template<int dim>
const SecondPhase<dim>& SingleCrystalBase<dim>:: secondPhase(const size_t& spID) const
{
    return *secondPhasePtr(spID);
}

template struct SingleCrystalBase<3>;
template struct SingleCrystalSelector<3>;

}
#endif
