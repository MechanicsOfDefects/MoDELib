/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_InclusionMicrostructure_cpp_
#define model_InclusionMicrostructure_cpp_

#include <InclusionMicrostructure.h>
#include <InclusionMicrostructure/EllipsoidalInclusion.h>
#include <limits>
#include <mutex>

namespace model
{
    template<int dim>
    InclusionMicrostructure<dim>::InclusionMicrostructure(MicrostructureContainerType& mc) :
    /* init */ MicrostructureBase<dim>("InclusionMicrostructure",mc)
    /* init */,InclusionMicrostructureBase<dim>(this->microstructures.ddBase)
    {
    }

    template<int dim>
    void InclusionMicrostructure<dim>::initializeConfiguration(const DefectiveCrystalConfigIO<dim>& configIO,const std::ofstream& f_file,const std::ofstream& F_labels)
    {
        this->lastUpdateTime=this->ddBase.simulationParameters.totalTime;
        
        {
            std::unique_lock<std::shared_mutex> lock(inclusionStressMutex);
            inclusionStressEvaluator.reset();
        }

        // IDs are shared across inclusion shapes. Reject collisions before loading.
        std::set<size_t> inclusionIDs;
        const auto checkIDs=[&](const auto& inclusions)
        {
            for(const auto& inclusion : inclusions)
            {
                if(inclusion.inclusionID==std::numeric_limits<size_t>::max())
                {
                    throw std::runtime_error("Inclusion ID leaves no room for the next ID.");
                }
                if(!inclusionIDs.insert(inclusion.inclusionID).second)
                {
                    throw std::runtime_error("Duplicate inclusionID in configuration.");
                }
            }
        };
        checkIDs(configIO.sphericalInclusions());
        checkIDs(configIO.ellipsoidalInclusions());
        checkIDs(configIO.polyhedronInclusions());

        // Restore saved IDs even when shapes are interleaved or a configuration is reloaded.
        this->eshelbyInclusions().clear();
        this->polyhedronInclusionNodes().clear();
        for(const auto& inclusion : configIO.sphericalInclusions())
        {
            //        std::cout<<"Creating spherical inclusion "<<inclusion.inclusionID<<std::endl;
            const std::pair<bool,const Simplex<dim,dim>*> searchPair(this->ddBase.mesh.search(inclusion.C));
            if(searchPair.first)
            {
                
                const auto& grain(this->ddBase.poly.grain(searchPair.second->region->regionID));
                if(inclusion.phaseID>=0)
                {
                    const auto secondPhase(grain->secondPhasePtr(inclusion.phaseID));
                    EshelbyInclusionBase<dim>::force_count(inclusion.inclusionID);
                    std::shared_ptr<EshelbyInclusionBase<dim>> iptr(new SphericalInclusion<dim>(inclusion.C,inclusion.a,inclusion.eT,this->ddBase.poly.nu,this->ddBase.poly.mu,inclusion.mobilityReduction,inclusion.phaseID,secondPhase));
                    this->eshelbyInclusions().emplace(inclusion.inclusionID,iptr);
                }
                else
                {
                    throw std::runtime_error("phaseID does not exist in grain.");
                }
            }
        }
        
        for(const auto& inclusion : configIO.ellipsoidalInclusions())
        {
            const auto searchPair(this->ddBase.mesh.search(inclusion.C));
            if(searchPair.first)
            {
                const auto& grain(this->ddBase.poly.grain(searchPair.second->region->regionID));
                if(inclusion.phaseID<0)
                {
                    throw std::runtime_error("Ellipsoidal inclusion phaseID does not exist in grain.");
                }
                const auto phase=grain->secondPhasePtr(inclusion.phaseID);
                EshelbyInclusionBase<dim>::force_count(inclusion.inclusionID);
                auto iptr=std::make_shared<EllipsoidalInclusion<dim>>(
                    inclusion.C,inclusion.axes,inclusion.eT,this->ddBase.poly.nu,
                    this->ddBase.poly.mu,inclusion.mobilityReduction,inclusion.phaseID,phase);
                this->eshelbyInclusions().emplace(inclusion.inclusionID,iptr);
            }
        }

        for(const auto& piNode : configIO.polyhedronInclusionNodes())
        {
            this->polyhedronInclusionNodes().emplace(piNode.nodeID,piNode);
        }
        
        std::map<size_t,std::map<size_t,std::vector<size_t>>> faceMap;
        for(const auto& edge : configIO.polyhedronInclusionEdges())
        {
            const size_t& iID(edge.inclusionID);
            const size_t& fID(edge.faceID);
            const size_t& sourceID(edge.sourceID);
            faceMap[iID][fID].push_back(sourceID);
        }
        
        
        for(const auto& inclusion : configIO.polyhedronInclusions())
        {
            //        std::cout<<"Creating polyhedron inclusion "<<inclusion.inclusionID<<std::endl;
            
            const auto faceIter(faceMap.find(inclusion.inclusionID));
            if(faceIter!=faceMap.end())
            {
                const auto& faces(faceIter->second);
                //            std::cout<<"    #faces= "<<faces.size()<<std::endl;
                std::set<const PolyhedronInclusionNodeIO<dim>*> uniquePolyNodes;
                for(const auto& pair : faces)
                {
                    for(const auto& nodeID : pair.second)
                    {
                        uniquePolyNodes.emplace(&this->polyhedronInclusionNodes().at(nodeID));
                    }
                }
                //            std::cout<<"    #nodes= "<<uniquePolyNodes.size()<<std::endl;
                if(uniquePolyNodes.size()>=dim+1)
                {
                    // Find grain
                    std::set<size_t> grainIDs;
                    for(const auto& nodePtr : uniquePolyNodes)
                    {
                        const std::pair<bool,const Simplex<dim,dim>*> searchPair(this->ddBase.mesh.search(nodePtr->P));
                        if(searchPair.first)
                        {
                            grainIDs.insert(searchPair.second->region->regionID);
                        }
                        else
                        {
                            throw std::runtime_error("inclusion node outside mesh");
                        }
                    }
                    
                    // Add inclusion
                    if(grainIDs.size()==1)
                    {
                        const auto& grain(this->ddBase.poly.grain(*grainIDs.begin()));
                        if(inclusion.phaseID>=0)
                        {
                            const auto secondPhase(grain->secondPhasePtr(inclusion.phaseID));
                            EshelbyInclusionBase<dim>::force_count(inclusion.inclusionID);
                            std::shared_ptr<EshelbyInclusionBase<dim>> iptr(new PolyhedronInclusion<dim>(this->polyhedronInclusionNodes(),faces,inclusion.eT,this->ddBase.poly.nu,this->ddBase.poly.mu,inclusion.mobilityReduction,inclusion.phaseID,secondPhase));
                            this->eshelbyInclusions().emplace(inclusion.inclusionID,iptr);
                        }
                        else
                        {
                            throw std::runtime_error("phaseID does not exist in grain.");
                        }
                    }
                    else
                    {
                        throw std::runtime_error("inclusion across grain boundaries");
                    }
                }
                else
                {
                    throw std::runtime_error("inclusion does not have enough nodes");
                }
            }
            else
            {
                throw std::runtime_error("inclusionID not found in faceMap");
            }
        }
        if(!inclusionIDs.empty())
        {
            EshelbyInclusionBase<dim>::force_count(*inclusionIDs.rbegin()+1);
        }
    }

    template<int dim>
    void InclusionMicrostructure<dim>::solve()
    {
        registerStressTargets({}); // Validate immutable source snapshots without preparing unused fields.
    }


    template<int dim>
    void InclusionMicrostructure<dim>::updateConfiguration()
    {
        registerStressTargets({});
        this->lastUpdateTime=this->ddBase.simulationParameters.totalTime;
    }

    template<int dim>
    double InclusionMicrostructure<dim>::getDt() const
    {
        return this->ddBase.simulationParameters.dtMax;
    }

    template<int dim>
    void InclusionMicrostructure<dim>::output(DefectiveCrystalConfigIO<dim>& configIO,DefectiveCrystalAuxIO<dim>& auxIO,std::ofstream& f_file,std::ofstream& F_labels) const
    {
        for(const auto& node : this->polyhedronInclusionNodes())
        {
            configIO.polyhedronInclusionNodes().emplace_back(node.second);
        }
        
        // Store Eshelby Inclusions
        for(const auto& ei : this->eshelbyInclusions())
        {
            
            auto* sphericalDerived = dynamic_cast<SphericalInclusion<dim>*>(ei.second.get());
            if (sphericalDerived)
            {
                configIO.sphericalInclusions().emplace_back(*sphericalDerived);
            }
            
            auto* ellipsoidalDerived = dynamic_cast<EllipsoidalInclusion<dim>*>(ei.second.get());
            if(ellipsoidalDerived)
            {
                configIO.ellipsoidalInclusions().emplace_back(*ellipsoidalDerived);
            }

            auto* polyhedronDerived = dynamic_cast<PolyhedronInclusion<dim>*>(ei.second.get());
            if (polyhedronDerived)
            {
                configIO.polyhedronInclusions().emplace_back(*polyhedronDerived);
                for(const auto& face : polyhedronDerived->faces)
                {
                    for(size_t k=0;k<face.second.size();++k)
                    {
                        const size_t k1(k<face.second.size()-1? k+1 : 0);
                        configIO.polyhedronInclusionEdges().emplace_back(polyhedronDerived->sID,face.first,face.second[k].first,face.second[k1].first);
                    }
                }
            }
        }
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::VectorDim InclusionMicrostructure<dim>::inelasticDisplacementRate(const VectorDim& x, const NodeType* const node, const ElementType* const ele,const SimplexDim* const guess) const
    {
        return VectorDim::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::MatrixDim InclusionMicrostructure<dim>::averagePlasticDistortion() const
    {
        return MatrixDim::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::MatrixDim InclusionMicrostructure<dim>::averagePlasticDistortionRate() const
    {
        return MatrixDim::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::VectorDim InclusionMicrostructure<dim>::displacement(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const
    {
        return VectorDim::Zero();
    }

    template<int dim>
    void InclusionMicrostructure<dim>::registerStressTargets(const std::vector<VectorDim>& points) const
    {
        const auto context=this->ddBase.fmmContext;
        if(!context->usesFMM()) { return; }
        std::unique_lock<std::shared_mutex> lock(inclusionStressMutex);
        InclusionStressEvaluator::Sources sources;
        for(const auto& item:this->eshelbyInclusions()) { sources.push_back(item.second); }
        if(inclusionStressEvaluator && !inclusionStressEvaluator->matches(*context->boxTree,sources))
        { inclusionStressEvaluator.reset(); }
        if(sources.empty() || (points.empty() && !inclusionStressEvaluator)) { return; }
        if(!inclusionStressEvaluator)
        {
            inclusionStressEvaluator=std::make_unique<InclusionStressEvaluator>(context->manager,context->boxTree,
                sources,context->interpolationOrder,context->translationCacheBytes,context->m2lUseSVD,context->m2lSVDTolerance,this->ddBase.periodicLatticeBasis);
        }
        inclusionStressEvaluator->registerTargets(points);
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::MatrixDim InclusionMicrostructure<dim>::stress(const VectorDim& x,const NodeType* const,const ElementType* const,const SimplexDim* const) const
    {
        if(this->ddBase.fmmContext->usesFMM() && !this->eshelbyInclusions().empty())
        {
            {
                std::shared_lock<std::shared_mutex> lock(inclusionStressMutex);
                if(inclusionStressEvaluator && inclusionStressEvaluator->hasTarget(x))
                { return inclusionStressEvaluator->stressAt(x); }
            }
            registerStressTargets({x});
            std::shared_lock<std::shared_mutex> lock(inclusionStressMutex);
            return inclusionStressEvaluator->stressAt(x);
        }
        MatrixDim temp(MatrixDim::Zero());
        for(const auto& inclusion : this->eshelbyInclusions() )
        {
            for(const auto& shift : this->ddBase.periodicShifts)
            {
                temp+=inclusion.second->stress(x+shift);
            }
        }
        return temp;
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::MobileClusterFluxType InclusionMicrostructure<dim>::mobileClusterFlux(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const
    {
        return MobileClusterFluxType::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::VectorMSize InclusionMicrostructure<dim>::mobileConcentration(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const
    {
        return VectorMSize::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::VectorISize InclusionMicrostructure<dim>::immobileClusters(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const
    {
        return VectorISize::Zero();
    }

    template<int dim>
    typename InclusionMicrostructure<dim>::MatrixDim InclusionMicrostructure<dim>::averageStress() const
    {
        return MatrixDim::Zero();
    }

    template struct InclusionMicrostructure<3>;
}
#endif
