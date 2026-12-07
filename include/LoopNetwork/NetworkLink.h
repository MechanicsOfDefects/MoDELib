/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_NetworkLink_H_
#define model_NetworkLink_H_

#include <StaticID.h>
#include <set>
#include <CRTP.h>
#include <NetworkBase.h>
#include <LoopLink.h>

#ifndef NDEBUG
#define VerboseNetworkLink(N,x) if(verboseLevel>=N){std::cout<<magentaColor<<x<<defaultColor;}
#else
#define VerboseNetworkLink(N,x)
#endif

namespace model
{
    template<typename Derived>
    class NetworkLink : public StaticID<Derived>
    /*               */,public CRTP<Derived>
    /*               */,public NetworkBase<Derived,std::pair<size_t,size_t>>
    /*               */,private std::set<typename TypeTraits<Derived>::LoopLinkType*>
    {
        
    public:
        
        typedef typename TypeTraits<Derived>::LoopNodeType LoopNodeType;
        typedef typename TypeTraits<Derived>::NetworkNodeType NetworkNodeType;
        typedef typename TypeTraits<Derived>::LoopLinkType LoopLinkType;
        typedef typename TypeTraits<Derived>::LoopType LoopType;
        typedef typename TypeTraits<Derived>::LoopNetworkType LoopNetworkType;
        typedef NetworkBase<Derived,std::pair<size_t,size_t>> NetworkBaseType;
        typedef std::set<LoopLinkType*> LoopLinkContainerType;
        
        const std::shared_ptr<NetworkNodeType> source;
        const std::shared_ptr<NetworkNodeType> sink;
        static int verboseLevel;

        NetworkLink(LoopNetworkType* const loopNetwork,
                    const std::shared_ptr<NetworkNodeType>& nI,
                    const std::shared_ptr<NetworkNodeType>& nJ) :
        /* init */ NetworkBaseType(loopNetwork,&loopNetwork->networkLinks(),getKey(nI,nJ))
        /* init */,source(nI->sID<nJ->sID? nI : nJ)
        /* init */,sink(nI->sID<nJ->sID? nJ : nI)
        {
            VerboseNetworkLink(1,"Constructing NetworkLink "<<tag()<<std::endl);

            if (source==sink)
            {
                throw std::runtime_error(" Source and Sinks are equal for the node "+std::to_string(source->sID));
            }
            source->addToNeighborhood(this->p_derived());
            sink->addToNeighborhood(this->p_derived());
        }
        
        ~NetworkLink()
        {
            VerboseNetworkLink(1,"Destroying NetworkLink "<<tag()<<std::endl);

            if (source!=sink)
            {
                source->removeFromNeighborhood(this->p_derived());
                sink->removeFromNeighborhood(this->p_derived());
            }
        }

        std::set<LoopType *> loops() const
        {
            std::set<LoopType *> temp;
            for (const auto &ll : loopLinks())
            {
                temp.insert(ll->loop.get());
            }
            return temp;
        }

        std::set<size_t> loopIDs() const
        {
            std::set<size_t> temp;
            for (const auto &loopIter : loops())
            {
                temp.insert(loopIter->sID);
            }
            return temp;
        }

        static typename NetworkBaseType::KeyType getKey(const LoopLinkType* const pL)
        {
            return getKey(pL->source->networkNode,pL->sink->networkNode);
        }

        static typename NetworkBaseType::KeyType getKey(const std::shared_ptr<NetworkNodeType>& Ni,
                                                        const std::shared_ptr<NetworkNodeType>& Nj)
        {
            return getKey(Ni->sID,Nj->sID);
        }
        
        static typename NetworkBaseType::KeyType getKey(const size_t& i,
                               const size_t& j)
        {
            return typename NetworkBaseType::KeyType(std::min(i,j),std::max(i,j));
        }
                
        LoopLinkContainerType& loopLinks()
        {
            return *this;
        }
        
        const LoopLinkContainerType& loopLinks() const
        {
            return *this;
        }
                
        void addLoopLink(LoopLinkType* const pL)
        {
            const bool success=loopLinks().insert(pL).second;
            if(!success)
            {
                throw std::runtime_error("Could not insert LoopLink in NetworkLink");
            }
        }
        
        void removeLoopLink(LoopLinkType* const pL)
        {
            const size_t erased=loopLinks().erase(pL);
            if(erased!=1)
            {
                throw std::runtime_error("Could not erase LoopLink from NetworkLink");
            }
        }
        
        std::string tag() const
        {
            return std::to_string(source->sID)+"->"+std::to_string(sink->sID);
        }
        
    };
    
    template<typename Derived>
    int NetworkLink<Derived>::verboseLevel=0;

}
#endif
