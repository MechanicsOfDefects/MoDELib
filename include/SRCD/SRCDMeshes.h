/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDMeshes_H_
#define model_SRCDMeshes_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Dense>

#include <SimplicialMesh.h>
#include <FiniteElement.h>
#include <LagrangeElement.h>

namespace model
{
    /*! The face sets of a crystal mesh (the manuscript's sec:S-mesh and eq:bc): every triangle of the mesh that bounds a
     *  region is in exactly one set.
     *  - grain_boundary: shared by the tetrahedra of two regions (grains), always absorbing (eq:bc);
     *  - x_min ... z_max: an outer triangle whose three vertices lie on that plane of the mesh's bounding box;
     *  - outer: any other outer triangle (an outer face of a whole grain, or a face of a crystal that is no box).
     *  The outer faces are absorbing, reflecting or periodic (SRCDOuterFaces); the box's faces pair by translation
     *  when periodic (SimplicialMesh::identifyParallelFaces, FiniteElement's periodic representatives).
     */
    enum class SRCDOuterFaces { absorbing, reflecting, periodic };

    inline SRCDOuterFaces srcdOuterFaces(const std::string& name)
    {
        if(name=="absorbing") return SRCDOuterFaces::absorbing;
        if(name=="reflecting") return SRCDOuterFaces::reflecting;
        if(name=="periodic") return SRCDOuterFaces::periodic;
        throw std::invalid_argument("outer faces are absorbing, reflecting or periodic, not "+name);
    }

    struct SRCDMesh
    {
        typedef SimplicialMesh<3> MeshType;
        typedef FiniteElement<LagrangeElement<3,2>> SpaceType;
        typedef std::array<size_t,3> TriangleType;

        static constexpr const char* setNames[8]={"grain_boundary","outer","x_min","x_max","y_min","y_max","z_min","z_max"};

        std::shared_ptr<MeshType> mesh;
        std::shared_ptr<SpaceType> space;               // the quadratic (ten-node) space, LagrangeElement<3,2>
        std::map<std::string,std::vector<TriangleType>> faces; // vertex IDs, increasing, in each triangle
        std::map<size_t,Eigen::Vector3d> vertices;      // by the file's vertex ID
        std::set<size_t> regions;
        SRCDOuterFaces outer;

        SRCDMesh(const std::string& fileName,const SRCDOuterFaces& outerFaces) :
        /* init */ outer(outerFaces)
        {
            // The box's faces are paired by translation only when they are periodic (an empty set pairs none).
            mesh=std::make_shared<MeshType>(fileName,Eigen::Matrix3d::Identity(),Eigen::Vector3d::Zero(),
                                            outer==SRCDOuterFaces::periodic ? std::set<int>{-1} : std::set<int>{});
            for(const auto& vertex : mesh->template simplexFactory<0>().liveSimplices())
            {
                vertices.emplace(*vertex.first.begin(),vertex.second->P0);
            }
            for(const auto& tet : mesh->simplices())
            {
                regions.insert(tet.second->region->regionID);
            }
            classifyFaces();
            space=std::make_shared<SpaceType>(mesh);
        }

        size_t tetrahedra() const { return mesh->simplices().size(); }
        size_t quadraticNodes() const { return space->nodeSize(); }

        bool absorbing(const std::string& set) const
        {
            return set=="grain_boundary" || outer==SRCDOuterFaces::absorbing;
        }

        /*! The quadratic nodes on the absorbing faces: their vertices and the midpoints of their edges, counted by
         *  topology (each node once).
         */
        size_t absorbingNodes() const
        {
            std::set<size_t> v;
            std::set<std::pair<size_t,size_t>> e;
            for(const auto& set : faces)
            {
                if(!absorbing(set.first)) continue;
                for(const auto& t : set.second)
                {
                    v.insert(t.begin(),t.end());
                    e.emplace(t[0],t[1]); e.emplace(t[0],t[2]); e.emplace(t[1],t[2]);
                }
            }
            return v.size()+e.size();
        }

        /*! The nodes of the march: the quadratic nodes off the absorbing faces (whose concentrations eq:bc fixes). */
        size_t freeNodes() const { return quadraticNodes()-absorbingNodes(); }

        /*! The classes of nodes after the periodic pairing (each pair of images counted once). */
        size_t periodicClasses() const
        {
            std::set<size_t> classes;
            for(size_t n=0;n<space->nodeSize();++n) classes.insert(space->periodicRepresentative(n));
            return classes.size();
        }

    private:

        void classifyFaces()
        {
            Eigen::Vector3d low(Eigen::Vector3d::Constant(std::numeric_limits<double>::max()));
            Eigen::Vector3d high(-low);
            for(const auto& v : vertices)
            {
                low=low.cwiseMin(v.second);
                high=high.cwiseMax(v.second);
            }
            const double tolerance(1.0e-9*(high-low).maxCoeff());
            for(const auto& name : setNames) faces[name];
            for(const auto& face : mesh->template simplexFactory<2>().liveSimplices())
            {
                const auto parents(face.second->parents());
                TriangleType t;
                std::copy(face.first.begin(),face.first.end(),t.begin());
                if(parents.size()==2)
                {
                    if(parents.begin()->second->region->regionID!=parents.rbegin()->second->region->regionID)
                    {
                        faces["grain_boundary"].push_back(t);
                    }
                    continue;
                }
                if(parents.size()!=1) throw std::runtime_error("a triangle of the mesh has no tetrahedron");
                std::string set("outer");
                for(int axis=0;axis<3 && set=="outer";++axis)
                {
                    for(const auto& side : {std::make_pair(std::string("_min"),low(axis)),std::make_pair(std::string("_max"),high(axis))})
                    {
                        bool on(true);
                        for(const auto& id : t) on=on && std::abs(vertices.at(id)(axis)-side.second)<=tolerance;
                        if(on)
                        {
                            set=std::string(1,"xyz"[axis])+side.first;
                            break;
                        }
                    }
                }
                faces[set].push_back(t);
            }
        }
    };
}
#endif
