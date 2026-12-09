/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 7, the meshes (sec:S-mesh): reads a crystal mesh through SimplicialMesh and GmshReader, makes the quadratic
// space by LagrangeElement<3,2> and classifies the face sets (SRCDMeshes.h).
//
//     SRCDMeshes MESH.msh OUTER OUT_PREFIX      (OUTER: absorbing, reflecting or periodic)
//
// prints the counts on standard output (lines "name value", ending "end") and writes OUT_PREFIX.vertices (the vertices
// read, by increasing ID: the ID as a little-endian uint64 and the three coordinates as float64) and
// OUT_PREFIX.faces (one line per triangle: the set's name and its three vertex IDs, increasing).

#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>

#include <SRCDMeshes.h>

using namespace model;

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDMeshes MESH.msh absorbing|reflecting|periodic OUT_PREFIX"<<std::endl;
        return 2;
    }
    try
    {
        std::streambuf* const console(std::cout.rdbuf());
        std::ofstream quiet(std::string(argv[3])+".log");
        std::cout.rdbuf(quiet.rdbuf());                     // MoDELib's own messages go to the log
        const SRCDMesh m(argv[1],srcdOuterFaces(argv[2]));
        std::cout.rdbuf(console);

        std::cout<<"vertices "<<m.vertices.size()<<"\n";
        std::cout<<"tetrahedra "<<m.tetrahedra()<<"\n";
        std::cout<<"regions "<<m.regions.size()<<"\n";
        std::cout<<"nodes_quadratic "<<m.quadraticNodes()<<"\n";
        for(const auto& set : m.faces) std::cout<<"faces "<<set.first<<" "<<set.second.size()<<"\n";
        std::cout<<"absorbing_nodes "<<m.absorbingNodes()<<"\n";
        std::cout<<"free_nodes "<<m.freeNodes()<<"\n";
        if(m.outer==SRCDOuterFaces::periodic) std::cout<<"periodic_classes "<<m.periodicClasses()<<"\n";

        std::ofstream vertices(std::string(argv[3])+".vertices",std::ios::binary);
        for(const auto& v : m.vertices)
        {
            const std::uint64_t id(v.first);
            vertices.write(reinterpret_cast<const char*>(&id),sizeof(id));
            for(int k=0;k<3;++k)
            {
                const double x(v.second(k));
                vertices.write(reinterpret_cast<const char*>(&x),sizeof(x));
            }
        }
        std::ofstream faces(std::string(argv[3])+".faces");
        for(const auto& set : m.faces)
        {
            for(const auto& t : set.second) faces<<set.first<<" "<<t[0]<<" "<<t[1]<<" "<<t[2]<<"\n";
        }
        std::cout<<"end"<<std::endl;
    }
    catch(const std::exception& e)
    {
        std::cout<<"failed "<<e.what()<<std::endl;
        return 1;
    }
    return 0;
}
