#include <DislocationDynamics/DislocationDynamicsBase.h>
#include <DislocationNetwork.h>
#include <DefectiveCrystal/MicrostructureContainer.h>
#include <DefectiveCrystal/DefectiveCrystalBase.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <chrono>
#include <iostream>
#include <set>

void require(bool condition, const char* message)
{
    if(!condition)
    {
        throw std::runtime_error(message);
    }
}

int main(int argc, char** argv)
{
    try
    {
        require(argc == 2, "Expected repository root");
        const std::filesystem::path root(argv[1]);
        const auto folder = std::filesystem::temp_directory_path() /
            ("periodic-fields-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        const auto input = folder / "inputFiles";
        std::filesystem::create_directories(input);
        std::filesystem::create_directories(folder / "F");
        std::filesystem::copy_file(root / "Library/Materials/W.txt", input / "W.txt");
        const auto meshFile = root / "Library/Meshes/unitCube24.msh";
        std::filesystem::copy_file(meshFile, input / "mesh.msh");
        model::SimplicialMesh<3> mesh(meshFile.string(), Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), {-1});
        std::vector<int> seeds;
        for(int axis = 0; axis < 3; ++axis)
        {
            for(const auto& region : mesh.regions())
            {
                for(const auto& face : region.second->faces())
                {
                    const auto& pair = face.second->periodicFacePair;
                    if(pair.second && pair.first[axis] > 0.9 &&
                       pair.first.normalized().cross(Eigen::Vector3d::Unit(axis)).norm() < 1.e-8)
                    {
                        seeds.push_back(face.first);
                    }
                }
            }
        }
        require(seeds.size() == 3, "Expected three cube periodic directions");

        std::filesystem::copy_file(root / "Library/DislocationDynamics/DD.txt", input / "DD.txt");
        const double length=200.0/std::sqrt(3.0);
        for(int activeAxis : {-1,0,1})
        {
            const bool periodic=activeAxis==0;
            {
                std::ofstream f(input / "DefectiveCrystal.txt");
                f << "physics=DislocationDynamics;\nfmmTreeDepth=0;\nuseFEM=0;\nNsteps=0;\ndtMax=100;\n"
                  << "outputFrequency=1;\noutputBinary=0;\nstartAtTimeStep=0;\nperiodicImageSize=0;\n";
                std::ofstream p(input / "polycrystal.txt");
                p << std::setprecision(17) << "materialFile=W.txt;\nmeshFile=mesh.msh;\nabsoluteTemperature=300;\n"
                  << "C2G1=1 0 0 0 1 0 0 0 1;\nF=" << length << " 0 0 0 " << length << " 0 0 0 " << length
                  << ";\nX0=0 0 0;\nperiodicFaceIDs=";
                if(activeAxis>=0)
                {
                    p << seeds[activeAxis];
                }
                p << ";\n";
            }
            model::DefectiveCrystalBase<3> base(folder.string());
            model::MicrostructureContainer<3> container(base);
            using Network=model::DislocationNetwork<3>;
            using V=Eigen::Vector3d;
            Network network(container);
            require(network.velocityEMAStrength==0.5,"Unexpected Library EMA default");
            const auto grain=base.poly.grain(1);
            const auto plane=base.dislocationDynamics().glidePlaneFactory.getFromKey(model::GlidePlaneKey<3>(V::Zero(),grain->reciprocalLatticeDirection(V::UnitZ())));
            const V burgers=2.0/std::sqrt(3.0)*V::UnitX();
            const auto first=network.loops().create(burgers,plane);
            const auto second=network.loops().create(2.0*burgers,plane);
            // Two oppositely oriented loops share AB. B is beyond the face in
            // loop space, but its network representative is inside the RVE.
            const V a=length*V(0.2,0,0);
            const V b=length*V(0.7,0,0);
            const auto na=network.networkNodes().create(a);
            const auto nb=network.networkNodes().create(length*V(periodic ? -0.3 : 0.49,0,0));
            const auto makeNode=[&](const auto& loop,const auto& net,const V& position)
            {
                return network.loopNodes().create(loop,net,position,loop->periodicGlidePlane->getPatch(V::Zero()),
                    std::make_pair(std::shared_ptr<model::PeriodicPlaneEdge<3>>(),std::shared_ptr<model::PeriodicPlaneEdge<3>>()));
            };
            auto a1=makeNode(first,na,a);
            auto b1=makeNode(first,nb,b);
            auto a2=makeNode(second,na,a);
            auto b2=makeNode(second,nb,b);
            const auto c1=makeNode(first,network.networkNodes().create(length*V(0.1,0.2,0)),length*V(0.1,0.2,0));
            const auto c2=makeNode(second,network.networkNodes().create(length*V(0.1,-0.2,0)),length*V(0.1,-0.2,0));
            network.insertLoop(first,std::vector<std::shared_ptr<Network::LoopNodeType>>{a1,b1,c1});
            network.insertLoop(second,std::vector<std::shared_ptr<Network::LoopNodeType>>{b2,a2,c2});
            na->set_V(V(2,0,3),false);
            require((na->undampedVelocity-V(2,0,0)).norm()<1.e-12,"Raw velocity not projected");
            require((na->get_V()-V(1,0,0)).norm()<1.e-12,"EMA did not use accepted history");
            require(std::abs(network.getDt()-5.0)<1.e-12,"Adaptive dt cancelled EMA damping");
            na->set_V(V(2,0,3),false);
            require((na->get_V()-V(1,0,0)).norm()<1.e-12,"Repeated solves advanced EMA history");
            require(na->vOld.norm()==0,"Unaccepted solve changed history");
            na->acceptVelocityHistory();
            na->set_V(V(-2,0,0),false);
            require((na->get_V()-V(-0.5,0,0)).norm()<1.e-12,"Reversal history not retained");
            require(std::abs(network.getDt()-5.0)<1.e-12,"Reversal damping enlarged timestep");
            na->acceptVelocityHistory();
            na->set_V(V::Zero(),false);
            require(std::abs(na->timestepSpeed()-0.25)<1.e-12,"History motion omitted from timestep bound");
        }
        std::filesystem::remove_all(folder);
        std::cout<<"Velocity EMA projection, accepted history, and adaptive timestep checks passed\n";
        return 0;
    }
    catch(const std::exception& error)
    {
        std::cerr<<error.what()<<std::endl;
        return 1;
    }
}
