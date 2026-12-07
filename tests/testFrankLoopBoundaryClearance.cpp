#include "ClusterPeriodicFixture.h"
#include <FrankLoopsDensitySpecification.h>

int main(int argc,char** argv)
{
    try
    {
        require(argc==2,"Expected repository root");
        const fs::path root(argv[1]);
        for(int rank:{0,1,3})
        {
            const auto folder=fixture(root,rank,0,false);
            fs::copy_file(root/"Library/DislocationDynamics/DD.txt",folder/"inputFiles/DD.txt");
            auto dc=read(folder/"inputFiles/DefectiveCrystal.txt");
            parameter(dc,"physics","DislocationDynamics");
            std::ofstream(folder/"inputFiles/DefectiveCrystal.txt")<<dc;
            DefectiveCrystalBase<3> base(folder.string());
            MicrostructureGenerator generator(base);
            auto input=read(root/"Library/Microstructures/frankLoopsDensity.txt");
            parameter(input,"boundaryDistanceFactor","2");
            parameter(input,"avoidOverlappingLoops","0");
            std::ofstream(folder/"inputFiles/loops.txt")<<input;
            FrankLoopsDensitySpecification spec((folder/"inputFiles/loops.txt").string());
            require(spec.boundaryDistanceFactor==2.0,"Failed to read clearance factor");
            spec.targetDensity=1.0; // One loop exceeds this small positive density.
            spec.numberOfSides=12;
            spec.radiusDistributionMean=5.0*base.poly.b_SI;
            spec.radiusDistributionStd=0.0;
            spec.boundaryDistanceFactor=2.0;
            spec.maxPlacementAttempts=1000;
            for(int i=0;i<10;++i)
            {
                generator.addFrankLoopsDensity(spec);
            }
            require(generator.frankLoopSpheres.spheres.size()==10,"Expected ten accepted loops");
            for(const auto& sphere:generator.frankLoopSpheres.spheres)
            {
                for(const auto& entry:base.poly.grain(1)->region.faces())
                {
                    const auto& face=*entry.second;
                    if(face.periodicFacePair.second && face.regionIDs==face.periodicFacePair.second->regionIDs)
                    {
                        continue;
                    }
                    require(face.outNormal(1).dot(face.center()-sphere.center)>=2.0*sphere.radius,
                            "Accepted loop violates center clearance");
                }
            }
            spec.boundaryDistanceFactor=1.e6;
            spec.maxPlacementAttempts=3;
            bool rejected=false;
            if(rank==3)
            {
                // No physical boundary in a fully periodic single crystal:
                // even an enormous clearance must not exclude any center.
                generator.addFrankLoopsDensity(spec);
                require(generator.frankLoopSpheres.spheres.size()==11,"Periodic faces incorrectly reject placement");
            }
            else
            {
                try { generator.addFrankLoopsDensity(spec); }
                catch(const std::runtime_error& error)
                { rejected=std::string(error.what()).find("maxPlacementAttempts")!=std::string::npos; }
                require(rejected,"Impossible physical clearance must exhaust attempts even without overlap exclusion");
                require(generator.frankLoopSpheres.spheres.size()==10,"Rejected candidate changed loop registry");
            }
            const auto previousCount=generator.frankLoopSpheres.spheres.size();
            spec.boundaryDistanceFactor=0;
            generator.addFrankLoopsDensity(spec);
            require(generator.frankLoopSpheres.spheres.size()==previousCount+1,"Zero factor must allow legacy placement");
            spec.boundaryDistanceFactor=std::numeric_limits<double>::quiet_NaN();
            rejected=false;
            try { generator.addFrankLoopsDensity(spec); }
            catch(const std::invalid_argument&) { rejected=true; }
            require(rejected,"Nonfinite factor must be rejected");
            fs::remove_all(folder);
        }
        std::cout<<"PASS Frank-loop boundary clearance and bounded rejection\n";
    }
    catch(const std::exception& error)
    {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
