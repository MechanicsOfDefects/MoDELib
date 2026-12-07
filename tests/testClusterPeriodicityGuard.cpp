#include "ClusterPeriodicFixture.h"
#include <DislocationDynamics/GrainDiffusionPeriodicity.h>
void singleGrainGuard(const fs::path& root,int rank)
{
    const auto folder=fixture(root,rank,0,false);
    {
        DefectiveCrystalBase<3> base(folder.string());
        const auto bases=grainDiffusionPeriodicBases(base);
        require(bases.at(1).cols()==rank,"Single-grain diffusion periodic rank mismatch");
        MicrostructureContainer<3> container(base);
        bool rejected=false;
        try
        {
            ClusterDynamics<3> physics(container);
        }
        catch(const std::runtime_error& error)
        {
            if(std::string(error.what()).find("fully periodic single-grain")==std::string::npos)
            {
                throw;
            }
            rejected=true;
        }
        require(rejected==(rank==3),"ClusterDynamics single-grain periodicity guard mismatch");
    }
    fs::remove_all(folder);
}
int main(int argc,char** argv)
{
    try
    {
        require(argc==2,"Expected repository path");
        for(int rank=0;rank<=3;++rank)
        {
            singleGrainGuard(argv[1],rank);
        }
        const auto folder=fixture(argv[1],3,0,false,"bicrystal_48.msh");
        {
            DefectiveCrystalBase<3> base(folder.string());
            require(base.periodicLatticeBasis.cols()==3 && base.poly.grains.size()==2,"Expected fully periodic bicrystal");
            MicrostructureContainer<3> container(base);
            ClusterDynamics<3> physics(container);
            const auto bases=grainDiffusionPeriodicBases(base);
            for(const auto& grain:bases)
            {
                require(grain.second.cols()==2,"Bicrystal GB must break one diffusion periodic direction");
            }
        }
        fs::remove_all(folder);
        std::cout<<"PASS: ClusterDynamics periodicity guard\n";
    }
    catch(const std::exception& error)
    {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
