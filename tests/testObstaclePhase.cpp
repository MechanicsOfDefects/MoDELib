#include <SecondPhase.h>
#include <SingleCrystalBase.h>
#include <filesystem>
#include <fstream>
#include <limits>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
int main(int argc,char** argv)
{
    using Phase=model::SecondPhase<3>;
    Phase::PlaneNormalContainerType planes;
    const Phase obstacle("obstacle",{},planes,0.1);
    auto check=[](bool ok) { if(!ok) { throw std::runtime_error("Obstacle energy regression"); } };
    const Eigen::Vector3d zero=Eigen::Vector3d::Zero();
    const Eigen::Vector3d full(1,0,0),partial(.1,.2,0);
    check(obstacle.misfitEnergy(zero,nullptr)==0.0);
    check(obstacle.misfitEnergy(full,nullptr)==0.1);
    check(obstacle.misfitEnergy(-full,nullptr)==0.1);
    check(obstacle.misfitEnergy(partial,nullptr)==0.1);
    check(obstacle.misfitEnergy(full-full,nullptr)==0.0);
    check(-(obstacle.misfitEnergy(full,nullptr)-obstacle.misfitEnergy(zero,nullptr))==-0.1);
    for(double invalid : {0.0,-0.1,std::numeric_limits<double>::infinity()})
    {
        bool rejected=false;
        try { const Phase bad("invalid",{},planes,invalid); }
        catch(const std::invalid_argument&) { rejected=true; }
        check(rejected);
    }
    check(argc==2);
    const std::filesystem::path root(argv[1]);
    for(const std::string materialName : {"W", "Ni", "Co", "AlMg15", "Al"})
    {
        const model::PolycrystallineMaterialBase material((root/"Library/Materials"/(materialName+".txt")).string(),300.0);
        const model::SingleCrystalBase<3> grain1(material,Eigen::Matrix3d::Identity());
        const model::SingleCrystalBase<3> grain2(material,Eigen::Matrix3d::Identity());
        for(const auto* grain : {&grain1,&grain2})
        {
            check(grain->secondPhase(0).name=="incoherent");
            check(grain->phaseID("incoherent")==0);
            check(grain->phaseID("  incoherent  ")==0);
            check(grain->phaseID("\"incoherent\"")==0);
            for(const std::string bad : {"0", "unknown", "Incoherent"})
            {
                bool rejected=false;
                try { grain->phaseID(bad); }
                catch(const std::invalid_argument&) { rejected=true; }
                check(rejected);
            }
            check(grain->secondPhase(0).misfitEnergy(full,nullptr)==1.0);
            check(grain->secondPhases().size()==1);
            const std::map<std::string,size_t> expected{{"chi",1},{"sigma",2},{"L12",1}};
            const std::vector<std::string> names=materialName=="W" ? std::vector<std::string>{"sigma","chi"} : materialName=="Al" ? std::vector<std::string>{} : std::vector<std::string>{"L12"};
            for(const auto& name : names)
            {
                const auto id=expected.at(name);
                const auto first=grain->secondPhasePtr(id);
                check(first==grain->secondPhasePtr(id));
                check(grain->secondPhase(id).name==name);
                check(grain->phaseID(name)==id);

            }
        }
    }
    const auto tmp=std::filesystem::temp_directory_path()/("obstacle-phase-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".txt");
    std::ifstream original(root/"Library/Materials/Al.txt");
    std::string input,line;
    while(std::getline(original,line))
    {
        if(line.find("gammaObstacle")==std::string::npos)
        {
            input+=line+"\n";
        }
    }
    for(const std::string value : {"", "0.125", "0", "-0.5", "nan", "1 2"})
    {
        {
            std::ofstream file(tmp);
            file<<input;
            if(!value.empty())
            {
                file<<"gammaObstacle="<<value<<";\n";
            }
        }
        bool rejected=false;
        try
        {
            const model::PolycrystallineMaterialBase material(tmp.string(),300.0);
            const model::SingleCrystalBase<3> grain(material,Eigen::Matrix3d::Identity());
            check(grain.secondPhase(0).misfitEnergy(full,nullptr)==(value.empty()?1.0:0.125));
        }
        catch(const std::runtime_error&)
        {
            rejected=true;
        }
        check(rejected==(!value.empty() && value!="0.125"));
    }
    // A material can omit all data for phases that are never requested.
    std::ifstream tungsten(root/"Library/Materials/W.txt");
    std::string tungstenInput;
    bool skipping=false;
    while(std::getline(tungsten,line))
    {
        if(line.rfind("sigma",0)==0)
        {
            skipping=true;
        }
        if(!skipping)
        {
            tungstenInput+=line+"\n";
        }
        if(skipping && line.find(';')!=std::string::npos)
        {
            skipping=false;
        }
    }
    { std::ofstream file(tmp); file<<tungstenInput; }
    const model::PolycrystallineMaterialBase incomplete(tmp.string(),300.0);
    const model::SingleCrystalBase<3> lazy(incomplete,Eigen::Matrix3d::Identity());
    check(lazy.secondPhases().size()==1);
    check(lazy.phaseID("chi")==1);
    check(lazy.secondPhases().size()==2);
    for(int retry=0;retry<2;++retry)
    {
        bool rejected=false;
        try { lazy.secondPhasePtr(2); }
        catch(const std::runtime_error& error)
        {
            const std::string message(error.what());
            rejected=message.find("sigma")!=std::string::npos && message.find(tmp.string())!=std::string::npos;
        }
        check(rejected);
        check(lazy.secondPhases().count(2)==0);
    }
    // Valid numeric saved IDs build independently of creation order in each grain.
    const model::PolycrystallineMaterialBase w((root/"Library/Materials/W.txt").string(),300.0);
    const model::SingleCrystalBase<3> wg(w,Eigen::Matrix3d::Identity());
    check(wg.secondPhases().size()==1);
    check(wg.secondPhasePtr(2)->name=="sigma");
    check(wg.secondPhases().count(1)==0);
    check(wg.phaseID("chi")==1);
    std::filesystem::remove(tmp);
    std::cout<<"Obstacle phase energy tests passed\n";
}
