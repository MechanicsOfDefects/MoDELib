#include <cfloat>
#include <InclusionMicrostructure/InclusionMicrostructure.h>
#include <InclusionMicrostructure/EllipsoidalInclusion.h>
#include <Kokkos_Core.hpp>
#include <filesystem>
#include <fstream>
#include <chrono>
#include <iostream>
using namespace model;
namespace fs=std::filesystem;
void require(bool ok,const char* text) { if(!ok) { throw std::runtime_error(text); } }
void exercise(const fs::path& root,const std::string& mode,bool periodic)
{
    const auto folder=fs::temp_directory_path()/("inclusion-fmm-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directories(folder/"inputFiles");fs::create_directories(folder/"config");fs::create_directories(folder/"F");
    const auto input=folder/"inputFiles";
    fs::copy_file(root/"Library/Materials/W.txt",input/"W.txt");fs::copy_file(root/"Library/Meshes/unitCube24.msh",input/"mesh.msh");
    {
        std::ofstream dc(input/"DefectiveCrystal.txt");
        dc<<"physics=InclusionMicrostructure;\nuseFEM=0;\nNsteps=0;\ndtMax=1;\noutputFrequency=1;\noutputBinary=0;\nstartAtTimeStep=0;\nperiodicImageSize="<<(periodic?"0 0 0":"")<<";\nmultipoleMode="<<mode<<";\nfmmTreeDepth=4;\nfmmInterpolationOrder=4;\nfmmTranslationCacheMiB=64;\n";
        std::ofstream poly(input/"polycrystal.txt");
        poly<<"materialFile=W.txt;\nmeshFile=mesh.msh;\nabsoluteTemperature=300;\nC2G1=1 0 0 0 1 0 0 0 1;\nF=100 0 0 0 100 0 0 0 100;\nX0=0 0 0;\nperiodicFaceIDs="<<(periodic?"-1":"")<<";\n";
    }
    {
        DefectiveCrystalBase<3> base(folder.string());MicrostructureContainer<3> container(base);InclusionMicrostructure<3> physics(container);
        auto tree=base.fmmContext->boxTree;
        const double scale=tree->minimumFaceSpacing(0);
        const Eigen::Matrix3d e=.01*Eigen::Matrix3d::Identity();
        // Exercise the production phase lookup for every shape, including phase zero.
        {
            DefectiveCrystalConfigIO<3> config(folder.string());
            const Eigen::Vector3d center=tree->physical(Eigen::Vector3d(.5,.5,.5));
            config.sphericalInclusions().emplace_back(101,center,scale*.02,e,1.0,0);
            config.ellipsoidalInclusions().emplace_back(102,center,(scale*Eigen::Vector3d(.02,.03,.04)).asDiagonal(),e,1.0,0);
            config.polyhedronInclusions().emplace_back(103,e,1.0,0);
            for(size_t i=0;i<4;++i)
            {
                Eigen::Vector3d offset=Eigen::Vector3d::Zero();
                if(i>0)
                {
                    offset(i-1)=scale*.02;
                }
                config.polyhedronInclusionNodes().emplace_back(i,center+offset);
            }
            const size_t faces[4][3]={{0,2,1},{0,1,3},{0,3,2},{1,2,3}};
            for(size_t face=0;face<4;++face)
            {
                for(size_t edge=0;edge<3;++edge)
                {
                    config.polyhedronInclusionEdges().emplace_back(103,face,faces[face][edge],faces[face][(edge+1)%3]);
                }
            }
            const std::ofstream unused;
            physics.initializeConfiguration(config,unused,unused);
            require(physics.eshelbyInclusions().size()==3,"Missing phase-zero inclusion shape");
            for(const auto& item : physics.eshelbyInclusions())
            {
                const auto& phase=item.second->secondPhase;
                require(phase && phase->name=="incoherent","Wrong obstacle phase");
                require(phase->misfitEnergy(Eigen::Vector3d::UnitX(),nullptr)==1.0,"Wrong obstacle energy units");
                require(phase->misfitEnergy(Eigen::Vector3d::Zero(),nullptr)==0.0,"Unslipped obstacle has energy");
            }
            // Load a named phase by saved numeric ID, without generator name lookup.
            config.polyhedronInclusions().front().phaseID=2;
            physics.initializeConfiguration(config,unused,unused);
            require(physics.eshelbyInclusions().at(103)->secondPhase->name=="sigma","Saved phase ID did not trigger lazy construction");
            physics.eshelbyInclusions().clear();
        }
        auto source=std::make_shared<EllipsoidalInclusion<3>>(tree->physical(Eigen::Vector3d(.15,.15,.15)),
            (scale*Eigen::Vector3d(.07,.05,.03)).asDiagonal(),e,.3,1.,1.,0,nullptr,1e-10);
        physics.eshelbyInclusions().emplace(source->sID,source);
        const Eigen::Vector3d near=source->C,far=tree->physical(Eigen::Vector3d(.8,.8,.8));
        Eigen::Matrix<double,Eigen::Dynamic,3> points(2,3);points.row(0)=near.transpose();points.row(1)=far.transpose();
        const auto fields=static_cast<const MicrostructureBase<3>&>(physics).stress(points);
        for(int i=0;i<2;++i)
        {
            const auto exact=source->stress(points.row(i).transpose());
            require(periodic || (fields[i]-exact).norm()<1e-3*exact.norm(),"Production stress batch disagrees with direct inclusion");
        }
        require(bool(physics.inclusionStressEvaluator)==(mode!="none"),"Wrong production inclusion path");
        if(physics.inclusionStressEvaluator)
        {
            const auto count=physics.inclusionStressEvaluator->targetBuildCount();physics.registerStressTargets({near,far});
            require(count==physics.inclusionStressEvaluator->targetBuildCount(),"Unchanged production cache rebuilt");
            const auto* cached=physics.inclusionStressEvaluator.get();
            physics.updateConfiguration();require(cached==physics.inclusionStressEvaluator.get(),"Static inclusion rebuilt after timestep");
            source->eT*=1.2;physics.solve();require(!physics.inclusionStressEvaluator,"Changed eigenstrain was not invalidated");
            const auto value=physics.stress(far,nullptr,nullptr,nullptr),exact=source->stress(far);
            require(periodic ? (value-1.2*fields[1]).norm()<1e-9*value.norm() : (value-exact).norm()<1e-3*exact.norm(),"Lazy query failed after strength change");
            require(periodic || (physics.stress(near,nullptr,nullptr,nullptr)-source->stress(near)).norm()<1e-14,"Interior analytical stress changed");
        }
        if(periodic)
        { require((physics.stress(far+base.periodicLatticeBasis.col(0),nullptr,nullptr,nullptr)-physics.stress(far,nullptr,nullptr,nullptr)).norm()<1e-12,"Production inclusion field not periodic"); }
        // Removing all sources must release cached contributions, not leave a ghost field.
        physics.eshelbyInclusions().clear();physics.registerStressTargets({near,far});
        require(physics.stress(far,nullptr,nullptr,nullptr).norm()==0,"Removed inclusion retained stress");
    }
    fs::remove_all(folder);
}
int main(int argc,char** argv)
{
    try
    {
        require(argc==2,"Expected repository root");Kokkos::ScopeGuard runtime;
        exercise(argv[1],"none",false);exercise(argv[1],"FMM",false);exercise(argv[1],"ewaldFMM",false);exercise(argv[1],"FMM",true);
        std::cout<<"PASS: production inclusion routing, batch/single queries, static cache reuse, eigenstrain refresh and true periodic routing\n";
    }
    catch(const std::exception& e) { std::cerr<<e.what()<<std::endl;return 1; }
}
