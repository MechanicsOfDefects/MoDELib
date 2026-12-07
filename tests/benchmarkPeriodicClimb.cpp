#include <cfloat>
#include "ClusterPeriodicFixture.h"
#include <DislocationDynamics/DislocationConcentrationSources.h>
#include <DislocationDynamics/GrainDiffusionPeriodicity.h>
#include "PeriodicReferenceSweep.h"
#include "PeriodicConcentrationValidation.h"
#include "PeriodicEvolutionValidation.h"
#include <chrono>
#include <sys/resource.h>
struct DiffusionOnlyNetwork : DislocationNetwork<3>
{
    using DislocationNetwork<3>::DislocationNetwork;
    MatrixDim stress(const VectorDim&,const NodeType* const,const ElementType* const,const SimplexDim* const) const override
    { return MatrixDim::Zero(); }
};
int periodicClimbBenchmark(int argc,char** argv)
{
    try
    {
        require(argc==10,"Usage: root mode rank images steps dt fullStress output order");
        const fs::path root=argv[1],folder=argv[8];
        const std::string mode=argv[2];
        const int rank=std::stoi(argv[3]),images=std::stoi(argv[4]),steps=std::stoi(argv[5]),order=std::stoi(argv[9]);
        const double fixedDt=std::stod(argv[6]);
        const bool fullStress=std::stoi(argv[7]);
        const bool evolution=std::getenv("BENCH_EVOLUTION_REGRESSION");
        require(!fs::exists(folder),"Output folder already exists");
        fs::create_directories(folder.parent_path());
        fs::rename(fixture(root,rank,0,false,rank==3?"bicrystal_48.msh":"unitCube24.msh"),folder);
        auto dc=read(folder/"inputFiles/DefectiveCrystal.txt");
        parameter(dc,"physics","ClusterDynamics DislocationDynamics");
        parameter(dc,"fmmTreeDepth",std::getenv("BENCH_TREE_DEPTH")?std::getenv("BENCH_TREE_DEPTH"):"2");
        std::string imageText;
        for(int k=0;k<rank;++k)
        {
            const bool omit=rank==3 && k==2 && std::getenv("BENCH_GRAIN_IMAGES_ONLY");
            imageText+=std::to_string(omit?0:images)+" ";
        }
        parameter(dc,"periodicImageSize",imageText);
        dc+="\nmultipoleMode="+mode+";\nfmmInterpolationOrder="+std::to_string(order)+";\nsolvedQuantityMaxIterations=200;\nsolvedQuantityRelativeTolerance=1e-5;\nsolvedQuantityRelaxation=1;\n";
        parameter(dc,"dtMax","1e35");
        std::ofstream(folder/"inputFiles/DefectiveCrystal.txt")<<dc;
        auto dd=read(root/"Library/DislocationDynamics/DD.txt");
        const std::string core=std::getenv("BENCH_CORE_TYPE")?std::getenv("BENCH_CORE_TYPE"):"Cai";
        require(core=="Cai" || core=="Helmholtz","BENCH_CORE_TYPE must be Cai or Helmholtz");
        parameter(dd,"coreSize","2");
        parameter(dd,"glideSolverType","none");parameter(dd,"coreType",core);
        parameter(dd,"computeDDinteractions",fullStress?"1":"0");
        parameter(dd,"quadPerLength","0.5");parameter(dd,"Lmin","1");parameter(dd,"Lmax",std::getenv("BENCH_LMAX")?std::getenv("BENCH_LMAX"):"6");
        if(evolution) { parameter(dd,"relativeAreaThreshold","0.025");parameter(dd,"Lmax","12"); }
        parameter(dd,"dxMax","0.3");parameter(dd,"maxJunctionIterations","0");
        parameter(dd,"solvedQuantityPositionAbsoluteTolerance","1e-5");
        std::ofstream(folder/"inputFiles/DD.txt")<<dd;
        std::ofstream(folder/"inputFiles/ClusterDynamics.txt")<<"useClusterDynamicsFEM=1;\nsolvedQuantityConcentrationAbsoluteFraction=1e-6;\n";
        DefectiveCrystalBase<3> base(folder.string());
        MicrostructureGenerator generator(base);
        for(int k=0;k<2;++k)
        {
            const int grainID=rank==3?k+1:1;
            const auto grain=base.poly.grain(grainID);
            const Eigen::Vector3d normal=Eigen::Vector3d::UnitZ();
            const Eigen::Vector3d center(rank==3?(k==0?-50:50):(k==0?(evolution?42:44):-15),0,0);
            const auto plane=base.dislocationDynamics().periodicGlidePlaneFactory.getFromKey(GlidePlaneKey<3>(center,grain->reciprocalLatticeDirection(normal)));
            const double radius=k==0?9:7;
            std::vector<Eigen::Vector3d> polygon;
            const int vertices=12;
            for(int i=0;i<vertices;++i)
            {
                const double theta=2*std::numbers::pi*i/vertices;
                polygon.emplace_back(center+radius*Eigen::Vector3d(std::cos(theta),std::sin(theta),0));
            }

            require(generator.insertJunctionLoop(polygon,plane,(k==0?1:-1)*std::sqrt(8./3)*normal,normal,center,grainID,DislocationLoopIO<3>::SESSILELOOP),"Loop insertion failed");
        }
        generator.config().write(0,false);
        MicrostructureContainer<3> crystal(base);
        auto cd=std::make_shared<ClusterDynamics<3>>(crystal);crystal.push_back(cd);
        std::shared_ptr<DislocationNetwork<3>> dn;
        if(fullStress) { dn=std::make_shared<DislocationNetwork<3>>(crystal); }
        else { dn=std::make_shared<DiffusionOnlyNetwork>(crystal); }
        crystal.push_back(dn);crystal.finalizeSolvedQuantities();
        crystal.initializeConfiguration(generator.config(),std::ofstream(),std::ofstream());
#ifdef MODELIB_FIXED_CONCENTRATION_TEST
        constexpr bool fixedConcentrationTest=true;
#else
        constexpr bool fixedConcentrationTest=false;
#endif
        if(fixedConcentrationTest || std::getenv("BENCH_FIXED_CONCENTRATION"))
        {
            validatePeriodicConcentration(*dn,*cd,folder,order);
            return 0;
        }
        if(std::getenv("BENCH_REFERENCE_SWEEP"))
        {
            periodicReferenceSweep(*dn,*cd,folder);
            return 0;
        }
        std::ofstream events(folder/"events.csv");
        events<<"step,physical_before,physical_after,seams_before,seams_after\n";
        const auto counts=[&]()
        {
            std::array<std::size_t,2> result{};
            for(const auto& entry:dn->loopNodes())
            {
                const auto node=entry.second.lock();
                ++result[node->periodicPlaneEdge.first?1:0];
            }
            return result;
        };
        std::size_t remeshSteps=0,seamSteps=0;
        bool previousEvent=false;
        std::ofstream summary(folder/"summary.csv");
        summary<<"step,time,dt,solve_seconds,update_seconds,iterations,error,nodes,segments,loops,area,peak_memory_mb\n"<<std::setprecision(17);
        for(int step=0;step<steps;++step)
        {
            if(evolution) { validateEvolutionSeamCurvature(*dn); }
            const auto start=std::chrono::steady_clock::now();
            const auto diagnostics=[&]()
            {
                double largest=0.0;
                for(const auto& entry:dn->networkLinks())
                {
                    const auto segment=entry.second.lock();
                    for(const auto& q:segment->quadraturePoints())
                    {
                        if(q.cDD.cwiseAbs().maxCoeff()>largest)
                        {
                            largest=q.cDD.cwiseAbs().maxCoeff();
                            std::cout<<"EVOLUTION drive step="<<step<<" segment="<<q.sourceID<<","<<q.sinkID
                                <<" point="<<q.r.transpose()<<" cDD="<<largest<<" stress="<<q.stress.norm()
                                <<" PK="<<q.pkForce.norm()<<" lineTension="<<q.lineTensionForce.norm()
                                <<" length="<<segment->chord().norm()<<std::endl;
                            for(const auto* link:segment->loopLinks())
                            {
                                const auto* a=link->source->isPeriodicSubdivision()?link->source->periodicPrev():link->source.get();
                                const auto* b=link->sink->isPeriodicSubdivision()?link->sink->periodicNext():link->sink.get();
                                const Eigen::Vector3d chord=b->get_P()-a->get_P();
                                const double u=link->source->networkNode==segment->source?q.abscissa:1.0-q.abscissa;
                                const Eigen::Vector3d point=(1-u)*link->source->get_P()+u*link->sink->get_P();
                                const double parentU=(point-a->get_P()).dot(chord)/chord.squaredNorm();
                                const CatmullRomSplineSegment<3> parent(a->periodicPrev()->get_P(),a->get_P(),b->get_P(),b->periodicNext()->get_P());
                                std::cout<<"EVOLUTION curvature local="<<link->spline().get_rll(u).norm()
                                    <<" physical="<<parent.get_rll(parentU).norm()<<" interval="<<parentU
                                    <<" subdivisions="<<link->source->isPeriodicSubdivision()<<","<<link->sink->isPeriodicSubdivision()<<std::endl;
                            }
                        }
                    }
                }
            };
            try
            {
                crystal.solve();
            }
            catch(...)
            {
                if(evolution) { diagnostics(); }
                throw;
            }
            if(evolution) { diagnostics(); }
            const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            const double dt=fixedDt>0?fixedDt:crystal.getDt();
            require(std::isfinite(dt) && dt>0.0,"Invalid evolution timestep");
            require(base.simulationParameters.totalTime+dt>base.simulationParameters.totalTime,
                    "Evolution timestep cannot advance the simulation clock");
            size_t iterations=0;double error=0,area=0;
            for(const auto& group:crystal.solvedQuantities.groups)
            {
                if(group.cyclic) { iterations=std::max(iterations,group.iterations);error=std::max(error,group.error); }
            }
            require(std::isfinite(error) && error<=1,"Coupled group did not converge");
            if(evolution && mode=="FMM" && (step%10==0 || previousEvent || step+1==steps))
            {
                const auto checkFolder=folder/("accuracy_"+std::to_string(step));
                fs::create_directories(checkFolder);
                validateEvolutionStress(*dn,checkFolder);
                validatePeriodicConcentration(*dn,*cd,checkFolder,order);
            }
            for(const auto& loop:dn->loops()) { area+=loop.second.lock()->slippedArea(); }
            auto& fem=*cd->clusterDynamicsFEM;
            std::vector<ConcentrationTarget> targets;
            for(const auto& node:fem.fe->nodes())
            {
                ConcentrationTarget t;
                for(int j=0;j<3;++j) { t.position[j]=node.P0[j]; }
                t.grains={(*node.begin())->simplex.region->regionID};targets.push_back(t);
            }
            constexpr int m=ClusterDynamicsParameters<3>::mSize;
            Eigen::MatrixXd discrete(targets.size(),m);
            if(mode=="FMM")
            {
                ScreenedDislocationOptions options;options.coreType=dn->multipoleSettings.coreType;options.screened=false;
                options.coreWidth=2;options.screenWidth=8;options.interpolationOrder=order;options.segmentSplits=dn->segmentSplits();
                configureGrainDiffusionPeriodicity(base,options);
                const auto sources=concentrationSources(*dn,cd->cdp,false);
                DislocationConcentrationEvaluator evaluator(base.fmmContext->manager,base.fmmContext->boxTree,dn->networkNodes().size(),m,sources,targets,options,true);
                for(int species=0;species<m;++species)
                {
                    Eigen::VectorXd velocity(dn->networkNodes().size());
                    for(const auto& entry:dn->networkNodes())
                    { const auto node=entry.second.lock();velocity[node->gID()]=node->climbVelocityScalar(species); }
                    discrete.col(species)=evaluator.evaluate(species,velocity);
                }
            }
            else
            {
                for(const auto& node:fem.fe->nodes())
                { discrete.row(node.gID)=dn->mobileConcentration(node.P0,&node,nullptr,nullptr).transpose(); }
            }
            std::ofstream fields(folder/("fields_"+std::to_string(step)+".csv"));
            fields<<"node,grain,x,y,z,c\n"<<std::setprecision(17);
            double periodicError=0;
            Eigen::VectorXd total(fem.fe->nodeSize()*m);
            for(const auto& node:fem.fe->nodes())
            {
                for(int species=0;species<m;++species)
                { total(m*node.gID+species)=fem.mobileClusters->dofVector()(m*node.gID+species)+discrete(node.gID,species); }
                fields<<node.gID<<','<<targets[node.gID].grains[0]<<','<<node.P0[0]<<','<<node.P0[1]<<','<<node.P0[2]<<','<<total(m*node.gID)<<'\n';
            }
            for(const auto& pair:fem.fe->periodicNodePairs())
            { periodicError=std::max(periodicError,(total.template segment<m>(m*pair.source)-total.template segment<m>(m*pair.sink)).norm()); }
            if(evolution)
            {
                require(total.allFinite() && periodicError<1.e-8*total.norm(),"Evolving total CD field is not periodic");
            }
            std::cout<<"BENCH total concentration periodic max="<<periodicError<<", norm="<<total.norm()<<std::endl;
            std::ofstream velocities(folder/("velocities_"+std::to_string(step)+".csv"));
            velocities<<"id,x,y,z,vx,vy,vz\n"<<std::setprecision(17);
            for(const auto& entry:dn->networkNodes())
            {
                const auto node=entry.second.lock();
                velocities<<entry.first;
                for(int j=0;j<3;++j) { velocities<<','<<node->get_P()[j]; }
                for(int j=0;j<3;++j) { velocities<<','<<node->get_V()[j]; }
                velocities<<'\n';
            }
            struct rusage usage;getrusage(RUSAGE_SELF,&usage);
#ifdef __APPLE__
            const double memory=usage.ru_maxrss/1048576.;
#else
            const double memory=usage.ru_maxrss/1024.;
#endif
            summary<<step<<','<<base.simulationParameters.totalTime<<','<<dt<<','<<seconds<<',';
            const auto update=std::chrono::steady_clock::now();
            const auto before=counts();
            const auto nodes=dn->networkNodes().size(),segments=dn->networkLinks().size(),loops=dn->loops().size();
            base.simulationParameters.dt=dt;
            crystal.updateConfiguration();
            const auto after=counts();
            remeshSteps+=before[0]!=after[0];seamSteps+=before[1]!=after[1];
            previousEvent=before!=after;
            events<<step<<','<<before[0]<<','<<after[0]<<','<<before[1]<<','<<after[1]<<std::endl;
            summary<<std::chrono::duration<double>(std::chrono::steady_clock::now()-update).count()<<','<<iterations<<','<<error<<','<<nodes<<','<<segments<<','<<loops<<','<<area<<','<<memory<<std::endl;
            base.simulationParameters.totalTime+=dt;++base.simulationParameters.runID;
        }
        if(evolution)
        {
            std::cout<<"EVOLUTION remesh steps="<<remeshSteps<<" seam changes="<<seamSteps<<std::endl;
            require(remeshSteps>0,"Evolution fixture did not remesh physical nodes");
            require(seamSteps>0,"Evolution fixture did not cross a periodic seam");
        }
        std::cout<<"PASS periodic coupled benchmark "<<folder<<std::endl;
        return 0;
    }
    catch(const std::exception& error)
    { std::cerr<<"BENCH FAILED: "<<error.what()<<std::endl;return 1; }
}

#ifndef MODELIB_FIXED_CONCENTRATION_TEST
int main(int argc,char** argv)
{
    return periodicClimbBenchmark(argc,argv);
}
#else
int main(int argc,char** argv)
{
    if(argc!=3) { std::cerr<<"Expected repository root and periodic rank\n";return 1; }
    const auto folder=fs::temp_directory_path()/("fixed-periodic-concentration-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::vector<std::string> arguments{argv[0],argv[1],"FMM",argv[2],"0","1","0","0",folder.string(),"6"};
    std::vector<char*> pointers;for(auto& argument:arguments) { pointers.push_back(argument.data()); }
    const int result=periodicClimbBenchmark(pointers.size(),pointers.data());
    if(result==0) { fs::remove_all(folder); }
    else { std::cerr<<"Validation files preserved in "<<folder<<'\n'; }
    return result;
}
#endif
