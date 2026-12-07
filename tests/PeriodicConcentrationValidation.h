#ifndef MODEL_PERIODIC_CONCENTRATION_VALIDATION_H
#define MODEL_PERIODIC_CONCENTRATION_VALIDATION_H
#include <DislocationDynamics/GrainDiffusionPeriodicity.h>
#include <DislocationDynamics/DislocationConcentrationSources.h>
#include "HelmholtzConcentrationReference.h"
// A fixed-source test of the production field evaluator and assembled climb
// operator. No stresses, RHS assembly, FEM solve, GMRES or time evolution.
inline void validatePeriodicConcentration(DislocationNetwork<3>& dn,ClusterDynamics<3>& cd,const fs::path& folder,int order)
{
    const auto& base=dn.ddBase;
    require(ClusterDynamicsParameters<3>::mSize==1,"Fixed-source fixture expects one species");
    ClimbAssemblySnapshot snapshot;
    snapshot.nodeCount=dn.networkNodes().size();snapshot.speciesCount=1;
    snapshot.rhs={Eigen::VectorXd::Zero(snapshot.nodeCount)};
    snapshot.channels=concentrationSources(dn,cd.cdp,true);
    const auto fieldSources=concentrationSources(dn,cd.cdp,false);
    require(fieldSources.size()==snapshot.channels.size(),"Fixture field and climb channels differ");
    for(std::size_t g=0;g<fieldSources.size();++g)
    { require(fieldSources[g].segments.size()==snapshot.channels[g].segments.size(),"Fixture contains excluded boundary sources"); }
    for(const auto& item:dn.networkLinks())
    {
        const auto link=item.second.lock();
        if(link->hasZeroBurgers() || link->isBoundarySegment() || link->isGrainBoundarySegment() || link->grains().size()!=1 || !link->isSessile()) { continue; }
        link->createQuadraturePoints(true);
        const Eigen::Vector3d bxt=link->burgers().cross(link->chord());
        for(const auto& qp:link->quadraturePoints())
        {
            ClimbQuadratureMap map;map.nodes={link->source->gID(),link->sink->gID()};map.grain=(*link->grains().begin())->grainID;
            for(int j=0;j<3;++j) { map.position[j]=qp.r[j]; }
            map.weights={qp.weight*(1-qp.abscissa)*bxt.dot(link->source->climbDirection()),qp.weight*qp.abscissa*bxt.dot(link->sink->climbDirection())};
            snapshot.targets.push_back(map);
        }
    }
    std::vector<ConcentrationTarget> targets;
    for(const auto& map:snapshot.targets) { targets.push_back({map.position,{map.grain}}); }
    for(const auto& node:cd.clusterDynamicsFEM->fe->nodes())
    { targets.push_back({{node.P0[0],node.P0[1],node.P0[2]},{(*node.begin())->simplex.region->regionID}}); }
    const std::size_t fieldCount=targets.size();
    std::map<std::size_t,std::size_t> anchors;
    Eigen::MatrixXd velocities=Eigen::MatrixXd::Zero(snapshot.nodeCount,2);
    std::ofstream sourcesFile(folder/"fixed_sources.csv");sourcesFile<<"grain,node,positive,neutral\n"<<std::setprecision(17);
    for(const auto& channel:snapshot.channels)
    {
        Eigen::VectorXd charge=Eigen::VectorXd::Zero(snapshot.nodeCount);
        Eigen::Vector3d center=Eigen::Vector3d::Zero();std::set<std::size_t> nodes;
        for(const auto& source:channel.segments)
        {
            center+=.5*(source.p0+source.p1);
            for(int k=0;k<2;++k)
            { charge[source.nodes[k]]+=.5*(source.p1-source.p0).norm()*source.weights[k];nodes.insert(source.nodes[k]); }
        }
        center/=channel.segments.size();center[2]+=11;
        anchors[channel.grain]=targets.size();targets.push_back({{center[0],center[1],center[2]},{channel.grain}});
        for(const auto& entry:dn.networkNodes())
        {
            const auto node=entry.second.lock();
            if(!nodes.count(node->gID())) { continue; }
            const Eigen::VectorXd q=base.periodicLatticeReciprocalBasis.transpose()*node->get_P();
            velocities(node->gID(),0)=1;
            velocities(node->gID(),1)=std::sin(2*std::numbers::pi*q[0])+.3*std::cos(4*std::numbers::pi*q[0]);
            if(q.size()>1) { velocities(node->gID(),1)+=.4*std::cos(2*std::numbers::pi*q[1]); }
        }
        require(std::abs(charge.sum())>1.e-12,"Cannot normalize this fixture's source strengths");
        const double mean=charge.dot(velocities.col(1))/charge.sum();
        for(const auto node:nodes) { velocities(node,1)-=mean;sourcesFile<<channel.grain<<','<<node<<','<<velocities(node,0)<<','<<velocities(node,1)<<'\n'; }
        require(std::abs(charge.dot(velocities.col(1)))<1.e-12*charge.cwiseAbs().sum(),"Neutral source pattern is not balanced");
        std::cout<<"FIXED grain="<<channel.grain<<" integrated sources="<<charge.dot(velocities.col(0))<<", "<<charge.dot(velocities.col(1))<<std::endl;
    }
    ScreenedDislocationOptions options;options.coreType=dn.multipoleSettings.coreType;options.screened=false;options.coreWidth=2;options.screenWidth=8;
    options.interpolationOrder=order;options.segmentSplits=dn.segmentSplits();configureGrainDiffusionPeriodicity(base,options);
    const auto context=base.fmmContext;
    DislocationConcentrationEvaluator evaluator(context->manager,context->boxTree,snapshot.nodeCount,1,fieldSources,targets,options,true);
    ScreenedClimbAssembly assembly(context->manager,context->boxTree,snapshot,options);
    Eigen::MatrixXd fmm(targets.size(),2),operatorValues(snapshot.nodeCount,2);
    const auto project=[&](const Eigen::MatrixXd& fields)
    {
        Eigen::MatrixXd result=Eigen::MatrixXd::Zero(snapshot.nodeCount,fields.cols());
        for(std::size_t t=0;t<snapshot.targets.size();++t)
        { const auto& m=snapshot.targets[t];for(int k=0;k<2;++k) { result.row(m.nodes[k])+=m.weights[k]*fields.row(t); } }
        return result;
    };
    for(int p=0;p<2;++p) { fmm.col(p)=evaluator.evaluate(0,velocities.col(p));operatorValues.col(p)=assembly.apply(0,velocities.col(p)); }
    // Public point/batch routes must use the same periodic full-core operator.
    // periodicImageSize is zero in this fixture, so a direct-image bypass fails.
    Eigen::VectorXd saved(snapshot.nodeCount);
    for(const auto& entry:dn.networkNodes()) { const auto node=entry.second.lock();saved[node->gID()]=node->climbVelocityScalar(0); }
    double publicError=0;
    for(int pattern=0;pattern<2;++pattern)
    {
        for(const auto& entry:dn.networkNodes())
        {
            const auto node=entry.second.lock();node->climbVelocityScalar(0)=velocities(node->gID(),pattern);
        }
        const Eigen::MatrixXd actual=dn.mobileConcentrations(targets);
        publicError=std::max(publicError,(actual.col(0)-fmm.col(pattern)).norm()/fmm.col(pattern).norm());
        require(publicError<1.e-10,"Public concentration batch bypasses the shared FMM operator");
        require((dn.mobileConcentrations(targets)-actual).norm()==0,"Warm point concentration cache changed the result");
        for(const auto& node:cd.clusterDynamicsFEM->fe->nodes())
        {
            const auto row=snapshot.targets.size()+node.gID;
            const auto value=dn.mobileConcentration(node.P0,&node,nullptr,nullptr);
            require(std::abs(value(0)-actual(row,0))<1.e-10*fmm.col(pattern).norm(),"Public single-point concentration differs from batch");
            if(base.periodicLatticeBasis.cols())
            {
                const Eigen::Vector3d shifted=node.P0+2*base.periodicLatticeBasis.col(0);
                const auto translated=dn.mobileConcentration(shifted,&node,nullptr,nullptr);
                require(std::abs(translated(0)-value(0))<1.e-3*fmm.col(pattern).norm(),"Translated public concentration is not periodic");
            }
        }
        if(pattern==1)
        {
            dn.updateGeometry();
            require((dn.mobileConcentrations(targets)-actual).norm()<1.e-10*actual.norm(),"Geometry invalidation changed rebuilt concentration");
        }
    }
    for(const auto& entry:dn.networkNodes()) { const auto node=entry.second.lock();node->climbVelocityScalar(0)=saved[node->gID()]; }
    std::cout<<"PUBLIC concentration point/batch relative error="<<publicError<<std::endl;
    const double mappingError=(operatorValues-project(fmm)).norm()/operatorValues.norm();
    require(mappingError<1.e-10,"Assembled nodal near/far map differs from projected field evaluator");
    const Eigen::VectorXd combo=2*velocities.col(0)-.5*velocities.col(1);
    require((evaluator.evaluate(0,combo)-(2*fmm.col(0)-.5*fmm.col(1))).norm()<1.e-10*fmm.norm(),"Fixed-source evaluator is not linear");
    require((assembly.apply(0,combo)-(2*operatorValues.col(0)-.5*operatorValues.col(1))).norm()<1.e-10*operatorValues.norm(),"Climb operator is not linear");
    if(snapshot.channels.size()>1)
    {
        Eigen::VectorXd isolated=Eigen::VectorXd::Zero(snapshot.nodeCount);
        const auto grain=snapshot.channels.front().grain;
        for(const auto& source:snapshot.channels.front().segments) { for(const auto node:source.nodes) { isolated[node]=1; } }
        const auto field=evaluator.evaluate(0,isolated);const auto force=assembly.apply(0,isolated);
        for(std::size_t t=0;t<targets.size();++t)
        { if(targets[t].grains.front()!=grain) { require(field[t]==0,"Cross-grain concentration leakage"); } }
        for(const auto& map:snapshot.targets)
        { if(map.grain!=grain) { for(const auto node:map.nodes) { require(force[node]==0,"Cross-grain climb leakage"); } } }
    }
    // Nonneutral pattern: subtract a common anchor from both field/operator.
    // Neutral pattern: absolute values, without any fitted constant.
    for(std::size_t t=0;t<fieldCount;++t) { fmm(t,0)-=fmm(anchors.at(targets[t].grains.front()),0); }
    for(const auto& map:snapshot.targets)
    { for(int k=0;k<2;++k) { operatorValues(map.nodes[k],0)-=map.weights[k]*fmm(anchors.at(map.grain),0); } }
    for(const auto& item:anchors) { fmm(item.second,0)=0; }
    double periodicError=0;
    std::size_t checkedPairs=0;
    for(const auto& pair:cd.clusterDynamicsFEM->fe->periodicNodePairs())
    {
        const auto left=snapshot.targets.size()+pair.source,right=snapshot.targets.size()+pair.sink;
        require(left<fieldCount && right<fieldCount,"Invalid periodic target indices");
        if(targets[left].grains!=targets[right].grains) { continue; }
        ++checkedPairs;
        for(int p=0;p<2;++p)
        { periodicError=std::max(periodicError,std::abs(fmm(left,p)-fmm(right,p))/fmm.col(p).head(fieldCount).cwiseAbs().maxCoeff()); }
    }
    require(checkedPairs>0,"Fixture has no same-grain periodic target pairs");
    std::cout<<"FIXED same-grain face pairs="<<checkedPairs<<" relative mismatch="<<periodicError<<std::endl;
    Eigen::MatrixXd direct=Eigen::MatrixXd::Zero(targets.size(),2),previous,previousExtrap;
    std::ofstream metrics(folder/"fixed_concentration_metrics.csv");
    metrics<<"N,pattern,reference_change,field_error,operator_error,extrapolated_change,extrapolated_field_error,extrapolated_operator_error\n"<<std::setprecision(17);
    const int maxN=std::getenv("BENCH_CONCENTRATION_MAX_IMAGES")?std::atoi(std::getenv("BENCH_CONCENTRATION_MAX_IMAGES")):256;
    int previousN=-1;double lastChange=0,lastFieldError=0,lastOperatorError=0;
    for(const int N:{16,32,64,128,256,512,1024})
    {
        if(N>maxN) { break; }
        for(const auto& channel:snapshot.channels)
        {
            const auto& basis=options.grainPeriodicBases.at(channel.grain);
            require(basis.cols()<=2,"Only supported grain diffusion ranks may be tested");
            std::vector<Eigen::Vector3d> shifts;
            for(int i=-N;i<=N;++i)
            {
                if(basis.cols()==0 && i!=0) { continue; }
                for(int j=(basis.cols()==2?-N:0);j<=(basis.cols()==2?N:0);++j)
                {
                    if(std::max(std::abs(i),std::abs(j))<=previousN) { continue; }
                    Eigen::Vector3d shift=Eigen::Vector3d::Zero();
                    if(basis.cols()>0) { shift+=i*basis.col(0); }
                    if(basis.cols()==2) { shift+=j*basis.col(1); }
                    shifts.push_back(shift);
                }
            }
            const HelmholtzConcentrationReference reference(channel.diffusion,options.coreWidth);
            const auto kernel=dn.networkLinks().begin()->second.lock()->straight.core().concentration(channel.diffusion,true);
            const auto integrate=[&](const Eigen::Vector3d& p0,const Eigen::Vector3d& p1,const Eigen::Vector3d& x)->Eigen::Vector2d
            {
                if(options.coreType==CoreType::Helmholtz) { return reference.integrals(p0,p1,x); }
                return kernel->concentrationIntegrals(p0,p1,x);
            };
            const auto& a=targets[anchors.at(channel.grain)].position;const Eigen::Vector3d anchor(a[0],a[1],a[2]);
            std::vector<std::vector<Eigen::Vector2d>> anchorValues(shifts.size(),std::vector<Eigen::Vector2d>(channel.segments.size()));
#pragma omp parallel for schedule(static)
            for(std::size_t k=0;k<shifts.size();++k)
            { for(std::size_t s=0;s<channel.segments.size();++s) { const auto& source=channel.segments[s];anchorValues[k][s]=integrate(source.p0,source.p1,anchor+shifts[k]); } }
#pragma omp parallel for schedule(static)
            for(std::size_t t=0;t<targets.size();++t)
            {
                if(targets[t].grains.front()!=channel.grain) { continue; }
                const auto& p=targets[t].position;const Eigen::Vector3d x(p[0],p[1],p[2]);
                Eigen::Matrix<long double,2,1> sum=Eigen::Matrix<long double,2,1>::Zero();
                for(std::size_t k=0;k<shifts.size();++k)
                {
                    for(std::size_t s=0;s<channel.segments.size();++s)
                    {
                        const auto& source=channel.segments[s];const Eigen::Vector2d values=integrate(source.p0,source.p1,x+shifts[k]);
                        for(int endpoint=0;endpoint<2;++endpoint)
                        {
                            const auto node=source.nodes[endpoint];
                            sum[0]+=static_cast<long double>(source.weights[endpoint])*velocities(node,0)*(static_cast<long double>(values[endpoint])-anchorValues[k][s][endpoint]);
                            sum[1]+=static_cast<long double>(source.weights[endpoint])*velocities(node,1)*values[endpoint];
                        }
                    }
                }
                direct.row(t)+=sum.cast<double>().transpose();
            }
        }
        const Eigen::MatrixXd directOperator=project(direct);
        // A square/cube-shell tail has leading 1/(N+1/2) for rank 2;
        // rank 1 has leading 1/(N+1/2)^2. Check the extrapolation itself.
        const int rank=options.grainPeriodicBases.begin()->second.cols();
        const double ratio=previousN<0?0:std::pow((N+.5)/(previousN+.5),rank==1?2:1);
        const Eigen::MatrixXd extrap=previous.size()?((ratio*direct-previous)/(ratio-1)).eval():direct;
        const Eigen::MatrixXd extrapOperator=project(extrap);
        for(int p=0;p<2;++p)
        {
            const double norm=direct.col(p).head(fieldCount).norm();
            const double change=previous.size()?(direct.col(p)-previous.col(p)).head(fieldCount).norm()/norm:NAN;
            const double e=(fmm.col(p)-direct.col(p)).head(fieldCount).norm()/norm;
            const double op=(operatorValues.col(p)-directOperator.col(p)).norm()/directOperator.col(p).norm();
            const double ec=previousExtrap.size()?(extrap.col(p)-previousExtrap.col(p)).head(fieldCount).norm()/extrap.col(p).head(fieldCount).norm():NAN;
            const double ee=(fmm.col(p)-extrap.col(p)).head(fieldCount).norm()/extrap.col(p).head(fieldCount).norm();
            const double eo=(operatorValues.col(p)-extrapOperator.col(p)).norm()/extrapOperator.col(p).norm();
            metrics<<N<<','<<p<<','<<change<<','<<e<<','<<op<<','<<ec<<','<<ee<<','<<eo<<std::endl;
            if(N==maxN) { lastChange=std::max(lastChange,ec);lastFieldError=std::max(lastFieldError,ee);lastOperatorError=std::max(lastOperatorError,eo); }
            std::cout<<"FIXED N="<<N<<" pattern="<<p<<" direct change="<<change<<" extrap change="<<ec<<" field error="<<ee<<" operator error="<<eo<<std::endl;
        }
        std::ofstream fields(folder/("fixed_fields_"+std::to_string(N)+".csv"));fields<<"row,grain,x,y,z,fmm_positive,direct_positive,fmm_neutral,direct_neutral\n"<<std::setprecision(17);
        for(std::size_t t=0;t<targets.size();++t)
        { const auto& p=targets[t].position;fields<<t<<','<<targets[t].grains.front()<<','<<p[0]<<','<<p[1]<<','<<p[2]<<','<<fmm(t,0)<<','<<direct(t,0)<<','<<fmm(t,1)<<','<<direct(t,1)<<'\n'; }
        if(previous.size()) { previousExtrap=extrap; }
        previous=direct;previousN=N;
    }
    require(previousN==maxN && maxN>=64,"Choose a power-of-two maximum image count >=64");
    require(periodicError<1.e-3,"Periodic concentration face mismatch exceeds tolerance");
    require(lastChange<1.e-5,"Direct extrapolated reference is not converged");
    require(lastFieldError<1.e-3 && lastOperatorError<1.e-3,"Periodic concentration or climb operator misses reference tolerance");
    std::cout<<"PASS fixed-source periodic concentration/climb: field="<<lastFieldError<<" operator="<<lastOperatorError<<" reference="<<lastChange<<" map="<<mappingError<<std::endl;
}
#endif
