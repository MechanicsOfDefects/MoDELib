#include "ClusterPeriodicFixture.h"
#include <FMM/CaiPeriodicKernel.h>
#include <FMM/ShiftedBoxNeighbors.h>

void check(const fs::path& root,int rank)
{
    const auto folder=fixture(root,rank,0,false);
    auto dc=read(folder/"inputFiles/DefectiveCrystal.txt");
    parameter(dc,"physics","DislocationDynamics");
    parameter(dc,"fmmTreeDepth","2");
    dc+="\nmultipoleMode=FMM;\nfmmInterpolationOrder=6;\n";
    std::ofstream(folder/"inputFiles/DefectiveCrystal.txt")<<dc;
    auto dd=read(root/"Library/DislocationDynamics/DD.txt");
    parameter(dd,"coreType","Cai");
    parameter(dd,"coreSize","2");
    std::ofstream(folder/"inputFiles/DD.txt")<<dd;
    {
        DefectiveCrystalBase<3> base(folder.string());
        MicrostructureGenerator generator(base);
        const auto grain=base.poly.grain(1);
        const Eigen::Vector3d center=Eigen::Vector3d::Zero(),normal=Eigen::Vector3d::UnitZ();
        const auto plane=base.dislocationDynamics().periodicGlidePlaneFactory.getFromKey(
            GlidePlaneKey<3>(center,grain->reciprocalLatticeDirection(normal)));
        const Eigen::Vector3d burgers(0,0,std::sqrt(8./3.));
        std::vector<Eigen::Vector3d> polygon{{-12,-10,0},{12,-10,0},{12,10,0},{-12,10,0}};
        require(generator.insertJunctionLoop(polygon,plane,burgers,normal,center,1,DislocationLoopIO<3>::SESSILELOOP),"Loop insertion failed");
        MicrostructureContainer<3> container(base);
        auto network=std::make_shared<DislocationNetwork<3>>(container);
        container.push_back(network);
        network->initializeConfiguration(generator.config(),std::ofstream(),std::ofstream());
        require(!network->fieldEvaluator.hasFMMStress(),"Frame loading must remain lazy");
        const auto periodic=CaiPeriodicKernel::stress(base.periodicLatticeBasis,base.poly.mu,base.poly.nu,2);
        const auto tree=base.fmmContext->boxTree;
        const Eigen::Vector3d x=tree->physical(Eigen::Vector3d(.31,.67,.73));
        const Eigen::Matrix3d actual=network->stress(x,nullptr,nullptr,nullptr);
        const Eigen::Vector3d plotPoint=tree->physical(Eigen::Vector3d(.91,.11,.13));
        require(!network->fieldEvaluator.containsTarget(plotPoint),"Unrequested plot leaf was prepared");
        network->registerStressTargets({x,plotPoint});
        require(network->fieldEvaluator.containsTarget(plotPoint),"Registered plot leaf missing");
        require((network->stress(x,nullptr,nullptr,nullptr)-actual).norm()<1.e-12*actual.norm(),"Target extension changed existing stress");
        const Eigen::Matrix3d plotStress=network->stress(plotPoint,nullptr,nullptr,nullptr);
        network->fieldEvaluator.clear();
        require(!network->fieldEvaluator.hasFMMStress() && !network->fieldEvaluator.containsTarget(plotPoint),"Geometry invalidation retained targets");
        network->registerStressTargets({x,plotPoint});
        std::vector<Eigen::Matrix3d> parallelValues(16);
#pragma omp parallel for
        for(int j=0;j<16;++j) { parallelValues[j]=network->stress(plotPoint,nullptr,nullptr,nullptr); }
        for(const auto& value:parallelValues)
        { require((value-plotStress).norm()<1.e-12*plotStress.norm(),"Parallel registered stress changed"); }
        const double nodes[8]={-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
        const double weights[8]={.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
        Eigen::Matrix<double,6,1> reference=Eigen::Matrix<double,6,1>::Zero();
        for(const auto& entry:network->networkLinks())
        {
            const auto segment=entry.second.lock();
            if(segment->hasZeroBurgers()) { continue; }
            const Eigen::Vector3d chord=segment->sink->get_P()-segment->source->get_P();
            for(int j=0;j<8;++j)
            {
                Eigen::Matrix<double,9,1> q;
                for(int a=0;a<3;++a)
                {
                    for(int b=0;b<3;++b) { q(3*a+b)=segment->burgers()[a]*chord[b]*.5*weights[j]; }
                }
                reference+=periodic.value(x-segment->source->get_P()-.5*(nodes[j]+1)*chord)*q;
            }
        }
        Eigen::Matrix<double,6,1> six;
        six<<actual(0,0),actual(0,1),actual(0,2),actual(1,1),actual(1,2),actual(2,2);
        const double error=(six-reference).norm()/reference.norm();
        std::cout<<"Network rank="<<rank<<" periodic reference relative error="<<error<<std::endl;
        require(error<.01,"Network periodic stress differs from periodic Green reference");
        for(int axis=0;axis<rank;++axis)
        {
            const Eigen::Matrix3d shifted=network->stress(x+2*base.periodicLatticeBasis.col(axis),nullptr,nullptr,nullptr);
            require((shifted-actual).norm()<1.e-10*actual.norm(),"Translated periodic query changed stress");
            Eigen::Vector3d q(.31,.67,.73);q[axis]=0;
            const Eigen::Vector3d facePoint=tree->physical(q);
            const auto left=network->stress(facePoint,nullptr,nullptr,nullptr);
            // A partially periodic sheared domain can require a covering root
            // wider than one lattice period: compare actual lattice translates.
            const auto right=network->stress(facePoint+base.periodicLatticeBasis.col(axis),nullptr,nullptr,nullptr);
            const double jump=(left-right).norm()/std::max(left.norm(),right.norm());
            std::cout<<"Face jump="<<jump<<std::endl;
            require(jump<.01,"Periodic face stress mismatch");
        }
        if(rank==1)
        {
            Eigen::Matrix3d previous=Eigen::Matrix3d::Zero();
            for(int radius:{32,128})
            {
                Eigen::Matrix3d direct=Eigen::Matrix3d::Zero();
                for(int image=-radius;image<=radius;++image)
                {
                    for(const auto& entry:network->networkLinks())
                    {
                        const auto segment=entry.second.lock();
                        if(!segment->hasZeroBurgers()) { direct+=segment->straight.stress(x+image*base.periodicLatticeBasis.col(0)); }
                    }
                }
                if(radius==128)
                {
                    require((direct-previous).norm()<1.e-3*direct.norm(),"Direct image reference not converged");
                    require((direct-actual).norm()<.01*direct.norm(),"Periodic FMM differs from direct image reference");
                }
                previous=direct;
            }
        }
    }
    fs::remove_all(folder);
}
int main(int argc,char** argv)
{
    try
    {
        require(argc==2,"Expected repository root");
        for(int rank=1;rank<=3;++rank) { check(argv[1],rank); }
        std::cout<<"PASS: production periodic Cai network stress\n";
    }
    catch(const std::exception& error)
    {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
