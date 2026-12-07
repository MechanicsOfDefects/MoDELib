#ifndef MODEL_PERIODIC_REFERENCE_SWEEP_H
#define MODEL_PERIODIC_REFERENCE_SWEEP_H
#include <cstdlib>
#include <DislocationDynamics/CaiStressParticleKernel.h>
// Benchmark-only fixed geometry and prescribed unit scalar nodal velocities.
// The concentration gauge is removed per image, before accumulating its shell.
inline void periodicReferenceSweep(DislocationNetwork<3>& dn,ClusterDynamics<3>& cd,const fs::path& folder)
{
    const auto& base=dn.ddBase;
    require(base.periodicLatticeBasis.cols()==2,"Reference sweep requires two periodic directions");
    std::vector<std::shared_ptr<DislocationSegment<3>>> segments;
    std::vector<Eigen::Vector3d> allTargets,targets;
    for(const auto& entry:dn.networkLinks())
    {
        const auto segment=entry.second.lock();
        if(segment->hasZeroBurgers()) { continue; }
        segments.push_back(segment);
        segment->createQuadraturePoints(true);
        for(const auto& qp:segment->quadraturePoints()) { allTargets.push_back(qp.r); }
    }
    require(!allTargets.empty(),"No quadrature targets");
    const std::size_t count=std::min<std::size_t>(16,allTargets.size());
    for(std::size_t k=0;k<count;++k) { targets.push_back(allTargets[k*allTargets.size()/count]); }
    const Eigen::Vector3d anchor=base.fmmContext->boxTree->physical(Eigen::Vector3d(.42,.37,.61));
    targets.push_back(anchor);
    const auto channels=concentrationSources(dn,cd.cdp,false);
    require(channels.size()==1,"Sweep expects one grain and one species");
    const auto& channel=channels.front();
    const auto kernel=segments.front()->straight.core().concentration(channel.diffusion,true);
    double charge=0;
    for(const auto& s:channel.segments)
    { charge+=(s.p1-s.p0).norm()*.5*(s.weights[0]+s.weights[1]); }
    std::cout<<"REFERENCE fixed sources="<<channel.segments.size()<<", targets="<<count<<", integrated source="<<charge<<std::endl;
    std::ofstream meta(folder/"reference_metadata.txt");
    meta<<std::setprecision(17)<<"unit scalar nodal velocities; integrated source="<<charge<<"\nanchor="<<anchor.transpose()<<"\nlattice=\n"<<base.periodicLatticeBasis<<'\n';
    const int gaussOrder=std::getenv("BENCH_REFERENCE_GAUSS")?std::atoi(std::getenv("BENCH_REFERENCE_GAUSS")):0;
    require(gaussOrder==0 || gaussOrder==4 || gaussOrder==8,"Gauss order must be 0, 4, or 8");
    const double n4[4]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
    const double w4[4]={.3478548451374538,.6521451548625461,.6521451548625461,.3478548451374538};
    const double n8[8]={-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363};
    const double w8[8]={.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
    const double* nodes=gaussOrder==4?n4:n8;
    const double* weights=gaussOrder==4?w4:w8;
    const CaiStressParticleKernel stressKernel(base.poly.mu,base.poly.nu,2);
    struct Particle { Eigen::Vector3d p; Eigen::Matrix<double,9,1> q; };
    std::vector<Particle> particles;
    for(const auto& segment:segments)
    {
        const Eigen::Vector3d chord=segment->sink->get_P()-segment->source->get_P();
        for(int j=0;j<gaussOrder;++j)
        {
            Particle particle;particle.p=segment->source->get_P()+.5*(nodes[j]+1)*chord;
            for(int a=0;a<3;++a) { for(int b=0;b<3;++b) { particle.q[3*a+b]=segment->burgers()[a]*chord[b]*.5*weights[j]; } }
            particles.push_back(particle);
        }
    }
    const Eigen::Matrix3d inv=channel.diffusion.inverse();
    const double det=channel.diffusion.determinant();
    const auto concentration=[&](const ClimbSourceSegment& source,const Eigen::Vector3d& x,bool far)->Eigen::Vector2d
    {
        if(!far || !gaussOrder) { return kernel->concentrationIntegrals(source.p0,source.p1,x); }
        Eigen::Vector2d value=Eigen::Vector2d::Zero();
        const Eigen::Vector3d chord=source.p1-source.p0;
        for(int j=0;j<gaussOrder;++j)
        {
            const double u=.5*(nodes[j]+1);
            const Eigen::Vector3d r=x-source.p0-u*chord;
            const double g=chord.norm()*.5*weights[j]/(4*std::numbers::pi*std::sqrt(det)*std::sqrt(r.dot(inv*r)+4/std::cbrt(det)));
            value+=g*Eigen::Vector2d(1-u,u);
        }
        return value;
    };
    if(std::getenv("BENCH_COMPARE_FMM"))
    {
        std::ofstream fmm(folder/"fmm_stress.csv");fmm<<std::setprecision(17);
        for(std::size_t t=0;t<count;++t)
        {
            const Eigen::Matrix3d stress=dn.stress(targets[t],nullptr,nullptr,nullptr);
            for(int a=0;a<3;++a) { for(int b=0;b<3;++b) { fmm<<stress(a,b)<<(a==2 && b==2?'\n':','); } }
        }
    }
    meta<<"far integration Gauss order="<<gaussOrder<<" (0 means endpoint)\n";
    using Row=Eigen::Matrix<long double,1,11>;
    std::vector<Row> sums(targets.size(),Row::Zero());
    std::ofstream convergence(folder/"reference_convergence.csv");
    convergence<<"N,images,seconds,stress_norm,stress_change_relative,gauged_c_norm,gauged_c_change_relative,raw_c_anchor\n"<<std::setprecision(17);
    Eigen::MatrixXd previous;
    int previousN=-1;
    const int maxImages=std::getenv("BENCH_REFERENCE_MAX_IMAGES")?std::atoi(std::getenv("BENCH_REFERENCE_MAX_IMAGES")):256;
    for(const int N:{4,8,16,32,64,128,256,512,1024})
    {
        if(N>maxImages) { break; }
        const auto start=std::chrono::steady_clock::now();
        std::vector<Eigen::Vector3d> shifts;
        std::vector<unsigned char> far;
        for(int i=-N;i<=N;++i)
        {
            for(int j=-N;j<=N;++j)
            {
                if(std::max(std::abs(i),std::abs(j))>previousN)
                { shifts.push_back(i*base.periodicLatticeBasis.col(0)+j*base.periodicLatticeBasis.col(1));far.push_back(std::max(std::abs(i),std::abs(j))>2); }
            }
        }
        std::vector<std::vector<Eigen::Vector2d>> anchorValues(shifts.size(),std::vector<Eigen::Vector2d>(channel.segments.size()));
#pragma omp parallel for schedule(static)
        for(std::size_t k=0;k<shifts.size();++k)
        {
            for(std::size_t s=0;s<channel.segments.size();++s)
            { const auto& source=channel.segments[s];anchorValues[k][s]=concentration(source,anchor+shifts[k],far[k]); }
        }
#pragma omp parallel for schedule(static)
        for(std::size_t t=0;t<targets.size();++t)
        {
            Row delta=Row::Zero();
            for(std::size_t k=0;k<shifts.size();++k)
            {
                const Eigen::Vector3d x=targets[t]+shifts[k];
                if(gaussOrder && far[k])
                {
                    double six[6]={};
                    for(const auto& particle:particles)
                    { const Eigen::Vector3d r=x-particle.p;stressKernel.addSymmetric(r.data(),particle.q.data(),six); }
                    const int indices[9]={0,1,2,1,3,4,2,4,5};
                    for(int a=0;a<9;++a) { delta[a]+=six[indices[a]]; }
                }
                else
                {
                    for(const auto& segment:segments)
                    {
                        const Eigen::Matrix3d stress=segment->straight.stress(x);
                        for(int a=0;a<3;++a)
                        { for(int b=0;b<3;++b) { delta[3*a+b]+=stress(a,b); } }
                    }
                }
                for(std::size_t s=0;s<channel.segments.size();++s)
                {
                    const auto& source=channel.segments[s];
                    const Eigen::Vector2d values=concentration(source,x,far[k]);
                    for(int a=0;a<2;++a)
                    {
                        delta[9]+=static_cast<long double>(source.weights[a])*values[a];
                        delta[10]+=static_cast<long double>(source.weights[a])*(static_cast<long double>(values[a])-anchorValues[k][s][a]);
                    }
                }
            }
            sums[t]+=delta;
        }
        Eigen::MatrixXd values(count,11);
        std::ofstream out(folder/("reference_"+std::to_string(N)+".csv"));
        out<<"target,x,y,z,sxx,sxy,sxz,syx,syy,syz,szx,szy,szz,c_raw,c_minus_anchor\n"<<std::setprecision(17);
        for(std::size_t t=0;t<count;++t)
        {
            values.row(t)=sums[t].cast<double>();
            out<<t<<','<<targets[t][0]<<','<<targets[t][1]<<','<<targets[t][2];
            for(int k=0;k<11;++k) { out<<','<<values(t,k); }
            out<<'\n';
        }
        const double stressNorm=values.leftCols(9).norm(),cNorm=values.col(10).norm();
        const double stressChange=previous.size()?(values.leftCols(9)-previous.leftCols(9)).norm()/stressNorm:std::numeric_limits<double>::quiet_NaN();
        const double cChange=previous.size()?(values.col(10)-previous.col(10)).norm()/cNorm:std::numeric_limits<double>::quiet_NaN();
        const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        convergence<<N<<','<<(2*N+1)*(2*N+1)<<','<<seconds<<','<<stressNorm<<','<<stressChange<<','<<cNorm<<','<<cChange<<','<<static_cast<double>(sums.back()[9])<<std::endl;
        std::cout<<"REFERENCE N="<<N<<", stress change="<<stressChange<<", gauge-c change="<<cChange<<", seconds="<<seconds<<std::endl;
        previous=values;previousN=N;
    }
}
#endif
