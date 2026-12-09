/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 8, the fast step (manuscript sec:fem; include/SRCD/SRCDFastStep.h), for python/srcd/validation/validate_pr.py.
//
// Usage: SRCDFastStep PARAMETER_FILE CASE_FILE OUTPUT_PREFIX
//
// The case file holds one or more runs, each a block of lines:
//
//   run NAME
//   kind srcd | manufactured            the mobile block of the SRCD, or B22's manufactured problem
//   mesh PATH SCALE OUTER               the Gmsh file, its length unit in m, the outer faces (absorbing | reflecting)
//   conditions T G s cp mnuc            srcd: K, dpa/s, the specimen (a negative cp or mnuc is "not given")
//   switches THERMAL BASAL              srcd: the thermal emission and the basal chain, 0 or 1
//   state pristine                      srcd: every node's state zero but rho_N = s rho_N^0(T)
//   settings TOL MAXIT FLOOR GTOL RESTART MAXRESTARTS DAMPING STEPS RULE FFIRST FFACTOR FFLOOR REUSE
//                                       RULE forcing | fixed; REUSE per_solve | per_newton; FLOOR none for no floor
//   end
//
// The output OUTPUT_PREFIX.txt has, per run, `run NAME`, lines `name values...`, and `end` (or `failed MESSAGE`,
// `end`); the field of each run is OUTPUT_PREFIX_NAME.field: per node, by MoDELib's node ID, its topology as two
// little-endian uint64 (a vertex: its ID twice; an edge node: the two vertex IDs, increasing) and the species' values
// as float64.
//
// B22's manufactured problem (AIMMS's manufactured_case.py, its numbers copied): two species, the crystal-frame tensors
// diag(1, 1, 0.1) and 1e-3 diag(1, 1, 4) rotated by 0.7 rad about (1, 2, 3) / sqrt 14 in region 1, the reaction
// r_0 = -2 c_0 c_1 - 0.5 c_0, r_1 = -2 c_0 c_1 - 0.05 c_1, sources (1, 0.3), the exact solution
// u_s = offset_s + amplitude_s prod_i sin(k_si x_i + phi_si), its forcing f_s = -div(D_s grad u_s) - r_s(u) - g_s at the
// quadrature points, Dirichlet u on every outer face.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDFastStep.h>
#include <SRCDParameters.h>

using namespace model;

namespace
{
    std::string number(const double& x)
    {
        char buffer[40];
        std::snprintf(buffer,sizeof(buffer),"%.17g",x);
        return buffer;
    }

    template <class T>
    std::string list(const std::vector<T>& v)
    {
        std::ostringstream s;
        for(const T& x : v) s<<" "<<number(static_cast<double>(x));
        return s.str();
    }

    struct Run
    {
        std::string name, kind, mesh, outer;
        double scale=1.0;
        double T=573.0, G=0.0, s=1.0, cp=-1.0, mnuc=-1.0;
        bool thermal=true, basal=true;
        SRCDFastStepSettings settings;
    };

    std::vector<Run> readRuns(const std::string& path)
    {
        std::ifstream file(path);
        if(!file) throw std::runtime_error("cannot read the case file "+path);
        std::vector<Run> runs;
        std::string line;
        Run* r(nullptr);
        while(std::getline(file,line))
        {
            std::istringstream ss(line);
            std::string key;
            if(!(ss>>key)) continue;
            if(key=="run") { runs.emplace_back(); r=&runs.back(); ss>>r->name; continue; }
            if(!r) throw std::invalid_argument("a case file starts with `run NAME`");
            if(key=="kind") ss>>r->kind;
            else if(key=="mesh") ss>>r->mesh>>r->scale>>r->outer;
            else if(key=="conditions") ss>>r->T>>r->G>>r->s>>r->cp>>r->mnuc;
            else if(key=="switches") { int a(0), b(0); ss>>a>>b; r->thermal=a!=0; r->basal=b!=0; }
            else if(key=="state") { std::string w; ss>>w; if(w!="pristine") throw std::invalid_argument("state: pristine"); }
            else if(key=="settings")
            {
                SRCDFastStepSettings& o(r->settings);
                std::string floor, rule, reuse;
                ss>>o.tolerance>>o.maxIterations>>floor>>o.gmresTolerance>>o.gmresRestart>>o.gmresMaxRestarts>>o.damping
                  >>o.smoothingSteps>>rule>>o.forcingFirst>>o.forcingFactor>>o.forcingFloor>>reuse;
                o.floor=floor=="none"? std::numeric_limits<double>::quiet_NaN() : std::stod(floor);
                if(rule!="forcing" && rule!="fixed") throw std::invalid_argument("settings: the rule is forcing or fixed");
                o.forcing=rule=="forcing";
                if(reuse!="per_solve" && reuse!="per_newton") throw std::invalid_argument("settings: per_solve or per_newton");
                o.keepCoarse=reuse=="per_solve";
            }
            else if(key=="end") { r=nullptr; continue; }
            else throw std::invalid_argument("unknown line "+key);
            if(ss.fail()) throw std::invalid_argument("run "+r->name+": the line `"+key+"` is short");
        }
        if(r) throw std::invalid_argument("the last run has no `end`");
        return runs;
    }

    // ── B22 ─────────────────────────────────────────────────────────────────────────────────────────────────────────
    struct Manufactured : public SRCDFastStepReaction
    {
        const double k=2.0, a0=0.5, a1=0.05;
        const std::array<double,2> offset{{1.0,2.0}}, amplitude{{0.5,1.0}}, g{{1.0,0.3}};
        const std::array<std::array<double,3>,2> wave{{{M_PI,M_PI,M_PI},{1.3*M_PI,1.1*M_PI,0.9*M_PI}}};
        const std::array<std::array<double,3>,2> phase{{{0.3,0.5,0.7},{0.1,0.2,0.4}}};
        std::vector<Eigen::Matrix3d> D;     // the elements' rotated tensors, element x species
        const SRCDReactionDiffusion* p=nullptr;

        static Eigen::Matrix3d rotation()
        {
            const Eigen::Vector3d axis(Eigen::Vector3d(1.0,2.0,3.0)/std::sqrt(14.0));
            Eigen::Matrix3d K;
            K<<0.0,-axis(2),axis(1), axis(2),0.0,-axis(0), -axis(1),axis(0),0.0;
            return Eigen::Matrix3d::Identity()+std::sin(0.7)*K+(1.0-std::cos(0.7))*K*K;
        }
        static std::vector<Eigen::Matrix3d> crystal()
        {
            return {Eigen::Vector3d(1.0,1.0,0.1).asDiagonal(),Eigen::Matrix3d(1e-3*Eigen::Vector3d(1.0,1.0,4.0).asDiagonal())};
        }

        int species() const override { return 2; }

        double u(const int& s,const Eigen::Vector3d& x) const
        {
            double v(amplitude[s]);
            for(int i=0;i<3;++i) v*=std::sin(wave[s][i]*x(i)+phase[s][i]);
            return offset[s]+v;
        }
        Eigen::Matrix3d hessian(const int& s,const Eigen::Vector3d& x) const
        {
            double sn[3], cs[3];
            for(int i=0;i<3;++i) { sn[i]=std::sin(wave[s][i]*x(i)+phase[s][i]); cs[i]=std::cos(wave[s][i]*x(i)+phase[s][i]); }
            Eigen::Matrix3d H;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            {
                double v(amplitude[s]);
                if(i==j) { v*=-wave[s][i]*wave[s][i]*sn[i]; for(int l=0;l<3;++l) if(l!=i) v*=sn[l]; }
                else { v*=wave[s][i]*cs[i]*wave[s][j]*cs[j]; for(int l=0;l<3;++l) if(l!=i && l!=j) v*=sn[l]; }
                H(i,j)=v;
            }
            return H;
        }
        void rateOf(const double* c,double* rate,double* jac) const
        {
            rate[0]=-k*c[0]*c[1]-a0*c[0];
            rate[1]=-k*c[0]*c[1]-a1*c[1];
            if(!jac) return;
            jac[0]=-k*c[1]-a0; jac[1]=-k*c[0];
            jac[2]=-k*c[1];    jac[3]=-k*c[0]-a1;
        }
        // r(c) + f, f = -div(D grad u) - r(u) - g: the forcing that makes u the exact solution
        void evaluate(const int& element,const int&,const double* x,const double* c,double* rate,double* jac) const override
        {
            rateOf(c,rate,jac);
            const Eigen::Vector3d X(x[0],x[1],x[2]);
            const double us[2]={u(0,X),u(1,X)};
            double ru[2];
            rateOf(us,ru,nullptr);
            for(int s=0;s<2;++s)
            {
                const double div((D[static_cast<size_t>(element)*2+s].cwiseProduct(hessian(s,X))).sum());
                rate[s]+=-div-ru[s]-g[s];
            }
        }
    };

    void writeField(const std::string& path,const SRCDReactionDiffusion& p,const std::vector<double>& values)
    {
        std::ofstream out(path,std::ios::binary);
        for(int i=0;i<p.nodeCount;++i)
        {
            const std::uint64_t a(p.nodeKey[i].first), b(p.nodeKey[i].second);
            out.write(reinterpret_cast<const char*>(&a),sizeof(a));
            out.write(reinterpret_cast<const char*>(&b),sizeof(b));
            for(int s=0;s<p.n;++s)
            {
                const double v(values[static_cast<size_t>(i)*p.n+s]);
                out.write(reinterpret_cast<const char*>(&v),sizeof(v));
            }
        }
    }

    void report(std::ostream& out,const SRCDFastStepResult& r)
    {
        out<<"newton_iterations "<<r.iterations<<"\n";
        out<<"converged "<<(r.converged?1:0)<<"\n";
        out<<"errors"<<list(r.errors)<<"\n";
        out<<"residual_norms"<<list(r.residualNorms)<<"\n";
        out<<"gmres_iterations"<<list(r.linearIterations)<<"\n";
        out<<"gmres_calls"<<list(r.linearCalls)<<"\n";
        out<<"gmres_true_residuals"<<list(r.linearResiduals)<<"\n";
        out<<"gmres_estimates"<<list(r.linearEstimates)<<"\n";
        out<<"gmres_tolerances"<<list(r.linearTolerances)<<"\n";
        out<<"coarse_factorizations "<<r.coarseFactorizations<<"\n";
        out<<"coarse_lu "<<(r.coarseLU?1:0)<<"\n";
        out<<"floored "<<r.floored<<"\n";
        out<<"wall_s "<<number(r.wallSeconds)<<"\n";
    }

    std::vector<std::string> absorbingSets(const SRCDMesh& m)
    {
        std::vector<std::string> sets;
        for(const auto& set : m.faces) if(!set.second.empty() && m.absorbing(set.first)) sets.push_back(set.first);
        return sets;
    }
}

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDFastStep PARAMETER_FILE CASE_FILE OUTPUT_PREFIX"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> parameters(argv[1]);
        const SRCDKineticInputs inputs(SRCDKineticInputs::fromParameters(parameters));
        const std::vector<Run> runs(readRuns(argv[2]));
        const std::string prefix(argv[3]);
        std::ofstream out(prefix+".txt");
        for(const Run& run : runs)
        {
            out<<"run "<<run.name<<"\n";
            try
            {
                std::streambuf* const console(std::cout.rdbuf());
                std::ofstream quiet(prefix+"_"+run.name+".log");
                std::cout.rdbuf(quiet.rdbuf());                     // MoDELib's own messages go to the log
                const SRCDMesh mesh(run.mesh,srcdOuterFaces(run.outer));
                std::cout.rdbuf(console);
                const std::vector<std::string> absorbing(absorbingSets(mesh));
                if(run.kind=="srcd")
                {
                    SRCDKineticConditions cond;
                    cond.temperature=run.T;
                    cond.displacementRate=run.G;
                    cond.networkDensityMultiplier=run.s;
                    cond.hasPrismaticCascadePartition=run.cp>=0.0; cond.prismaticCascadePartition=run.cp>=0.0? run.cp : 0.0;
                    cond.hasPrismaticNucleusSize=run.mnuc>=0.0; cond.prismaticNucleusSize=run.mnuc>=0.0? run.mnuc : 0.0;
                    // the fast step's options (sec:split): the mobile block integrated, P13 off, P14 on (it acts on the
                    // immobile entries only), the closure of the parameter file
                    SRCDKineticOptions opt(SRCDKineticOptions::closureOf(parameters));
                    opt.mobileBlockFrozen=false; opt.grainBoundarySink=false; opt.boundaryLoopRemoval=true;
                    opt.thermalEmission=run.thermal; opt.basalChain=run.basal;
                    const std::array<double,SRCDState::size> pristine([&]{
                        std::array<double,SRCDState::size> y{};
                        const double density(inputs.grownInDensityAt(run.T));
                        y[SRCDState::index("rho_N")]=run.s==1.0? density : run.s*density;
                        return y;}());
                    const std::array<double,4> production(SRCDMobileReaction::production(inputs,cond,opt));
                    const std::array<double,4> fixedValues(SRCDMobileReaction::dirichletValues(inputs,cond,opt));
                    const SRCDReactionDiffusion problem(mesh,run.scale,SRCDMobileReaction::tensors(inputs,run.T),{},
                                                        std::vector<double>(production.begin(),production.end()),absorbing,
                                                        [&](const int& s,const Eigen::Vector3d&){ return fixedValues[s]; });
                    const SRCDMobileReaction reaction(problem,std::vector<std::array<double,SRCDState::size>>(problem.nodeCount,pristine),
                                                      inputs,cond,opt);
                    out<<"nodes "<<problem.nodeCount<<" free_nodes "<<problem.freeNodes<<" vertex_nodes "<<problem.vertexNodes
                       <<" elements "<<problem.elements.size()<<"\n";
                    out<<"volume_m3 "<<number(problem.volume())<<"\n";
                    out<<"production_per_s"<<list(std::vector<double>(production.begin(),production.end()))<<"\n";
                    out<<"dirichlet_values"<<list(std::vector<double>(fixedValues.begin(),fixedValues.end()))<<"\n";
                    const SRCDFastStepResult result(problem.solve(reaction,run.settings));
                    report(out,result);
                    std::vector<double> magnitude, boundary, all;
                    const std::vector<double> integral(problem.reactionIntegral(reaction,result.values,&magnitude));
                    problem.rowSums(reaction,result.values,boundary,all);
                    out<<"reaction_integral"<<list(integral)<<"\n";
                    out<<"reaction_magnitude"<<list(magnitude)<<"\n";
                    out<<"boundary_reaction"<<list(boundary)<<"\n";
                    out<<"all_rows"<<list(all)<<"\n";
                    writeField(prefix+"_"+run.name+".field",problem,result.values);
                }
                else if(run.kind=="manufactured")
                {
                    Manufactured reaction;
                    const std::vector<Eigen::Matrix3d> crystal(Manufactured::crystal());
                    const std::map<int,Eigen::Matrix3d> rotations{{1,Manufactured::rotation()}};
                    const SRCDReactionDiffusion problem(mesh,run.scale,crystal,rotations,{1.0,0.3},absorbing,
                                                        [&](const int& s,const Eigen::Vector3d& x){ return reaction.u(s,x); });
                    for(size_t m=0;m<problem.elements.size();++m)
                    {
                        const auto it(rotations.find(problem.elements[m].region));
                        const Eigen::Matrix3d R(it==rotations.end()? Eigen::Matrix3d::Identity() : it->second);
                        for(int s=0;s<2;++s) reaction.D.push_back(R*crystal[s]*R.transpose());
                    }
                    reaction.p=&problem;
                    out<<"nodes "<<problem.nodeCount<<" free_nodes "<<problem.freeNodes<<" vertex_nodes "<<problem.vertexNodes
                       <<" elements "<<problem.elements.size()<<"\n";
                    out<<"mean_edge "<<number(problem.meanEdge())<<"\n";
                    const SRCDFastStepResult result(problem.solve(reaction,run.settings));
                    report(out,result);
                    const std::vector<double> l2(problem.relativeL2Error(result.values,[&](const int& s,const Eigen::Vector3d& x){ return reaction.u(s,x); }));
                    out<<"l2_error"<<list(l2)<<"\n";
                }
                else throw std::invalid_argument("kind is srcd or manufactured, not "+run.kind);
            }
            catch(const std::exception& e)
            {
                out<<"failed "<<e.what()<<"\n";
            }
            out<<"end\n";
            out.flush();
        }
        return out.good()?0:1;
    }
    catch(const std::exception& e)
    {
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
