/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PRs 9 to 12, the march (manuscript sec:split, sec:slow, sec:S-average; include/SRCD/SRCDMarch.h), the size
// study's measures (sec:results-single-crystal, eq:mixture; include/SRCD/SRCDSizeMeasures.h), the loop realization
// (sec:loop-realization; include/SRCD/SRCDLoopRealization.h) and the polycrystal's rotated tensors
// (sec:results-polycrystal), for python/srcd/validation/validate_pr.py.
//
// Usage: SRCDMarch PARAMETER_FILE CASE_FILE OUTPUT_PREFIX
//
// The case file holds one or more runs, each a block of lines:
//
//   run NAME
//   kind march | construction | measures | realize | nodes
//                                       the march on the mesh; B25's construction on one material point (the mobile
//                                       root, then CVODE with the mobile block frozen, substep by substep); the
//                                       measures of written states; the loops of one written state; the node dump
//                                       alone (OUTPUT_PREFIX_NAME.nodes)
//   mesh PATH SCALE OUTER               the Gmsh file, its length unit in m, the outer faces (absorbing | reflecting)
//   conditions T G s cp mnuc kgb        K, dpa/s, the specimen (a negative cp or mnuc is "not given"), k^2_gb [1/m^2]
//                                       (P13, read on a closed crystal only)
//   switches THERMAL BASAL              the thermal emission and the basal chain, 0 or 1
//   march NSUB NFAST THETA DEDUP THREADS START
//                                       substeps per interval, the cadence, theta of eq:neighbor-average, the
//                                       deduplication's relative tolerance (none: every node its own case), OpenMP
//                                       threads (0: the default), warm | cold (each fast step's start)
//   slow RTOL ATOL MAXSTEPS             CVODE's controls of the slow step
//   fast TOL FFIRST FFACTOR FFLOOR      the fast step's tolerance and eq:forcing's terms (the rest at their defaults)
//   snapshots D1 D2 ...                 the snapshot doses (dpa), increasing; the schedule ends at the last
//   checkpoints yes | no                a checkpoint at every snapshot (OUTPUT_PREFIX_NAME_checkpoint_K.bin)
//   resume PATH                         continue from a checkpoint at one of the snapshots (optional)
//   states D1 D2 ...                    the snapshot doses whose nodal states are written (optional)
//   layer NM                            the interior's delta (d_A > delta): `interior_means` per snapshot (optional)
//   profiles BINS                       the boundary profiles in BINS bins of d_A per snapshot (optional)
//   rotations PATH                      per region its crystal-to-sample rotation (lines `REGION r11 ... r33`; a
//                                       polycrystal's grains: the diffusion tensors rotated, D = R D_c R^T)
//   distance_check no                   skip the brute-force check of the face-distance index (PR 9 holds it)
//   nodes yes                           the node dump OUTPUT_PREFIX_NAME.nodes (two uint64 of topology, three float64)
//   inputs PATH ...                     kind measures: one written state per snapshot; kind realize: the one state
//   shells E0 E1 ...                    kind measures: the shells' edges [nm] of the distance to the absorbing faces
//   mixtures D ...                      kind measures: the doses at which eq:mixture is written
//   seed SEED INDEX                     kind realize: the generator's seed (std::seed_seq{SEED, INDEX})
//   end
//
// The output OUTPUT_PREFIX.txt has, per run, `run NAME`, lines `name values...`, and `end` (or `failed MESSAGE`,
// `end`). Per snapshot: `snapshot K DOSE TIME`, `means` (the 43 volume means: the shape functions' exact integrals as
// weights), `mean_magnitudes` (sum |w_i y_i| / sum w_i per entry, the scale of the means' rounding), `visible` (tab:zry2-crystal-size's entries: the visible counts of the nodal mixture of eq:mixture over the
// whole crystal at the 2 nm cut, N_a [1/m^3], d_a [m], N_c, d_c), `habits` (B28's: every loop of the volume means'
// families, N_a, d_a, N_c, d_c). A nodal state asked for is OUTPUT_PREFIX_NAME_K.state:
// per node by MoDELib's node ID its topology as two little-endian uint64 and its 43 entries as float64.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDLoopObservables.h>
#include <SRCDMarch.h>
#include <SRCDParameters.h>
#include <SRCDSizeMeasures.h>
#include <SRCDLoopRealization.h>
#include <PrismaticLoopIndividualSpecification.h>
#include <FrankLoopsIndividualSpecification.h>
#include <map>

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
    std::string list(const T& v)
    {
        std::ostringstream s;
        for(const auto& x : v) s<<" "<<number(static_cast<double>(x));
        return s.str();
    }

    //! FNV-1a over a file's bytes: the identity of the parameter file and the mesh in a checkpoint.
    std::string fileHash(const std::string& path)
    {
        std::ifstream in(path,std::ios::binary);
        if(!in) throw std::runtime_error("cannot read "+path);
        std::uint64_t h(1469598103934665603ULL);
        const std::string bytes((std::istreambuf_iterator<char>(in)),std::istreambuf_iterator<char>());
        for(const char& c : bytes) { h^=static_cast<unsigned char>(c); h*=1099511628211ULL; }
        char buffer[20];
        std::snprintf(buffer,sizeof(buffer),"%016llx",static_cast<unsigned long long>(h));
        return buffer;
    }

    struct Run
    {
        std::string name, kind="march", mesh, outer, resume;
        double scale=1.0;
        double T=573.0, G=1e-7, s=1.0, cp=-1.0, mnuc=-1.0, kgb=0.0;
        bool thermal=true, basal=true, checkpoints=false;
        int nSub=2;
        SRCDMarchSettings settings;
        std::vector<double> snapshots, states;
        std::vector<std::string> inputs;           // kind measures: a march's nodal state per snapshot
        double layer=50.0;                         // kind measures: delta [nm]
        std::vector<double> shells, mixtures;      // kind measures: shell edges [nm]; the doses of eq:mixture
        std::uint32_t seed=20261125, seedSnapshot=0;   // kind realize: the generator's seed and snapshot index
        bool writeNodes=false;
        bool distanceCheck=true;            // `distance_check no`: skip the brute-force check of the face-distance index
        bool hasLayer=false;                       // a `layer` line: the march writes interior_means per snapshot
        int profileBins=0;                         // `profiles BINS`: the march and measures write the profiles
        std::string rotations;                     // `rotations PATH`: C2G per region (a polycrystal's grains)
        std::string line;   // the controls, for the checkpoints' identity (not the snapshots: a resumed run may go on to other doses)
    };

    std::vector<double> numbers(std::istringstream& ss)
    {
        std::vector<double> v;
        double x;
        while(ss>>x) v.push_back(x);
        ss.clear();
        return v;
    }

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
            if(key!="resume" && key!="states" && key!="checkpoints" && key!="snapshots") r->line+=line+"|";
            if(key=="kind") ss>>r->kind;
            else if(key=="mesh")
            {   // the identity holds the mesh's hash and its scale and faces, not where the file lies
                ss>>r->mesh>>r->scale>>r->outer;
                r->line.resize(r->line.size()-line.size()-1);
                r->line+="mesh "+number(r->scale)+" "+r->outer+"|";
            }
            else if(key=="conditions") ss>>r->T>>r->G>>r->s>>r->cp>>r->mnuc>>r->kgb;
            else if(key=="switches") { int a(0), b(0); ss>>a>>b; r->thermal=a!=0; r->basal=b!=0; }
            else if(key=="march")
            {
                std::string dedup, start;
                ss>>r->nSub>>r->settings.nFast>>r->settings.neighborAveraging>>dedup>>r->settings.threads>>start;
                r->settings.deduplicate=dedup!="none";
                if(r->settings.deduplicate) r->settings.deduplicationTolerance=std::stod(dedup);
                if(start!="warm" && start!="cold") throw std::invalid_argument("march: the start is warm or cold");
                r->settings.warm=start=="warm";
            }
            else if(key=="slow") ss>>r->settings.slow.rtol>>r->settings.slow.atol>>r->settings.slow.maxSteps;
            else if(key=="fast")
                ss>>r->settings.fast.tolerance>>r->settings.fast.forcingFirst>>r->settings.fast.forcingFactor>>r->settings.fast.forcingFloor;
            else if(key=="snapshots") r->snapshots=numbers(ss);
            else if(key=="states") r->states=numbers(ss);
            else if(key=="checkpoints") { std::string w; ss>>w; r->checkpoints=w=="yes"; }
            else if(key=="distance_check") { std::string w; ss>>w; r->distanceCheck=w!="no"; }
            else if(key=="resume") ss>>r->resume;
            else if(key=="inputs") { std::string w; while(ss>>w) r->inputs.push_back(w); ss.clear(); }
            else if(key=="layer") { ss>>r->layer; r->hasLayer=true; }
            else if(key=="profiles") ss>>r->profileBins;
            else if(key=="rotations") ss>>r->rotations;
            else if(key=="shells") r->shells=numbers(ss);
            else if(key=="mixtures") r->mixtures=numbers(ss);
            else if(key=="seed") ss>>r->seed>>r->seedSnapshot;
            else if(key=="nodes") { std::string w; ss>>w; r->writeNodes=w=="yes"; }
            else if(key=="end") { r=nullptr; continue; }
            else throw std::invalid_argument("unknown line "+key);
            if(ss.fail()) throw std::invalid_argument("run "+r->name+": the line `"+key+"` is short");
        }
        if(r) throw std::invalid_argument("the last run has no `end`");
        return runs;
    }

    std::vector<std::string> absorbingSets(const SRCDMesh& m)
    {
        std::vector<std::string> sets;
        for(const auto& set : m.faces) if(!set.second.empty() && m.absorbing(set.first)) sets.push_back(set.first);
        return sets;
    }

    //! tab:zry2-crystal-size's entries: the visible counts of the nodal mixture over the whole crystal, per habit.
    std::array<double,4> wholeCrystalVisible(const std::vector<SRCDMarch::Row>& y,const std::vector<double>& volumes,
                                             const SRCDKineticInputs& in)
    {
        std::array<double,4> v{};
        double total(0.0), counts[2]={0.0,0.0}, weighted[2]={0.0,0.0};
        const std::vector<int> habits[2]={SRCDLoopObservables::prismatic(),SRCDLoopObservables::basal()};
        for(size_t i=0;i<y.size();++i)
        {
            total+=volumes[i];
            const SRCDLoopObservables::Population pop(SRCDLoopObservables::population(y[i].data(),in));
            for(int h=0;h<2;++h)
            {
                const SRCDLoopObservables::Visible seen(SRCDLoopObservables::visible(pop,in,habits[h],2e-9));
                counts[h]+=volumes[i]*seen.density;
                weighted[h]+=volumes[i]*(seen.density*seen.diameter);
            }
        }
        for(int h=0;h<2;++h)
        {
            v[2*h]=counts[h]/total;
            v[2*h+1]=counts[h]>0.0? weighted[h]/counts[h] : 0.0;
        }
        return v;
    }

    //! B28's quantities (AIMMS's loop_populations.habit_totals): the families of the volume means, per habit the summed
    //! number density and the density-weighted mean diameter, every loop counted (no cut).
    std::array<double,4> habitTotals(const SRCDMarch::Row& means,const SRCDKineticInputs& in)
    {
        std::array<double,4> v{};
        const SRCDLoopObservables::Population pop(SRCDLoopObservables::population(means.data(),in));
        const std::vector<int> habits[2]={SRCDLoopObservables::prismatic(),SRCDLoopObservables::basal()};
        for(int h=0;h<2;++h)
        {
            double total(0.0), weighted(0.0);
            for(const int& k : habits[h]) { total+=pop.numberDensity[k]; weighted+=pop.numberDensity[k]*pop.meanDiameter[k]; }
            v[2*h]=total;
            v[2*h+1]=total>0.0? weighted/total : 0.0;
        }
        return v;
    }

    void writeState(const std::string& path,const SRCDReactionDiffusion& p,const std::vector<SRCDMarch::Row>& y)
    {
        std::ofstream out(path,std::ios::binary);
        for(int i=0;i<p.nodeCount;++i)
        {
            const std::uint64_t a(p.nodeKey[i].first), b(p.nodeKey[i].second);
            out.write(reinterpret_cast<const char*>(&a),sizeof(a));
            out.write(reinterpret_cast<const char*>(&b),sizeof(b));
            out.write(reinterpret_cast<const char*>(y[i].data()),sizeof(double)*SRCDMarch::N);
        }
    }

    //! A nodal state written by writeState, ordered as the problem's nodes (refused unless its node IDs are the mesh's).
    std::vector<SRCDMarch::Row> readState(const std::string& path,const SRCDReactionDiffusion& p)
    {
        std::ifstream in(path,std::ios::binary);
        if(!in) throw std::runtime_error("cannot read "+path);
        std::vector<SRCDMarch::Row> y(p.nodeCount);
        for(int i=0;i<p.nodeCount;++i)
        {
            std::uint64_t a(0), b(0);
            in.read(reinterpret_cast<char*>(&a),sizeof(a));
            in.read(reinterpret_cast<char*>(&b),sizeof(b));
            in.read(reinterpret_cast<char*>(y[i].data()),sizeof(double)*SRCDMarch::N);
            if(!in || a!=p.nodeKey[i].first || b!=p.nodeKey[i].second)
                throw std::runtime_error(path+" is not a state of this mesh (node "+std::to_string(i)+")");
        }
        if(in.peek()!=std::char_traits<char>::eof()) throw std::runtime_error(path+" holds more nodes than the mesh");
        return y;
    }

    //! `interior_means fraction m_1 ... m_43` (d_A > delta) and, with `profiles BINS`, the profiles: `profile_edges`,
    //! `profile_weight`, then per entry e `profile_raw e ...` and `profile_clipped e ...` (the bins' V_A-weighted means).
    void writeRegionsAndProfiles(std::ostream& out,const Run& run,const std::vector<SRCDMarch::Row>& y,
                                 const std::vector<double>& volumes,const std::vector<double>& d)
    {
        if(run.hasLayer)
        {
            double fraction(0.0);
            const SRCDMarch::Row m(SRCDSizeMeasures::regionMeans(y,volumes,[&](const size_t& i){ return d[i]*1e9>run.layer; },
                                                                  fraction));
            out<<"interior_means "<<number(fraction)<<list(m)<<"\n";
        }
        if(run.profileBins>0)
        {
            const std::vector<double> edges(SRCDSizeMeasures::profileEdges(d,run.profileBins));
            std::vector<double> weight;
            std::vector<SRCDMarch::Row> raw, clipped;
            SRCDSizeMeasures::profile(y,volumes,d,edges,weight,raw,clipped);
            out<<"profile_edges"<<list(edges)<<"\n";
            out<<"profile_weight"<<list(weight)<<"\n";
            for(int e=0;e<SRCDMarch::N;++e)
            {
                out<<"profile_raw "<<e;
                for(const auto& r : raw) out<<" "<<number(r[e]);
                out<<"\n"<<"profile_clipped "<<e;
                for(const auto& r : clipped) out<<" "<<number(r[e]);
                out<<"\n";
            }
        }
    }

    //! `rotations PATH`: lines `REGION r11 r12 r13 r21 ... r33`, C2G of each grain (D_grain = R D R^T).
    std::map<int,Eigen::Matrix3d> readRotations(const std::string& path)
    {
        std::map<int,Eigen::Matrix3d> R;
        if(path.empty()) return R;
        std::ifstream in(path);
        if(!in) throw std::runtime_error("cannot read the rotations "+path);
        int region;
        while(in>>region)
        {
            Eigen::Matrix3d m;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) if(!(in>>m(i,j))) throw std::runtime_error(path+": a short line");
            if((m*m.transpose()-Eigen::Matrix3d::Identity()).cwiseAbs().maxCoeff()>1e-12 || m.determinant()<0.0)
                throw std::runtime_error(path+": region "+std::to_string(region)+" is not a rotation");
            R[region]=m;
        }
        return R;
    }

    void regionLine(std::ostream& out,const std::string& tag,const SRCDSizeMeasures::Region& r)
    {
        out<<tag<<" "<<number(r.volumeFraction)<<" "<<r.nodes<<list(r.visible)<<"\n";
    }

    /*! kind measures (sec:results-single-crystal, SRCDSizeMeasures.h): per snapshot of `inputs`, the whole crystal,
     *  the interior (d_A > delta), the shells [low, high) of the distance to the absorbing faces, the same shells
     *  beside the prism and the basal faces of a box (nodes farther than delta from every other face), each
     *  `TAG fraction nodes N_a d_a N_c d_c`; and at the doses of `mixtures`, eq:mixture of the eight loop families over
     *  the interior and the whole crystal. */
    void measures(std::ostream& out,const Run& run,const SRCDReactionDiffusion& problem,const SRCDMarch& march,
                  const SRCDKineticInputs& inputs,const std::vector<double>& volumes)
    {
        if(run.inputs.size()!=run.snapshots.size()) throw std::invalid_argument("measures: one input state per snapshot");
        // The regions are selected in the study's arithmetic (the size study's postprocessing, which the bundle's
        // exporter repeats): the distances scaled to nm, d_nm = d * 1e9, compared with the edges in nm; the interior of
        // eq:mixture as !(d_nm * 1e-9 <= delta_nm * 1e-9). A node of a tensor grid lies exactly on a shell's edge, and
        // the comparison in m would put it in the other shell.
        const std::vector<double>& d(march.boundaryDistance());
        std::vector<double> dNm(d.size());
        for(size_t i=0;i<d.size();++i) dNm[i]=d[i]*1e9;
        std::vector<std::array<double,3>> x(problem.nodeCount);
        for(int i=0;i<problem.nodeCount;++i) for(int k=0;k<3;++k) x[i][k]=problem.nodePosition[i](k);
        std::vector<int> axis;
        std::vector<double> other;
        SRCDSizeMeasures::faceAxes(x,axis,other,1e9);
        out<<"layer_nm "<<number(run.layer)<<"\n";
        out<<"shells"<<list(run.shells)<<"\n";
        for(size_t k=0;k<run.snapshots.size();++k)
        {
            const std::vector<SRCDMarch::Row> y(readState(run.inputs[k],problem));
            out<<"snapshot "<<k+1<<" "<<number(run.snapshots[k])<<" "<<number(run.snapshots[k]/run.G)<<"\n";
            const std::vector<std::array<double,4>> seen(SRCDSizeMeasures::nodalVisible(y,inputs));
            regionLine(out,"whole",SRCDSizeMeasures::mixture(seen,volumes,[](const size_t&){ return true; }));
            regionLine(out,"interior",SRCDSizeMeasures::mixture(seen,volumes,[&](const size_t& i){ return dNm[i]>run.layer; }));
            for(size_t j=0;j+1<run.shells.size();++j)
            {
                const double low(run.shells[j]), high(run.shells[j+1]);
                const std::string range(" "+number(run.shells[j])+" "+number(run.shells[j+1]));
                const auto in=[&](const size_t& i){ return dNm[i]>=low && dNm[i]<high; };
                const SRCDSizeMeasures::Region all(SRCDSizeMeasures::mixture(seen,volumes,in));
                if(all.nodes) regionLine(out,"shell"+range,all);
                const SRCDSizeMeasures::Region prism(SRCDSizeMeasures::mixture(seen,volumes,
                    [&](const size_t& i){ return in(i) && other[i]>run.layer && axis[i]<2; }));
                if(prism.nodes) regionLine(out,"prism_shell"+range,prism);
                const SRCDSizeMeasures::Region basal(SRCDSizeMeasures::mixture(seen,volumes,
                    [&](const size_t& i){ return in(i) && other[i]>run.layer && axis[i]==2; }));
                if(basal.nodes) regionLine(out,"basal_shell"+range,basal);
            }
            writeRegionsAndProfiles(out,run,y,volumes,d);
            bool mixtures(false);
            for(const double& dose : run.mixtures) mixtures=mixtures || std::abs(dose-run.snapshots[k])<=1e-9*std::abs(dose);
            if(!mixtures) continue;
            for(const std::string region : {"interior","whole_crystal"})
            {
                for(const int& family : SRCDSizeMeasures::loopFamilies())
                {
                    const SRCDSizeMeasures::Distribution D(region=="interior"?
                        SRCDSizeMeasures::distribution(y,volumes,inputs,family,[&](const size_t& i){ return !(dNm[i]*1e-9<=run.layer*1e-9); }) :
                        SRCDSizeMeasures::distribution(y,volumes,inputs,family,[](const size_t&){ return true; }));
                    out<<"mixture "<<region<<" "<<SRCDSizeMeasures::familyName(family)<<" "<<number(D.total)<<" "<<D.nodes
                       <<" "<<D.populated<<"\n";
                    out<<"mixture_edges"<<list(D.edges)<<"\n";
                    out<<"mixture_density"<<list(D.density)<<"\n";
                    out<<"mixture_diameter"<<list(D.meanDiameter)<<"\n";
                    out<<"mixture_size"<<list(D.meanSize)<<"\n";
                }
            }
        }
    }

    /*! kind realize (sec:loop-realization, SRCDLoopRealization.h): the loops of the one state of `inputs`, seeded by
     *  `seed SEED INDEX`. Writes `family NAME expected count clipped integral mean_content scale not_accepted mean_size
     *  stored mean_diameter node_mean` per loop family, the table PREFIX_NAME_loops.csv and MoDELib's microstructure inputs:
     *  PREFIX_NAME_prismaticLoops.txt (type=PrismaticLoop: the a-loops, slipSystemIDs of the <a>{basal} systems
     *  0 to 5 of HEXlattice, +b1 -b1 +b2 -b2 +b3 -b3, an interstitial loop +b, a vacancy loop -b) and
     *  PREFIX_NAME_frankLoops.txt (type=FrankLoops: the c-loops on plane 0, 12 sides, the circumradius of the
     *  area-matched polygon; a perfect c-loop (b.n = c) is written with R sqrt 2 as a Frank loop (b.n = c/2), so that it
     *  stores the vacancies the field gave it); centers in units of b = a. */
    void realizeLoops(std::ostream& out,const Run& run,const SRCDReactionDiffusion& problem,const SRCDMarch& march,
                      const SRCDKineticInputs& inputs,const std::string& prefix)
    {
        typedef SRCDFamilyGeometry G;
        if(run.inputs.size()!=1 || run.snapshots.size()!=1) throw std::invalid_argument("realize: one input state and its dose");
        const std::vector<SRCDMarch::Row> y(readState(run.inputs[0],problem));
        std::map<int,SRCDLoopRealization::FamilyStatistics> stats;
        const std::vector<SRCDLoopRealization::Loop> loops(SRCDLoopRealization::realize(problem,y,march.nodeWeights(),inputs,
                                                                                        run.seed,run.seedSnapshot,stats,
                                                                                        readRotations(run.rotations)));
        out<<"seed "<<run.seed<<" "<<run.seedSnapshot<<"\n";
        for(const auto& pair : stats)
        {
            const auto& S(pair.second);
            out<<"family "<<SRCDSizeMeasures::familyName(pair.first)<<" "<<number(S.expectedCount)<<" "<<S.count<<" "
               <<number(S.clippedNegative)<<" "<<number(S.volumeIntegral)<<" "<<number(S.meanContent)<<" "<<number(S.sizeScale)
               <<" "<<S.notAccepted<<" "<<number(S.meanSize)<<" "<<number(S.storedDefects)<<" "<<number(S.meanDiameter)<<" "<<number(S.nodeMean)<<"\n";
        }
        std::ofstream csv(prefix+"_"+run.name+"_loops.csv");
        csv<<"family,is_vacancy,x_m,y_m,z_m,radius_m,size,nx,ny,nz,bx_m,by_m,bz_m,node,element\n";
        const double b(inputs.latticeA);
        std::ostringstream pIDs, pRadii, pSteps, pCenters, fIDs, fRadii, fSides, fCenters, fVacancy;
        long prismatic(0), frank(0);
        for(const auto& L : loops)
        {
            csv<<SRCDSizeMeasures::familyName(L.family)<<","<<(SRCDLoopRealization::isVacancy(L.family)?1:0);
            for(int k=0;k<3;++k) csv<<","<<number(L.center(k));
            csv<<","<<number(L.radius)<<","<<number(L.size);
            for(int k=0;k<3;++k) csv<<","<<number(L.normal(k));
            for(int k=0;k<3;++k) csv<<","<<number(L.burgers(k));
            csv<<","<<L.node<<","<<L.element<<"\n";
            const Eigen::Vector3d c(L.center/b);
            if(L.family==G::cf || L.family==G::cp)
            {
                const double R(L.family==G::cp? L.radius*std::sqrt(2.0) : L.radius);
                fIDs<<" 0"; fSides<<" 12"; fVacancy<<" 1";
                fRadii<<" "<<number(SRCDLoopRealization::polygonCircumradius(R,12));
                fCenters<<(frank? "\n" : "")<<number(c(0))<<" "<<number(c(1))<<" "<<number(c(2));
                ++frank;
            }
            else
            {
                const int base(L.family==G::a1 || L.family==G::a1v? 0 : (L.family==G::a2 || L.family==G::a2v? 2 : 4));
                pIDs<<" "<<base+(SRCDLoopRealization::isVacancy(L.family)?1:0);
                pRadii<<" "<<number(L.radius); pSteps<<" 0";
                pCenters<<(prismatic? "\n" : "")<<number(c(0))<<" "<<number(c(1))<<" "<<number(c(2));
                ++prismatic;
            }
        }
        std::ofstream pf(prefix+"_"+run.name+"_prismaticLoops.txt");
        pf<<"type=PrismaticLoop;\nstyle=individual;\nslipSystemIDs="<<pIDs.str()<<";\nloopRadii_SI="<<pRadii.str()
          <<"; [m]\nglideSteps="<<pSteps.str()<<"; [b]\nloopCenters="<<pCenters.str()<<"; [b]\n";
        std::ofstream ff(prefix+"_"+run.name+"_frankLoops.txt");
        ff<<"type=FrankLoops;\nstyle=individual;\nplaneIDs="<<fIDs.str()<<";\nloopRadii_SI="<<fRadii.str()<<"; [m]\nloopSides="
          <<fSides.str()<<";\nloopCenters="<<fCenters.str()<<"; [b]\nisVacancyLoop="<<fVacancy.str()<<";\n";
        pf.close();
        ff.close();
        out<<"loops "<<loops.size()<<" prismatic "<<prismatic<<" frank "<<frank<<"\n";
        // the two files read back through MoDELib's own specifications, as microstructureGenerator reads these types
        const PrismaticLoopIndividualSpecification P(prefix+"_"+run.name+"_prismaticLoops.txt");
        const FrankLoopsIndividualSpecification F(prefix+"_"+run.name+"_frankLoops.txt");
        double moved(0.0);
        long k(0), j(0);
        for(const auto& L : loops)
        {
            const Eigen::Vector3d c(L.center/b);
            if(L.family==G::cf || L.family==G::cp)
            {
                if(j<F.loopCenters.rows()) moved=std::max(moved,(F.loopCenters.row(j).transpose()-c).norm()/c.norm());
                ++j;
            }
            else
            {
                if(k<P.loopCenters.rows()) moved=std::max(moved,(P.loopCenters.row(k).transpose()-c).norm()/c.norm());
                ++k;
            }
        }
        out<<"read_back prismatic "<<P.slipSystemIDs.size()<<" "<<P.loopRadii.size()<<" "<<P.loopCenters.rows()<<" "
           <<P.glideSteps.size()<<" frank "<<F.planeIDs.size()<<" "<<F.loopRadii.size()<<" "<<F.loopCenters.rows()<<" "
           <<F.loopSides.size()<<" "<<F.isVacancyLoop.size()<<" centers_relative "<<number(moved)<<"\n";
    }

    void fastRecord(std::ostream& out,const std::string& tag,const SRCDFastStepRecord& r)
    {
        out<<tag<<"_newton "<<r.newtonIterations<<"\n";
        out<<tag<<"_gmres"<<list(r.gmresIterations)<<"\n";
        out<<tag<<"_errors"<<list(r.errors)<<"\n";
        out<<tag<<"_converged "<<(r.converged?1:0)<<"\n";
    }
}

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDMarch PARAMETER_FILE CASE_FILE OUTPUT_PREFIX"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> parameters(argv[1]);
        const SRCDKineticInputs inputs(SRCDKineticInputs::fromParameters(parameters));
        const std::string parameterHash(fileHash(argv[1]));
        const std::vector<Run> runs(readRuns(argv[2]));
        const std::string prefix(argv[3]);
        std::ofstream out(prefix+".txt");
        for(const Run& run : runs)
        {
            out<<"run "<<run.name<<"\n";
            try
            {
                if(run.snapshots.empty()) throw std::invalid_argument("no snapshots");
                const auto started(std::chrono::steady_clock::now());
                std::streambuf* const console(std::cout.rdbuf());
                std::ofstream quiet(prefix+"_"+run.name+".log");
                std::cout.rdbuf(quiet.rdbuf());
                const SRCDMesh mesh(run.mesh,srcdOuterFaces(run.outer));
                std::cout.rdbuf(console);
                const std::vector<std::string> absorbing(absorbingSets(mesh));
                SRCDKineticConditions cond;
                cond.temperature=run.T;
                cond.networkDensityMultiplier=run.s;
                cond.hasPrismaticCascadePartition=run.cp>=0.0; cond.prismaticCascadePartition=run.cp>=0.0? run.cp : 0.0;
                cond.hasPrismaticNucleusSize=run.mnuc>=0.0; cond.prismaticNucleusSize=run.mnuc>=0.0? run.mnuc : 0.0;
                // the march's options (AIMMS's options(faces)): P14 on; on a closed crystal P13 at k^2_gb, which an
                // absorbing crystal leaves off (its faces are the sink)
                SRCDKineticOptions opt(SRCDKineticOptions::closureOf(parameters));
                opt.boundaryLoopRemoval=true;
                opt.grainBoundarySink=absorbing.empty();
                cond.grainBoundarySinkStrength=absorbing.empty()? run.kgb : 0.0;
                opt.thermalEmission=run.thermal; opt.basalChain=run.basal;
                SRCDMarch::Row pristine{};
                const double density(inputs.grownInDensityAt(run.T));
                pristine[SRCDState::index("rho_N")]=run.s==1.0? density : run.s*density;
                const SRCDDoseSchedule schedule(SRCDDoseSchedule::irradiation(run.G,run.snapshots.back()));
                cond.displacementRate=run.G;
                const std::array<double,4> fixedValues(SRCDMobileReaction::dirichletValues(inputs,cond,opt));
                const std::array<double,4> production(SRCDMobileReaction::production(inputs,cond,opt));
                const std::map<int,Eigen::Matrix3d> rotations(readRotations(run.rotations));
                SRCDReactionDiffusion problem(mesh,run.scale,SRCDMobileReaction::tensors(inputs,run.T),rotations,
                                              std::vector<double>(production.begin(),production.end()),absorbing,
                                              [&](const int& s,const Eigen::Vector3d&){ return fixedValues[s]; });
                std::vector<SRCDMarch::Row> state(problem.nodeCount,pristine);
                SRCDMarch march(problem,state,inputs,cond,opt,schedule,run.settings);
                std::vector<double> times(1,0.0), doses(1,0.0);
                for(const double& d : run.snapshots) { doses.push_back(d); times.push_back(d/run.G); }   // one segment: t = gamma / G
                const std::vector<double> volumes(march.nodeVolumes());
                out<<"nodes "<<problem.nodeCount<<" free_nodes "<<problem.freeNodes<<" vertex_nodes "<<problem.vertexNodes
                   <<" elements "<<problem.elements.size()<<"\n";
                out<<"threads "<<march.threads()<<"\n";
                out<<"production_per_s"<<list(march.production())<<"\n";
                out<<"volume_m3 "<<number(problem.volume())<<"\n";
                if(run.writeNodes || run.kind=="nodes")
                {   // per node: its topology as two little-endian uint64 and its position [m] as three float64
                    std::ofstream nodes(prefix+"_"+run.name+".nodes",std::ios::binary);
                    for(int i=0;i<problem.nodeCount;++i)
                    {
                        const std::uint64_t a(problem.nodeKey[i].first), b(problem.nodeKey[i].second);
                        nodes.write(reinterpret_cast<const char*>(&a),sizeof(a));
                        nodes.write(reinterpret_cast<const char*>(&b),sizeof(b));
                        for(int k=0;k<3;++k) nodes.write(reinterpret_cast<const char*>(&problem.nodePosition[i](k)),sizeof(double));
                    }
                }
                if(run.kind=="nodes")
                {   // the node dump alone (a state written in another code's order is mapped onto it by position)
                    out<<"end\n";
                    continue;
                }
                if(run.kind=="realize")
                {
                    realizeLoops(out,run,problem,march,inputs,prefix);
                    out<<"wall_s "<<number(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count())<<"\n";
                    out<<"end\n";
                    continue;
                }
                if(run.kind=="measures")
                {
                    measures(out,run,problem,march,inputs,volumes);
                    out<<"wall_s "<<number(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count())<<"\n";
                    out<<"end\n";
                    continue;
                }
                if(!problem.absorbingFaces.empty() && run.distanceCheck)
                {   // the face-distance index (copied from AIMMS) against the loop over every absorbing triangle
                    std::vector<std::array<double,3>> x(problem.nodeCount);
                    for(int i=0;i<problem.nodeCount;++i) for(int k=0;k<3;++k) x[i][k]=problem.nodePosition[i](k);
                    const std::vector<double>& d(march.boundaryDistance());
                    double worst(0.0), largest(0.0);
                    for(int i=0;i<problem.nodeCount;++i)
                    {
                        const double brute(nearestFaceDistanceBruteForce(x[i],x,problem.absorbingFaces));
                        worst=std::max(worst,std::abs(d[i]-brute));
                        largest=std::max(largest,brute);
                    }
                    out<<"absorbing_faces "<<problem.absorbingFaces.size()<<"\n";
                    out<<"distance_check "<<number(worst)<<" "<<number(largest)<<"\n";
                }
                const auto snapshot=[&](const size_t& k)
                {
                    out<<"snapshot "<<k<<" "<<number(doses[k])<<" "<<number(times[k])<<"\n";
                    const SRCDMarch::Row means(march.volumeMeans());
                    out<<"means"<<list(means)<<"\n";
                    out<<"mean_magnitudes"<<list(march.volumeMeanMagnitudes())<<"\n";
                    out<<"habits"<<list(habitTotals(means,inputs))<<"\n";
                    out<<"visible"<<list(wholeCrystalVisible(state,volumes,inputs))<<"\n";
                    writeRegionsAndProfiles(out,run,state,volumes,march.boundaryDistance());
                    for(const double& d : run.states)
                        if(d==doses[k]) writeState(prefix+"_"+run.name+"_"+std::to_string(k)+".state",problem,state);
                    out.flush();
                };

                if(run.kind=="construction")
                {   // B25: one material point, the mobile root then CVODE with the mobile block frozen, per substep
                    SRCDMarch::Row point(pristine);
                    const auto root=[&](const double& t)
                    {
                        const std::array<double,4> r(march.mobileRootOf(point,t));
                        for(int m=0;m<4;++m) point[m]=r[m];
                    };
                    root(0.0);
                    SRCDKineticConditions c(cond);
                    c.boundaryDistance=std::numeric_limits<double>::infinity();
                    SRCDKineticOptions slow(opt);
                    slow.mobileBlockFrozen=true;
                    for(SRCDMarch::Row& row : state) row=point;
                    snapshot(0);
                    for(size_t k=0;k+1<times.size();++k)
                    {
                        const auto& block(SRCDState::blocks[SRCDState::accumulators]);
                        for(int e=block.first;e<block.second;++e) point[e]=0.0;
                        const double step((times[k+1]-times[k])/run.nSub);
                        for(int j=0;j<run.nSub;++j)
                        {
                            const double a(j==0? times[k] : times[k]+j*step);
                            const double b(j+1==run.nSub? times[k+1] : times[k]+(j+1)*step);
                            root(a);
                            SRCDMeanField integrator(inputs,c,slow,schedule,point,run.settings.slow,a);
                            integrator.advanceTo(b);
                            for(int e=0;e<SRCDMarch::N;++e) point[e]=integrator.state()[e];
                        }
                        for(SRCDMarch::Row& row : state) row=point;
                        snapshot(k+1);
                    }
                    out<<"wall_s "<<number(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count())<<"\n";
                    out<<"end\n";
                    continue;
                }
                if(run.kind!="march") throw std::invalid_argument("kind is march, construction, measures, realize or nodes");

                std::ostringstream identity;
                identity<<"parameters "<<parameterHash<<" mesh "<<fileHash(run.mesh)<<" controls "<<run.line;
                size_t first(0);
                if(!run.resume.empty())
                {
                    const SRCDMarch::Checkpoint c(march.readCheckpoint(run.resume,identity.str()));
                    size_t found(times.size());
                    for(size_t k=0;k<times.size();++k) if(std::abs(times[k]-c.time)<=1e-12*std::max(1.0,std::abs(times[k]))) found=k;
                    if(found==times.size())
                        throw std::invalid_argument("the checkpoint's time "+number(c.time)+" s is not a snapshot of this run");
                    first=found;
                    out<<"resumed_from "<<run.resume<<" "<<first<<" counter "<<march.counter<<"\n";
                }
                else
                {   // the first fast step, on the seed: from the pure-diffusion solution, or on a closed crystal from
                    // the quasi-steady root of every node
                    if(!march.absorbing()) out<<"seed_mobile_root_newton "<<march.seedMobile(0.0)<<"\n";
                    fastRecord(out,"seed",march.fastStep(0.0,!march.absorbing()));
                }
                snapshot(first);
                for(size_t k=first;k+1<times.size();++k)
                {
                    const std::vector<SRCDSubstepRecord> records(march.advanceInterval(times[k],times[k+1],run.nSub));
                    snapshot(k+1);
                    out<<"substeps";
                    for(const SRCDSubstepRecord& r : records) out<<" "<<r.counter<<(r.fast?"f":"s");
                    out<<"\n";
                    if(run.checkpoints)
                        march.writeCheckpoint(prefix+"_"+run.name+"_checkpoint_"+std::to_string(k+1)+".bin",times[k+1],
                                              doses[k+1],static_cast<long>(k+1),identity.str());
                }
                std::vector<int> newton, gmres, integrated, deduplicated, failedFirst, fitted, failed, averaged;
                std::vector<long> floored, cvode;
                for(const SRCDFastStepRecord& r : march.fastRecords) { newton.push_back(r.newtonIterations); gmres.push_back(r.gmresTotal); }
                double slowWall(0.0), fastWall(0.0);
                for(const SRCDFastStepRecord& r : march.fastRecords) fastWall+=r.wallSeconds;
                for(const SRCDSlowStepRecord& r : march.slowRecords)
                {
                    integrated.push_back(r.integrated); deduplicated.push_back(r.deduplicated);
                    failedFirst.push_back(r.failedFirst); fitted.push_back(r.profileFitted); failed.push_back(r.failed);
                    averaged.push_back(r.averaged); floored.push_back(r.floored); cvode.push_back(r.cvodeSteps);
                    slowWall+=r.wallSeconds;
                }
                out<<"fast_newton"<<list(newton)<<"\n";
                out<<"fast_gmres"<<list(gmres)<<"\n";
                out<<"slow_integrated"<<list(integrated)<<"\n";
                out<<"slow_deduplicated"<<list(deduplicated)<<"\n";
                out<<"slow_failed_first"<<list(failedFirst)<<"\n";
                out<<"slow_profile_fitted"<<list(fitted)<<"\n";
                out<<"slow_failed"<<list(failed)<<"\n";
                out<<"slow_averaged"<<list(averaged)<<"\n";
                out<<"slow_floored"<<list(floored)<<"\n";
                out<<"slow_cvode_steps"<<list(cvode)<<"\n";
                out<<"counters "<<march.counter<<" "<<march.fastSteps<<" "<<march.slowSteps<<"\n";
                out<<"fast_wall_s "<<number(fastWall)<<"\n";
                out<<"slow_wall_s "<<number(slowWall)<<"\n";
                out<<"wall_s "<<number(std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count())<<"\n";
            }
            catch(const std::exception& e)
            {
                out<<"failed "<<e.what()<<"\n";
            }
            out<<"end\n";
            out.flush();
        }
        return 0;
    }
    catch(const std::exception& e)
    {
        std::cerr<<"SRCDMarch: "<<e.what()<<std::endl;
        return 1;
    }
}
