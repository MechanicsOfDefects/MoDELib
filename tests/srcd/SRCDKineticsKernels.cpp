/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 5: evaluates the kinetics (the rate kernels, the right-hand side on the reduced reaction graph and its
// Jacobian) for python/srcd/validation/validate_pr.py, one request a line, one answer a line (numbers as %.17g). The
// kernel inputs are read from a parameter file of Library/SRCD/ (SRCDKineticInputs::fromParameters).
//
// Usage: SRCDKineticsKernels PARAMETER_FILE REQUEST_FILE OUTPUT_FILE
//
// Every request but `info` and `set` names its options and conditions, then the 43 entries of the state:
//
//   OP OPTIONS T G d k2gb s grad_flag g_v g_i g_2i g_3i cp qcp mnuc | c_0 ... c_42
//
// OPTIONS is a word of six letters, each 0 or 1: mobile block frozen, grain-boundary sink, boundary loop removal,
// thermal emission, basal chain, smooth closure (the closure's floor and activation are the file's). cp, qcp and mnuc
// are the prismatic cascade partition, its activation energy and nucleus size of eq:cascade-fraction-specimen and
// eq:nucleus-size-material; a negative value is "not given".
//
//   info                      -> the derived inputs: m_min (10), m_dis (10), the gates col bcol coal
//   set NAME VALUE            -> changes one kernel input of this run (migration_split_<species>); answers "ok"
//   rhs ...                   -> the derivative (43), the edge rates (142), the ledger rates and scales (4), the
//                                inventory rate, its open part and its scale (3)
//   process ...               -> the process contributions, 16 x 43, process-major
//   jacobian ...              -> the derivative (43), then d f_i / d c_j (43 x 35, row-major)
//   b06 ...                   -> B06's measure of the Jacobian against fourth-order central differences (step
//                                1e-5 |x_j|): the worst row-relative error and its (row, column), the worst
//                                entry-relative error above the floor 3e-4 and its (row, column), the entries above
//                                the floor, the unknowns skipped (x_j = 0)
//   march SCHEME DT STEPS EVERY OPTIONS ... | state
//                             -> fixed steps (SCHEME euler or heun, the state accumulated with compensated summation);
//                                the state every EVERY steps (rows of 43), then the largest per-step ledger residuals
//                                |w_s^T f| / sum |w_s,i f_i| (2) and inventory residual, then 1 if finite

#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDParameters.h>
#include <SRCDRightHandSide.h>

using namespace model;
typedef SRCDRightHandSide RHS;

namespace
{
    std::string number(const double& x)
    {
        char buffer[40];
        std::snprintf(buffer,sizeof(buffer),"%.17g",x);
        return buffer;
    }

    void append(std::string& s,const double& x)
    {
        if(!s.empty()) s+=" ";
        s+=number(x);
    }

    struct Request
    {
        SRCDKineticOptions options;
        SRCDKineticConditions conditions;
        std::array<double,SRCDState::size> state{};
    };

    Request readRequest(std::istringstream& ss,const SRCDParameters<3>& p)
    {
        Request r;
        std::string word;
        ss>>word;
        if(word.size()!=6) throw std::invalid_argument("OPTIONS is six letters 0 or 1, not "+word);
        r.options=SRCDKineticOptions::closureOf(p);
        r.options.mobileBlockFrozen=word[0]=='1';
        r.options.grainBoundarySink=word[1]=='1';
        r.options.boundaryLoopRemoval=word[2]=='1';
        r.options.thermalEmission=word[3]=='1';
        r.options.basalChain=word[4]=='1';
        r.options.smoothClosure=word[5]=='1';
        SRCDKineticConditions& c(r.conditions);
        double flag(0.0), cp(0.0), qcp(0.0), mnuc(0.0);
        ss>>c.temperature>>c.displacementRate>>c.boundaryDistance>>c.grainBoundarySinkStrength
          >>c.networkDensityMultiplier>>flag;
        for(double& g : c.boundaryGradient) ss>>g;
        c.hasBoundaryGradient=flag!=0.0;
        ss>>cp>>qcp>>mnuc;
        c.hasPrismaticCascadePartition=cp>=0.0; c.prismaticCascadePartition=cp>=0.0? cp : 0.0;
        c.hasPrismaticCascadeActivationEnergy=qcp>=0.0; c.prismaticCascadeActivationEnergy=qcp>=0.0? qcp : 0.0;
        c.hasPrismaticNucleusSize=mnuc>=0.0; c.prismaticNucleusSize=mnuc>=0.0? mnuc : 0.0;
        ss>>word;
        if(word!="|") throw std::invalid_argument("expected | before the state");
        for(double& x : r.state) ss>>x;
        if(ss.fail()) throw std::invalid_argument("the request is short");
        return r;
    }

    //! Kahan's compensated sum of an increment into the state (B04's round-off is that of the right-hand side).
    struct CompensatedState
    {
        std::array<double,SRCDState::size> value{}, carry{};
        void add(const int& k,const double& increment)
        {
            const double y(increment-carry[k]);
            const double t(value[k]+y);
            carry[k]=(t-value[k])-y;
            value[k]=t;
        }
    };

    struct Residuals
    {
        std::array<double,2> ledger{};
        double inventory=0.0;
        void update(const RHS::Record<double>& r)
        {
            for(int s=0;s<2;++s)
            {
                if(r.ledgerScale[s]>0.0) ledger[s]=std::max(ledger[s],std::abs(r.ledgerRate[s])/r.ledgerScale[s]);
            }
            if(r.hostInventoryScale>0.0)
            {
                inventory=std::max(inventory,std::abs(r.hostInventoryRate-r.sourceSinkInventoryRate)/r.hostInventoryScale);
            }
        }
    };

    std::string march(std::istringstream& ss,const SRCDParameters<3>& p,const SRCDKineticInputs& in)
    {
        std::string scheme;
        double dt(0.0);
        long steps(0), every(0);
        ss>>scheme>>dt>>steps>>every;
        if(scheme!="euler" && scheme!="heun") throw std::invalid_argument("SCHEME is euler or heun");
        if(!(dt>0.0) || steps<1 || every<1) throw std::invalid_argument("DT, STEPS and EVERY are positive");
        const Request r(readRequest(ss,p));
        r.conditions.check(in);
        const int N(SRCDState::size);
        CompensatedState x;
        x.value=r.state;
        Residuals residuals;
        std::string out;
        for(const double& v : x.value) append(out,v);
        bool finite(true);
        std::array<double,SRCDState::size> f1, f2, y;
        RHS::Record<double> record;
        for(long step=1;step<=steps && finite;++step)
        {
            RHS::evaluate<double>(x.value.data(),f1.data(),in,r.conditions,r.options,&record);
            residuals.update(record);
            if(scheme=="euler")
            {
                for(int k=0;k<N;++k) x.add(k,dt*f1[k]);
            }
            else
            {
                for(int k=0;k<N;++k) y[k]=x.value[k]+dt*f1[k];
                RHS::evaluate<double>(y.data(),f2.data(),in,r.conditions,r.options,&record);
                residuals.update(record);
                for(int k=0;k<N;++k) x.add(k,0.5*dt*(f1[k]+f2[k]));
            }
            for(const double& v : x.value) finite=finite && std::isfinite(v);
            if(step%every==0) for(const double& v : x.value) append(out,v);
        }
        append(out,residuals.ledger[0]);
        append(out,residuals.ledger[1]);
        append(out,residuals.inventory);
        append(out,finite? 1.0 : 0.0);
        return out;
    }

    std::string answer(const SRCDParameters<3>& p,SRCDKineticInputs& in,const std::string& line)
    {
        std::istringstream ss(line);
        std::string op;
        ss>>op;
        std::string out;
        if(op=="info")
        {
            for(const double& m : in.mMin) append(out,m);
            for(const double& m : in.mDis) append(out,m);
            append(out,in.gates.col.gate);
            append(out,in.gates.bcol.gate);
            append(out,in.gates.coal.gate);
            return out;
        }
        if(op=="set")
        {
            std::string name;
            double value(0.0);
            ss>>name>>value;
            for(int m=0;m<SRCDSpecies::size;++m)
            {
                if(name=="migration_split_"+SRCDSpecies::names[m])
                {
                    in.migrationSplit[m]=value;
                    return "ok";
                }
            }
            throw std::invalid_argument("set: no input "+name+" may be changed");
        }
        if(op=="march") return march(ss,p,in);
        const Request r(readRequest(ss,p));
        r.conditions.check(in);
        if(op=="rhs" || op=="process")
        {
            std::array<double,SRCDState::size> f;
            RHS::Record<double> record;
            RHS::evaluate<double>(r.state.data(),f.data(),in,r.conditions,r.options,&record);
            if(op=="process")
            {
                for(const auto& row : record.processContribution) for(const double& v : row) append(out,v);
                return out;
            }
            for(const double& v : f) append(out,v);
            for(const double& v : record.edgeRate) append(out,v);
            for(int s=0;s<2;++s) append(out,record.ledgerRate[s]);
            for(int s=0;s<2;++s) append(out,record.ledgerScale[s]);
            append(out,record.hostInventoryRate);
            append(out,record.sourceSinkInventoryRate);
            append(out,record.hostInventoryScale);
            return out;
        }
        if(op=="b06")
        {
            // B06's measure (AIMMS's test_jacobian.py, written again): per unknown j the step h_j = 1e-5 |x_j| and the
            // central difference Richardson-extrapolated to fourth order, (4 D(h) - D(2h)) / 3; per row the scale
            // s_i = max(|f_i|, max_j |J_ij| |x_j|, max_j |FD_ij| |x_j|); the row-relative error |J - FD| |x_j| / s_i
            // over every entry and the entry-relative error |J - FD| / |J| where |J_ij| |x_j| >= 3e-4 s_i.
            constexpr int N(SRCDState::size), U(SRCDState::unknowns);
            constexpr double relativeStep(1e-5), floor(3e-4);
            std::array<double,N> f;
            const auto J(RHS::jacobian(r.state.data(),in,r.conditions,r.options,&f));
            std::vector<double> FD(N*U,0.0);
            std::array<double,N> x, fp1, fm1, fp2, fm2;
            int skipped(0);
            for(int j=0;j<U;++j)
            {
                const double h(relativeStep*std::abs(r.state[j]));
                if(!(h>0.0))
                {
                    ++skipped;
                    continue;
                }
                const auto at=[&](const double& delta,std::array<double,N>& out)
                {
                    x=r.state;
                    x[j]+=delta;
                    RHS::evaluate<double>(x.data(),out.data(),in,r.conditions,r.options);
                };
                at(h,fp1); at(-h,fm1); at(2.0*h,fp2); at(-2.0*h,fm2);
                for(int i=0;i<N;++i)
                {
                    const double d1((fp1[i]-fm1[i])/(2.0*h));
                    const double d2((fp2[i]-fm2[i])/(4.0*h));
                    FD[i*U+j]=(4.0*d1-d2)/3.0;
                }
            }
            double worstRow(0.0), worstEntry(0.0);
            int rowI(-1), rowJ(-1), entryI(-1), entryJ(-1);
            long above(0);
            for(int i=0;i<N;++i)
            {
                double scale(std::abs(f[i]));
                for(int j=0;j<U;++j)
                {
                    const double xj(std::abs(r.state[j]));
                    scale=std::max(scale,std::max(std::abs(J[i*U+j])*xj,std::abs(FD[i*U+j])*xj));
                }
                if(!(scale>0.0)) scale=1.0;
                for(int j=0;j<U;++j)
                {
                    const double xj(std::abs(r.state[j]));
                    const double difference(std::abs(J[i*U+j]-FD[i*U+j]));
                    const double row(difference*xj/scale);
                    if(row>worstRow) { worstRow=row; rowI=i; rowJ=j; }
                    if(std::abs(J[i*U+j])*xj>=floor*scale)
                    {
                        ++above;
                        const double entry(difference/std::abs(J[i*U+j]));
                        if(entry>worstEntry) { worstEntry=entry; entryI=i; entryJ=j; }
                    }
                }
            }
            for(const double& v : {worstRow,double(rowI),double(rowJ),worstEntry,double(entryI),double(entryJ),
                                   double(above),double(skipped)}) append(out,v);
            return out;
        }
        if(op=="jacobian")
        {
            std::array<double,SRCDState::size> f;
            const auto J(RHS::jacobian(r.state.data(),in,r.conditions,r.options,&f));
            for(const double& v : f) append(out,v);
            for(const double& v : J) append(out,v);
            return out;
        }
        throw std::invalid_argument("unknown request "+op);
    }
}

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDKineticsKernels PARAMETER_FILE REQUEST_FILE OUTPUT_FILE"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> parameters(argv[1]);
        SRCDKineticInputs inputs(SRCDKineticInputs::fromParameters(parameters));
        std::ifstream in(argv[2]);
        std::ofstream out(argv[3]);
        std::string line;
        std::size_t count(0);
        while(std::getline(in,line))
        {
            ++count;
            if(line.empty()) continue;
            try
            {
                out<<answer(parameters,inputs,line)<<"\n";
            }
            catch(const std::exception& e)
            {
                std::cerr<<"request "<<count<<": "<<e.what()<<std::endl;
                return 1;
            }
        }
        return out.good()?0:1;
    }
    catch(const std::exception& e)
    {
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
