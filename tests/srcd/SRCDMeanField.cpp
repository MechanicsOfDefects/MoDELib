/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 6: integrates the mean field (SRCDMeanField, sec:surrogate) for python/srcd/validation/validate_pr.py. The
// kernel inputs are read from a parameter file of Library/SRCD/ (SRCDKineticInputs::fromParameters).
//
// Usage: SRCDMeanField PARAMETER_FILE CASE_FILE OUTPUT_FILE
//
// The case file holds one or more runs, each a block of lines:
//
//   run NAME
//   options WORD                        six letters 0 or 1, as SRCDKineticsKernels reads them (the mean field: 010111)
//   conditions T k2gb s cp qcp mnuc     a negative cp, qcp or mnuc is "not given"
//   schedule G_1 END_1 [G_2 END_2 ...]  the dose schedule's segments, END in s
//   settings RTOL ATOL MAX_STEPS MAX_ORDER
//   initial pristine | c_0 ... c_42     pristine: every entry 0 but rho_N = s rho_N^0(T) (eq:rhoN0-T, eq:rhoN0-group)
//   outputs t_1 t_2 ...                 ascending output times, s
//   cut D_CUT_NM                        the visibility cut of eq:visible-observables, nm
//   end
//
// The output file has, for each run, the line `run NAME`, then per output time (the initial state first, at t = 0)
//
//   state t dose c_0 ... c_42
//   habits t N_pris d_pris N_bas d_bas              eq:visible-observables at the cut (m^-3, m)
//   families t N_0 ... N_9 d_0 ... d_9 D_0 ... D_9  number densities, mean diameters (2 R or the base edge), widths
//
// then `statistics` with the counters of SRCDMeanFieldStatistics (names and values alternating), and `end`. A run that
// fails writes `failed MESSAGE` and `end`, with the states reached up to the failure.

#include <array>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDLoopObservables.h>
#include <SRCDMeanField.h>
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

    struct Run
    {
        std::string name;
        SRCDKineticOptions options;
        SRCDKineticConditions conditions;
        SRCDDoseSchedule schedule;
        SRCDMeanFieldSettings settings;
        bool pristine=false;
        std::array<double,SRCDState::size> initial{};
        std::vector<double> outputs;
        double cutNm=0.0;
    };

    std::vector<Run> readRuns(const std::string& path,const SRCDParameters<3>& p)
    {
        std::ifstream file(path);
        if(!file) throw std::runtime_error("cannot read the case file "+path);
        std::vector<Run> runs;
        std::string line;
        Run* r(nullptr);
        std::array<bool,7> seen{};
        while(std::getline(file,line))
        {
            std::istringstream ss(line);
            std::string key;
            if(!(ss>>key)) continue;
            if(key=="run")
            {
                runs.emplace_back();
                r=&runs.back();
                ss>>r->name;
                seen.fill(false);
                continue;
            }
            if(!r) throw std::invalid_argument("a case file starts with `run NAME`");
            if(key=="options")
            {
                std::string word;
                ss>>word;
                if(word.size()!=6) throw std::invalid_argument("options is six letters 0 or 1, not "+word);
                r->options=SRCDKineticOptions::closureOf(p);
                r->options.mobileBlockFrozen=word[0]=='1';
                r->options.grainBoundarySink=word[1]=='1';
                r->options.boundaryLoopRemoval=word[2]=='1';
                r->options.thermalEmission=word[3]=='1';
                r->options.basalChain=word[4]=='1';
                r->options.smoothClosure=word[5]=='1';
                seen[0]=true;
            }
            else if(key=="conditions")
            {
                SRCDKineticConditions& c(r->conditions);
                double cp(0.0), qcp(0.0), mnuc(0.0);
                ss>>c.temperature>>c.grainBoundarySinkStrength>>c.networkDensityMultiplier>>cp>>qcp>>mnuc;
                c.hasPrismaticCascadePartition=cp>=0.0; c.prismaticCascadePartition=cp>=0.0? cp : 0.0;
                c.hasPrismaticCascadeActivationEnergy=qcp>=0.0; c.prismaticCascadeActivationEnergy=qcp>=0.0? qcp : 0.0;
                c.hasPrismaticNucleusSize=mnuc>=0.0; c.prismaticNucleusSize=mnuc>=0.0? mnuc : 0.0;
                seen[1]=true;
            }
            else if(key=="schedule")
            {
                std::vector<SRCDDoseSchedule::Segment> segments;
                double G(0.0), end(0.0);
                while(ss>>G>>end) segments.push_back({G,end});
                r->schedule=SRCDDoseSchedule(segments);
                seen[2]=true;
                continue;
            }
            else if(key=="settings")
            {
                ss>>r->settings.rtol>>r->settings.atol>>r->settings.maxSteps>>r->settings.maxOrder;
                seen[3]=true;
            }
            else if(key=="initial")
            {
                std::string first;
                ss>>first;
                if(first=="pristine") r->pristine=true;
                else
                {
                    r->initial[0]=std::stod(first);
                    for(int k=1;k<SRCDState::size;++k) ss>>r->initial[k];
                }
                seen[4]=true;
            }
            else if(key=="outputs")
            {
                double t(0.0);
                while(ss>>t) r->outputs.push_back(t);
                seen[5]=true;
                continue;
            }
            else if(key=="cut")
            {
                ss>>r->cutNm;
                seen[6]=true;
            }
            else if(key=="end")
            {
                for(const bool& s : seen) if(!s) throw std::invalid_argument("run "+r->name+" lacks a line");
                r=nullptr;
                continue;
            }
            else throw std::invalid_argument("unknown line "+key);
            if(ss.fail()) throw std::invalid_argument("run "+(r? r->name : "")+": the line `"+key+"` is short");
        }
        if(r) throw std::invalid_argument("the last run has no `end`");
        return runs;
    }

    void record(std::ostream& out,const Run& run,const SRCDKineticInputs& in,const double& t,const double& dose,
                const double* y)
    {
        out<<"state "<<number(t)<<" "<<number(dose);
        for(int k=0;k<SRCDState::size;++k) out<<" "<<number(y[k]);
        out<<"\n";
        const SRCDLoopObservables::Population p(SRCDLoopObservables::population(y,in));
        const double cut(run.cutNm*1e-9);
        const SRCDLoopObservables::Visible a(SRCDLoopObservables::visible(p,in,SRCDLoopObservables::prismatic(),cut));
        const SRCDLoopObservables::Visible c(SRCDLoopObservables::visible(p,in,SRCDLoopObservables::basal(),cut));
        out<<"habits "<<number(t)<<" "<<number(a.density)<<" "<<number(a.diameter)<<" "<<number(c.density)<<" "
           <<number(c.diameter)<<"\n";
        out<<"families "<<number(t);
        for(const double& v : p.numberDensity) out<<" "<<number(v);
        for(const double& v : p.meanDiameter) out<<" "<<number(v);
        for(const double& v : p.width) out<<" "<<number(v);
        out<<"\n";
    }

    void statistics(std::ostream& out,const SRCDMeanFieldStatistics& s)
    {
        out<<"statistics steps "<<s.steps<<" rhs_evaluations "<<s.rhsEvaluations<<" jacobian_evaluations "
           <<s.jacobianEvaluations<<" nonlinear_iterations "<<s.nonlinearIterations
           <<" nonlinear_convergence_failures "<<s.nonlinearConvergenceFailures<<" error_test_failures "
           <<s.errorTestFailures<<" linear_solver_setups "<<s.linearSolverSetups<<" reinitializations "
           <<s.reinitializations<<" rhs_calls "<<s.rhsCalls<<" rejected_calls "<<s.rejectedCalls
           <<" inadmissible_families "<<s.inadmissibleFamilies<<" family_resets "<<s.familyResets<<" reset_content "
           <<number(s.resetContent)<<" largest_reset_content "<<number(s.largestResetContent)<<" last_step "
           <<number(s.lastStep)<<"\n";
    }
}

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDMeanField PARAMETER_FILE CASE_FILE OUTPUT_FILE"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> parameters(argv[1]);
        const SRCDKineticInputs inputs(SRCDKineticInputs::fromParameters(parameters));
        const std::vector<Run> runs(readRuns(argv[2],parameters));
        std::ofstream out(argv[3]);
        for(const Run& run : runs)
        {
            out<<"run "<<run.name<<"\n";
            std::array<double,SRCDState::size> initial(run.initial);
            if(run.pristine)
            {
                initial.fill(0.0);
                const double density(inputs.grownInDensityAt(run.conditions.temperature));
                const double s(run.conditions.networkDensityMultiplier);
                initial[SRCDState::index("rho_N")]=s==1.0? density : s*density;
            }
            SRCDKineticConditions conditions(run.conditions);
            conditions.displacementRate=run.schedule.segments[0].displacementRate;
            std::unique_ptr<SRCDMeanField> field;
            try
            {
                field.reset(new SRCDMeanField(inputs,conditions,run.options,run.schedule,initial,run.settings));
                record(out,run,inputs,0.0,0.0,field->state());
                for(const double& t : run.outputs)
                {
                    field->advanceTo(t);
                    record(out,run,inputs,field->time(),field->dose(),field->state());
                }
                statistics(out,field->statistics());
            }
            catch(const std::exception& e)
            {
                if(field) statistics(out,field->statistics());
                out<<"failed "<<e.what()<<"\n";
            }
            out<<"end\n";
        }
        return out.good()?0:1;
    }
    catch(const std::exception& e)
    {
        std::cerr<<e.what()<<std::endl;
        return 1;
    }
}
