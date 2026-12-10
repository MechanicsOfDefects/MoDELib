/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDMeanField_H_
#define model_SRCDMeanField_H_

#ifdef _MODEL_SUNDIALS_

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include <SRCDAdmissible.h>
#include <SRCDDoseSchedule.h>
#include <SRCDRightHandSide.h>

namespace model
{
    /*! The integrator's controls (manuscript sec:slow: CVODE's variable-order BDF with a dense linear solver at
     *  rtol 1e-6 and atol 1e-20 per host atom, the Jacobian exact).
     */
    struct SRCDMeanFieldSettings
    {
        double rtol=1e-6;
        double atol=1e-20;
        long maxSteps=500000;   // CVODE's steps between two output times
        int maxOrder=0;         // 0: CVODE's default (5)
    };

    /*! What an integration counted, summed over its reinitializations. */
    struct SRCDMeanFieldStatistics
    {
        long steps=0, rhsEvaluations=0, jacobianEvaluations=0, nonlinearIterations=0, nonlinearConvergenceFailures=0,
             errorTestFailures=0, linearSolverSetups=0;
        long reinitializations=0;      // segment boundaries passed
        long rhsCalls=0;               // every evaluation of the right-hand side
        long rejectedCalls=0;          // right-hand sides that were not finite (recoverable: CVODE shortens the step)
        long inadmissibleFamilies=0;   // family evaluations emptied by the consistency rule (admissible())
        long familyResets=0;           // empty-family resets (resetInadmissibleFamilies())
        double resetContent=0.0;       // the content they returned to the monomers [per host atom]
        double largestResetContent=0.0;
        double lastStep=0.0;
    };

    /*! The mean field of the SRCD (manuscript sec:surrogate): the 35 unknowns of eq:Neq with the six accumulators and
     *  the two boundary ledgers (43 entries) at one material point, the mobile block integrated, the grain-boundary sink
     *  P13 on at k^2_gb and the boundary loop channel P14 off, integrated from a pristine state through the dose
     *  schedule on CVODE (sec:slow: BDF, a dense linear solver, the exact Jacobian of SRCDRightHandSide::jacobian).
     *
     *  The accumulators and ledgers feed nothing back: the Jacobian's eight last columns are zero.
     *
     *  Two rules the integration adds to the right-hand side, both of the manuscript's empty-family rule:
     *  - admissible(): a family is evaluated as empty when it holds fewer than 1e-100 clusters or defects per host atom
     *    (a floor of representation: below it the closure's quotients leave the representable range, c^2 underflowing),
     *    or when its moments are not a family's (a non-positive second moment, or fewer defects than clusters, a mean
     *    size below one), which CVODE's trial states show in entries far below the absolute tolerance. The family's own
     *    entries keep what CVODE holds; the rule emptying is counted.
     *  - resetInadmissibleFamilies(): after every advance (each output time and segment boundary), a family above the
     *    floor whose moments are not a family's is set empty and its content returned to the monomer of its polarity
     *    (c_i for an interstitial family, c_v for a vacancy one), and CVODE is reinitialized from the reset state. The
     *    move keeps both ledgers and the host inventory (content and monomer carry the same weight).
     *  A right-hand side that is not finite is CVODE's recoverable error. CVODE enforces no positivity.
     *
     *  The same integrator is the slow step of the march (sec:slow, PR 9): the options' mobileBlockFrozen holds the
     *  mobile four (their derivatives reported as zero), the conditions carry the node's boundary distance and
     *  gradients, the integration starts at the substep's start time, and restart() takes the next case on the same
     *  CVODE memory (reinitialized: no BDF history, every counter at zero, the Jacobian formed anew at the first step,
     *  as a fresh instance integrates).
     *
     *  Built with SUNDIALS (USE_SUNDIALS, _MODEL_SUNDIALS_).
     */
    class SRCDMeanField
    {
    public:
        typedef SRCDRightHandSide RHS;
        static constexpr int N=SRCDState::size;
        static constexpr int U=SRCDState::unknowns;
        static constexpr int F=SRCDFamilies::size;
        static constexpr double representableFamilyFloor=SRCDAdmissible::representableFamilyFloor;

        static int numberIndex(const int& k) { return SRCDState::blocks[SRCDState::numberOfClusters].first+k; }
        static int contentIndex(const int& k) { return SRCDState::blocks[SRCDState::storedDefects].first+k; }
        static int secondMomentIndex(const int& k) { return SRCDState::blocks[SRCDState::secondMoment].first+k; }
        static int monomerIndex(const int& k)
        {
            return SRCDState::blocks[SRCDState::mobileSpecies].first
                   +(SRCDFamilyGeometry::polarityOf(k)>0? SRCDSpecies::index("i") : SRCDSpecies::index("v"));
        }

        //! The state as the kernels evaluate it (z); returns how many families the consistency rule emptied
        //! (SRCDAdmissible, shared with the fast step).
        static int admissible(const double* y,double* z) { return SRCDAdmissible::admissible(y,z); }

        //! The empty-family reset; returns the number of families reset.
        static int resetInadmissibleFamilies(double* y,double* returned=nullptr,double* largest=nullptr)
        {
            int count(0);
            for(int k=0;k<F;++k)
            {
                const int n(numberIndex(k)), c(contentIndex(k)), q(secondMomentIndex(k));
                if(y[n]==0.0 && y[c]==0.0 && y[q]==0.0) continue;
                if(!(y[n]>0.0) || !(y[c]>0.0)) continue;   // a negative entry is CVODE's overshoot within its tolerance
                const bool belowFloor(y[n]<representableFamilyFloor || y[c]<representableFamilyFloor);
                const bool inadmissible(y[c]<y[n] || !(y[q]>0.0));
                if(belowFloor || !inadmissible) continue;
                y[monomerIndex(k)]+=y[c];
                if(returned) *returned+=y[c];
                if(largest) *largest=std::max(*largest,y[c]);
                y[n]=y[c]=y[q]=0.0;
                ++count;
            }
            return count;
        }

        SRCDMeanField(const SRCDKineticInputs& inputs,const SRCDKineticConditions& conditions,
                      const SRCDKineticOptions& options,const SRCDDoseSchedule& schedule,
                      const std::array<double,N>& initialState,const SRCDMeanFieldSettings& settings,
                      const double& startTime=0.0)
        : in(inputs), cond(conditions), opt(options), sched(schedule), set(settings)
        {
            if(!(set.rtol>0.0) || !(set.atol>=0.0)) throw std::invalid_argument("SRCDMeanField: rtol > 0, atol >= 0");
            if(set.maxSteps<1) throw std::invalid_argument("SRCDMeanField: maxSteps >= 1");
            if(set.maxOrder<0 || set.maxOrder>5) throw std::invalid_argument("SRCDMeanField: maxOrder 0 to 5");
            checkStart(startTime);
            cond.check(in);
            if(SUNContext_Create(SUN_COMM_NULL,&context)!=0) throw std::runtime_error("SUNContext_Create failed");
            y=N_VNew_Serial(N,context);
            double* data(N_VGetArrayPointer_Serial(y));
            for(int k=0;k<N;++k) data[k]=initialState[k];
            segment=sched.segmentAt(startTime);
            cond.displacementRate=sched.segments[segment].displacementRate;
            memory=CVodeCreate(CV_BDF,context);
            if(!memory) throw std::runtime_error("CVodeCreate failed");
            check(CVodeInit(memory,&SRCDMeanField::rhs,startTime,y),"CVodeInit");
            check(CVodeSStolerances(memory,set.rtol,set.atol),"CVodeSStolerances");
            check(CVodeSetUserData(memory,this),"CVodeSetUserData");
            check(CVodeSetMaxNumSteps(memory,set.maxSteps),"CVodeSetMaxNumSteps");
            check(CVodeSetMaxHnilWarns(memory,-1),"CVodeSetMaxHnilWarns");
            if(set.maxOrder>0) check(CVodeSetMaxOrd(memory,set.maxOrder),"CVodeSetMaxOrd");
            matrix=SUNDenseMatrix(N,N,context);
            solver=SUNLinSol_Dense(y,matrix,context);
            check(CVodeSetLinearSolver(memory,solver,matrix),"CVodeSetLinearSolver");
            check(CVodeSetJacFn(memory,&SRCDMeanField::jacobian),"CVodeSetJacFn");
            t=startTime;
        }

        /*! The same integrator on a new case (the march's slow step keeps one per thread): the case's conditions, the
         *  counters and totals at zero, the dose rate of the segment holding startTime, and CVODE reinitialized at
         *  (startTime, state). The parameters, options, schedule and settings are the constructor's.
         */
        void restart(const SRCDKineticConditions& conditions,const double* state,const double& startTime)
        {
            checkStart(startTime);
            cond=conditions;
            cond.check(in);
            totals=SRCDMeanFieldStatistics();
            rhsCalls=rejectedCalls=inadmissibleFamilies=jacobianCalls=0;
            segment=sched.segmentAt(startTime);
            cond.displacementRate=sched.segments[segment].displacementRate;
            double* data(N_VGetArrayPointer_Serial(y));
            for(int k=0;k<N;++k) data[k]=state[k];
            t=startTime;
            check(CVodeReInit(memory,t,y),"CVodeReInit");
        }

        SRCDMeanField(const SRCDMeanField&)=delete;
        SRCDMeanField& operator=(const SRCDMeanField&)=delete;

        ~SRCDMeanField()
        {
            if(memory) CVodeFree(&memory);
            if(solver) SUNLinSolFree(solver);
            if(matrix) SUNMatDestroy(matrix);
            if(y) N_VDestroy(y);
            if(context) SUNContext_Free(&context);
        }

        double time() const { return t; }
        double dose() const { return sched.doseAt(t); }
        const double* state() const { return N_VGetArrayPointer_Serial(y); }

        //! Advance to tOut (>= the current time), crossing the schedule's segment boundaries in between.
        void advanceTo(const double& tOut)
        {
            if(!(tOut>=t)) throw std::invalid_argument("SRCDMeanField: advanceTo lies before the current time");
            if(tOut>sched.endTime()*(1.0+1e-12)) throw std::invalid_argument("SRCDMeanField: beyond the schedule's end");
            if(tOut==t) return;
            while(segment+1<sched.size() && tOut>sched.segments[segment].endTime)
            {
                const double boundary(sched.segments[segment].endTime);
                if(boundary>t) stepTo(boundary);
                startSegment(segment+1);
            }
            stepTo(std::min(tOut,sched.endTime()));
        }

        SRCDMeanFieldStatistics statistics() const
        {
            SRCDMeanFieldStatistics s(totals);
            addCvode(s);
            s.rhsCalls=rhsCalls;
            s.rejectedCalls=rejectedCalls;
            s.inadmissibleFamilies=inadmissibleFamilies;
            s.jacobianEvaluations=jacobianCalls;
            return s;
        }

    private:
        void checkStart(const double& startTime) const
        {
            if(!(startTime>=0.0) || !(startTime<sched.endTime()))
                throw std::invalid_argument("SRCDMeanField: the start time lies outside the schedule");
        }

        static void check(const int& flag,const char* what)
        {
            if(flag<0) throw std::runtime_error(std::string("SRCDMeanField: ")+what+" failed with flag "+std::to_string(flag));
        }

        static int rhs(sunrealtype,N_Vector yv,N_Vector ydot,void* data)
        {
            SRCDMeanField& self(*static_cast<SRCDMeanField*>(data));
            ++self.rhsCalls;
            std::array<double,N> z;
            self.inadmissibleFamilies+=admissible(N_VGetArrayPointer_Serial(yv),z.data());
            double* f(N_VGetArrayPointer_Serial(ydot));
            RHS::evaluate<double>(z.data(),f,self.in,self.cond,self.opt);
            for(int k=0;k<N;++k)
            {
                if(!std::isfinite(f[k]))
                {
                    ++self.rejectedCalls;
                    return 1;
                }
            }
            return 0;
        }

        static int jacobian(sunrealtype,N_Vector yv,N_Vector,SUNMatrix J,void* data,N_Vector,N_Vector,N_Vector)
        {
            SRCDMeanField& self(*static_cast<SRCDMeanField*>(data));
            ++self.jacobianCalls;
            std::array<double,N> z;
            admissible(N_VGetArrayPointer_Serial(yv),z.data());
            const std::array<double,N*U> D(RHS::jacobian(z.data(),self.in,self.cond,self.opt));
            for(const double& v : D) if(!std::isfinite(v)) return 1;
            SUNMatZero(J);
            for(int j=0;j<U;++j)
            {
                sunrealtype* column(SUNDenseMatrix_Column(J,j));
                for(int i=0;i<N;++i) column[i]=D[i*U+j];
            }
            return 0;
        }

        void stepTo(const double& tOut)
        {
            double reached(t);
            const int flag(CVode(memory,tOut,y,&reached,CV_NORMAL));
            t=reached;
            if(flag<0)
            {
                std::ostringstream m;
                m<<"SRCDMeanField: CVODE failed at t = "<<reached<<" s (dose "<<sched.doseAt(reached)
                 <<" dpa) on the way to "<<tOut<<" s, flag "<<flag;
                throw std::runtime_error(m.str());
            }
            resetFamilies();
        }

        void resetFamilies()
        {
            std::array<double,N> state;
            const double* current(N_VGetArrayPointer_Serial(y));
            for(int k=0;k<N;++k) state[k]=current[k];
            const int count(resetInadmissibleFamilies(state.data(),&totals.resetContent,&totals.largestResetContent));
            if(count==0) return;
            totals.familyResets+=count;
            reinitialize(state);
        }

        void startSegment(const std::size_t& k)
        {
            ++totals.reinitializations;
            segment=k;
            cond.displacementRate=sched.segments[k].displacementRate;
            std::array<double,N> state;
            const double* current(N_VGetArrayPointer_Serial(y));
            for(int i=0;i<N;++i) state[i]=current[i];
            reinitialize(state);
        }

        void reinitialize(const std::array<double,N>& state)
        {
            addCvode(totals);
            double* data(N_VGetArrayPointer_Serial(y));
            for(int k=0;k<N;++k) data[k]=state[k];
            check(CVodeReInit(memory,t,y),"CVodeReInit");
        }

        //! CVODE's counters restart at a reinitialization: they are added here before it.
        void addCvode(SRCDMeanFieldStatistics& s) const
        {
            long nst(0), nfe(0), nni(0), ncfn(0), netf(0), nsetups(0);
            sunrealtype hlast(0.0);
            CVodeGetNumSteps(memory,&nst);
            CVodeGetNumRhsEvals(memory,&nfe);
            CVodeGetNumNonlinSolvIters(memory,&nni);
            CVodeGetNumNonlinSolvConvFails(memory,&ncfn);
            CVodeGetNumErrTestFails(memory,&netf);
            CVodeGetNumLinSolvSetups(memory,&nsetups);
            CVodeGetLastStep(memory,&hlast);
            s.steps+=nst; s.rhsEvaluations+=nfe; s.nonlinearIterations+=nni; s.nonlinearConvergenceFailures+=ncfn;
            s.errorTestFailures+=netf; s.linearSolverSetups+=nsetups; s.lastStep=hlast;
        }

        SRCDKineticInputs in;
        SRCDKineticConditions cond;
        SRCDKineticOptions opt;
        SRCDDoseSchedule sched;
        SRCDMeanFieldSettings set;
        SUNContext context=nullptr;
        N_Vector y=nullptr;
        SUNMatrix matrix=nullptr;
        SUNLinearSolver solver=nullptr;
        void* memory=nullptr;
        std::size_t segment=0;
        double t=0.0;
        SRCDMeanFieldStatistics totals;
        long rhsCalls=0, rejectedCalls=0, inadmissibleFamilies=0, jacobianCalls=0;
    };
}

#endif
#endif
