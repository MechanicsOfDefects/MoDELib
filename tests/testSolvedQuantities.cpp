#include <DefectiveCrystal/SolvedQuantityRegistry.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace model;
void require(bool condition,const std::string& message)
{
    if(!condition)
    {
        throw std::runtime_error(message);
    }
}
template<class F> void fails(F operation,const std::string& text)
{
    try
    {
        operation();
    }
    catch(const std::runtime_error& error)
    {
        require(std::string(error.what()).find(text)!=std::string::npos,error.what());
        return;
    }
    throw std::runtime_error("Expected failure: "+text);
}
SolvedQuantityContribution scalar(const std::string& name,double& value,std::function<double()> function)
{
    SolvedQuantityContribution c;
    c.provider=name;
    c.name=name;
    c.quantities={name};
    c.update=[&value,function](const SolvedQuantityContext&)
    {
        value=function();
    };
    c.state=[&value]() -> Eigen::VectorXd
    {
        return Eigen::VectorXd::Constant(1,value);
    };
    c.restore=[&value](const Eigen::VectorXd& state)
    {
        value=state(0);
    };
    c.absoluteTolerance=[]() -> Eigen::VectorXd
    {
        return Eigen::VectorXd::Constant(1,1.e-12);
    };
    return c;
}
int main()
{
    try
    {
        for(bool reversed : {false,true})
        {
            double x=0,y=0,stress=0,output=0;
            int stressCalls=0;
            SolvedQuantityRegistry registry;
            auto a=scalar("A",x,[&]() {return 1.0+0.2*y;});
            auto b=scalar("B",y,[&]() {return 2.0+0.3*x;});
            a.dependencies={{"B","",true,{}},{"Stress","",true,{}}};
            b.dependencies={{"A","",true,{}}};
            auto s=scalar("Stress",stress,[&]() {++stressCalls; return 3.0;});
            // A single operation publishes multiple outputs without duplicate execution.
            s.quantities.push_back("OtherStress");
            a.dependencies.push_back({"OtherStress","",true,{}});
            auto o=scalar("Output",output,[&]() {return x+y;});
            o.dependencies={{"A","",true,{}},{"B","",true,{}}};
            if(reversed)
            {
                registry.add(o); registry.add(b); registry.add(s); registry.add(a);
            }
            else
            {
                registry.add(a); registry.add(s); registry.add(b); registry.add(o);
            }
            registry.options.relativeTolerance=1.e-10;
            registry.finalize();
            registry.solve(12.0);
            require(std::abs(x-1.4/0.94)<1.e-10,"Coupled solution differs from analytic solution");
            require(std::abs(y-(2.0+0.3*x))<1.e-10,"Coupled second equation failed");
            require(output==x+y && stressCalls==1,"Ordering or frozen stress cache failed");
            require(registry.groups.size()==3,"Incorrect SCC groups");
        }
        // A slowly contracting, differently scaled CD/DD-like pair. Plain
        // iteration cannot meet this tolerance in 30 sweeps; Anderson must.
        for(const size_t depth : {size_t(0),size_t(5)})
        {
            double concentration=0.0,velocity=0.0;
            SolvedQuantityRegistry slow;
            auto c=scalar("Concentration",concentration,[&]() {return 0.94*velocity/1.e-9+1.0;});
            auto v=scalar("Velocity",velocity,[&]() {return 1.e-9*concentration;});
            c.dependencies={{"Velocity","",true,{}}};
            v.dependencies={{"Concentration","",true,{}}};
            v.absoluteTolerance=[]() -> Eigen::VectorXd {return Eigen::VectorXd::Constant(1,1.e-22);};
            slow.add(c);slow.add(v);
            slow.options.andersonDepth=depth;
            slow.options.relativeTolerance=1.e-10;
            slow.options.maxIterations=30;
            slow.finalize();
            if(depth==0)
            {
                fails([&]() {slow.solve(0);},"did not converge");
                require(concentration==0.0 && velocity==0.0,"Plain solve rollback failed");
            }
            else
            {
                slow.solve(0);
                require(std::abs(concentration-1.0/0.06)<1.e-8,"Anderson fixed point incorrect");
                require(std::abs(velocity-1.e-9/0.06)<1.e-17,"Anderson unit scaling failed");
                require(slow.groups.front().iterations<10,"Anderson did not accelerate slow mode");
                // New solve must discard old history.
                concentration=0;velocity=0;
                slow.solve(1);
                require(slow.groups.front().iterations<10,"Anderson history reset failed");
            }
        }
        double x=0,y=0;
        SolvedQuantityRegistry failure;
        auto a=scalar("A",x,[&]() {return y+1.0;});
        auto b=scalar("B",y,[&]() {return x+1.0;});
        a.dependencies={{"B","",true,{}}};
        b.dependencies={{"A","",true,{}}};
        failure.add(a); failure.add(b);
        failure.options.maxIterations=3;
        failure.options.relaxation=1.e-12;
        failure.finalize();
        fails([&]() {failure.solve(0);},"did not converge");
        require(x==0 && y==0,"Failed coupling must restore entry state");
        failure.options.relaxation=0;
        fails([&]() {failure.solve(0);},"Invalid");
        SolvedQuantityRegistry missing;
        missing.add(a);
        fails([&]() {missing.finalize();},"Missing provider");
        fails([&]() {missing.add(a);},"duplicate");
        // A physics metric must receive the unrelaxed residual even under tiny damping.
        {
            double state=0.0;
            int starts=0,checks=0;
            SolvedQuantityRegistry physics;
            auto c=scalar("Physics",state,[&]() {return state+1.0;});
            double partner=0.0;
            auto other=scalar("Partner",partner,[]() {return 0.0;});
            other.dependencies={{"Physics","",true,{}}};
            c.dependencies={{"Partner","",true,{}}};
            physics.add(other);
            c.beginSolve=[&]() {++starts;};
            c.convergenceErrors=[&](const Eigen::VectorXd& before,const Eigen::VectorXd& after,double) -> Eigen::VectorXd
            {
                ++checks;
                require(std::abs(after(0)-before(0)-1.0)<1.e-12,"Physics check saw a relaxed residual");
                return Eigen::VectorXd::Constant(1,2.0);
            };
            physics.add(c);
            physics.options.relaxation=1.e-12;
            physics.options.maxIterations=3;
            physics.finalize();
            fails([&]() {physics.solve(0);},"did not converge");
            require(starts==1 && checks==3 && state==0.0,"Physics metric lifecycle or rollback failed");
        }
        // Revalidate the timestep before accepting; rejected acceptance requires a new sweep.
        {
            double state=0.0;
            int checks=0,validations=0;
            SolvedQuantityRegistry physics;
            auto c=scalar("Physics",state,[&]() {return 1.0;});
            double partner=0.0;
            auto other=scalar("Partner",partner,[]() {return 0.0;});
            other.dependencies={{"Physics","",true,{}}};
            c.dependencies={{"Partner","",true,{}}};
            physics.add(other);
            c.convergenceErrors=[&](const Eigen::VectorXd&,const Eigen::VectorXd&,double) -> Eigen::VectorXd
            {
                ++checks;
                return Eigen::VectorXd::Constant(1,0.5);
            };
            c.validateConvergence=[&]() {return ++validations>1;};
            physics.add(c);
            physics.finalize();
            physics.solve(0);
            require(checks==2 && validations==2 && state==1.0,"Timestep revalidation did not repeat the sweep");
        }
        // Conditional edge: climb feedback is absent on glide steps.
        bool feedback=false;
        SolvedQuantityRegistry conditional;
        a.dependencies={{"B","",true,[&]() {return feedback;}}};
        conditional.add(a); conditional.add(b);
        conditional.finalize();
        conditional.solve(0);
        require(conditional.groups.size()==2,"Inactive edge created a cycle");
        feedback=true;
        conditional.options.maxIterations=2;
        fails([&]() {conditional.solve(0);},"did not converge");
        require(conditional.groups.size()==1 && conditional.groups.front().cyclic,"Active edge failed to create a cycle");
        std::cout<<"PASS: quantity scheduling, convergence, caching, rollback and dynamic dependencies\n";
        return 0;
    }
    catch(const std::exception& e)
    {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
