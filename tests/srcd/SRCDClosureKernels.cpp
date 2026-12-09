/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 3: evaluates the log-normal closure, the family geometry and the capture efficiencies for
// python/srcd/validation/validate_pr.py, one request a line, one answer a line (numbers as %.17g, which a double
// reads back exactly).
//
// Usage: SRCDClosureKernels REQUEST_FILE OUTPUT_FILE
//
// Requests (families by name a1 ... cp, species v i 2i 3i, habits prismatic basal, characters interstitial vacancy;
// eps is the width floor of eq:smooth-width, 0 the clamp; a request ending in "d" also writes the derivatives in
// (n, c, q) by model::ad::ForwardDual<3>):
//   params n c q eps                 -> m_bar Delta mu s^2
//   fmom n c q a | fmomd             -> <n^a>                       (eps 0, as AIMMS's bindings)
//   wratio n c q a p                 -> <n^{a+p}>/<n^p>
//   wpow n c q e | perim n c q       -> Delta^e | Delta^{-1/8}
//   dens n c q size eps | densd
//   gate n c q thr j above eps | gated
//   step z | act n c q n_on delta | actd
//   len lambda m | size lambda l | loopr omega bn | loopc R bn omega | pyrc L a | bipc L a | gb d lambda
//   shape c_over_a                   -> tan(phi) h/L s_tilde l_tilde
//   fault family length s_tilde | faultpd family a s_tilde | edges family length l_tilde
//   total family lambda m l_tilde
//   aniso dE T | orient habit p | charf family_character species_character chi | bias species z0v z0i
//   cap family species z0v z0i p chi sipa | capnat family species z0v z0i p chi sipa beta
//   netsink species zN p rho | capedge family c_sfp c_sfbp
//   sigma family m lambda omega c_sfp c_sfbp
//   sink family n c q lambda omega c_sfp c_sfbp | sinkd
//   sinks z0..z9 s0..s9 network      -> k^2 (eq:KL)
//   charsign family species          -> +1 or -1 (eq:growth)

#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDCaptureEfficiencies.h>
#include <SRCDFamilyGeometry.h>
#include <SRCDLogNormalClosure.h>
#include <SRCDParameters.h>
#include <Numerics/ForwardDual.h>

using namespace model;
typedef ad::ForwardDual<3> Dual3;
typedef SRCDLogNormalClosure CL;
typedef SRCDFamilyGeometry GE;
typedef SRCDCaptureEfficiencies CA;

namespace
{
    std::string number(const double& x)
    {
        char buffer[40];
        std::snprintf(buffer,sizeof(buffer),"%.17g",x);
        return buffer;
    }

    std::string withDerivatives(const Dual3& x)
    {
        return number(x.v)+" "+number(x.d[0])+" "+number(x.d[1])+" "+number(x.d[2]);
    }

    SRCDLogNormalParameters<Dual3> dualParameters(const double& n, const double& c, const double& q, const double& eps)
    {
        return CL::parameters(Dual3::variable(n,0),Dual3::variable(c,1),Dual3::variable(q,2),eps);
    }

    GE::Habit habit(const std::string& name)
    {
        if(name=="prismatic") return GE::prismatic;
        if(name=="basal") return GE::basal;
        throw std::invalid_argument("unknown habit "+name);
    }

    GE::Character character(const std::string& name)
    {
        if(name=="interstitial") return GE::interstitial;
        if(name=="vacancy") return GE::vacancy;
        throw std::invalid_argument("unknown character "+name);
    }

    struct Request
    {
        std::istringstream in;
        explicit Request(const std::string& line) : in(line) {}
        double d()
        {
            std::string token;
            if(!(in>>token)) throw std::invalid_argument("missing number");
            return std::stod(token);
        }
        std::string s()
        {
            std::string token;
            if(!(in>>token)) throw std::invalid_argument("missing name");
            return token;
        }
        int family() { return SRCDFamilies::index(s()); }
        int species() { return SRCDSpecies::index(s()); }
    };

    std::string answer(const std::string& line)
    {
        Request r(line);
        const std::string op(r.s());
        if(op=="params")
        {
            const double n(r.d()),c(r.d()),q(r.d()),eps(r.d());
            const auto p(CL::parameters(n,c,q,eps));
            return number(p.meanSize)+" "+number(p.width)+" "+number(p.logMean)+" "+number(p.logVariance);
        }
        if(op=="fmom") { const double n(r.d()),c(r.d()),q(r.d()),a(r.d()); return number(CL::fractionalMoment(CL::parameters(n,c,q),a)); }
        if(op=="fmomd") { const double n(r.d()),c(r.d()),q(r.d()),a(r.d()); return withDerivatives(CL::fractionalMoment(dualParameters(n,c,q,0.0),a)); }
        if(op=="wratio") { const double n(r.d()),c(r.d()),q(r.d()),a(r.d()),p(r.d()); return number(CL::weightedMomentRatio(CL::parameters(n,c,q),a,p)); }
        if(op=="wpow") { const double n(r.d()),c(r.d()),q(r.d()),e(r.d()); return number(CL::widthPower(CL::parameters(n,c,q),e)); }
        if(op=="perim") { const double n(r.d()),c(r.d()),q(r.d()); return number(CL::perimeterFactor(CL::parameters(n,c,q))); }
        if(op=="dens") { const double n(r.d()),c(r.d()),q(r.d()),m(r.d()),eps(r.d()); return number(CL::density(CL::parameters(n,c,q,eps),m)); }
        if(op=="densd") { const double n(r.d()),c(r.d()),q(r.d()),m(r.d()),eps(r.d()); return withDerivatives(CL::density(dualParameters(n,c,q,eps),Dual3(m))); }
        if(op=="gate" || op=="gated")
        {
            const double n(r.d()),c(r.d()),q(r.d()),thr(r.d()),j(r.d()),above(r.d()),eps(r.d());
            if(op=="gate")
            {
                const auto p(CL::parameters(n,c,q,eps));
                return number(above!=0.0? CL::gateAbove(p,thr,j) : CL::gateBelow(p,thr,j));
            }
            const auto p(dualParameters(n,c,q,eps));
            return withDerivatives(above!=0.0? CL::gateAbove(p,Dual3(thr),j) : CL::gateBelow(p,Dual3(thr),j));
        }
        if(op=="step") { return number(CL::smoothStep(r.d())); }
        if(op=="act") { const double n(r.d()),c(r.d()),q(r.d()),non(r.d()),delta(r.d()); return number(CL::activation(CL::parameters(n,c,q),n,non,delta)); }
        if(op=="actd")
        {
            const double n(r.d()),c(r.d()),q(r.d()),non(r.d()),delta(r.d());
            return withDerivatives(CL::activation(dualParameters(n,c,q,0.0),Dual3::variable(n,0),non,delta));
        }
        if(op=="len") { const double l(r.d()),m(r.d()); return number(GE::lengthOfSize(l,m)); }
        if(op=="size") { const double l(r.d()),x(r.d()); return number(GE::sizeOfLength(l,x)); }
        if(op=="loopr") { const double o(r.d()),b(r.d()); return number(GE::loopRadiusScale(o,b)); }
        if(op=="loopc") { const double R(r.d()),b(r.d()),o(r.d()); return number(GE::loopContent(R,b,o)); }
        if(op=="pyrc") { const double L(r.d()),a(r.d()); return number(GE::pyramidContent(L,a)); }
        if(op=="bipc") { const double L(r.d()),a(r.d()); return number(GE::bipyramidContent(L,a)); }
        if(op=="gb") { const double d(r.d()),l(r.d()); return number(GE::boundaryGateSize(d,l)); }
        if(op=="shape")
        {
            const auto s(GE::pyramidShape(r.d()));
            return number(s.tanPhi)+" "+number(s.apexHeightPerEdge)+" "+number(s.slantHeightFactor)+" "+number(s.inclinedEdgeFactor);
        }
        if(op=="fault") { const int k(r.family()); const double L(r.d()),s(r.d()); const auto f(GE::faultAreas(k,L,s)); return number(f.basal)+" "+number(f.pyramidal); }
        if(op=="faultpd") { const int k(r.family()); const double a(r.d()),s(r.d()); const auto f(GE::faultAreasPerDefect(k,a,s)); return number(f.basal)+" "+number(f.pyramidal); }
        if(op=="edges") { const int k(r.family()); const double L(r.d()),l(r.d()); const auto e(GE::edgeLengths(k,L,l)); return number(e.base)+" "+number(e.inclined); }
        if(op=="total") { const int k(r.family()); const double l(r.d()),m(r.d()),lt(r.d()); return number(GE::totalLineLength(k,l,m,lt)); }
        if(op=="aniso") { const double e(r.d()),t(r.d()); return number(CA::anisotropy(e,t)); }
        if(op=="orient") { const GE::Habit h(habit(r.s())); return number(CA::orientationFactor(h,r.d())); }
        if(op=="charf") { const GE::Character f(character(r.s())),s(character(r.s())); return number(CA::characterFactor(f,s,r.d())); }
        if(op=="bias") { const int m(r.species()); const double v(r.d()),i(r.d()); return number(CA::elasticBias(m,v,i)); }
        if(op=="cap" || op=="capnat")
        {
            const int k(r.family()),m(r.species());
            const double z0v(r.d()),z0i(r.d()),p(r.d()),chi(r.d()),sipa(r.d());
            if(op=="cap") return number(CA::captureEfficiency(k,m,z0v,z0i,p,chi,sipa));
            return number(CA::captureEfficiency(k,m,z0v,z0i,p,chi,sipa,r.d()));
        }
        if(op=="netsink") { const int m(r.species()); const double z(r.d()),p(r.d()),rho(r.d()); return number(CA::networkSink(m,z,p,rho)); }
        if(op=="capedge") { const int k(r.family()); const double a(r.d()),b(r.d()); return number(CA::capacitancePerEdge(k,a,b)); }
        if(op=="sigma")
        {
            const int k(r.family());
            const double m(r.d()),l(r.d()),o(r.d()),a(r.d()),b(r.d());
            return number(CA::singleClusterCaptureStrength(k,m,l,o,a,b));
        }
        if(op=="sink" || op=="sinkd")
        {
            const int k(r.family());
            const double n(r.d()),c(r.d()),q(r.d()),l(r.d()),o(r.d()),a(r.d()),b(r.d());
            if(op=="sink") return number(CA::sinkDensity(k,CL::parameters(n,c,q),n,l,o,a,b));
            return withDerivatives(CA::sinkDensity(k,dualParameters(n,c,q,0.0),Dual3::variable(n,0),Dual3(l),Dual3(o),Dual3(a),Dual3(b)));
        }
        if(op=="sinks")
        {
            double z[10],s[10];
            for(int k=0;k<10;++k) z[k]=r.d();
            for(int k=0;k<10;++k) s[k]=r.d();
            return number(CA::sinkStrength(z,s,r.d()));
        }
        if(op=="charsign") { const int k(r.family()),m(r.species()); return std::to_string(CA::characterSign(k,m)); }
        throw std::invalid_argument("unknown request "+op);
    }
}

int main(int argc,char** argv)
{
    if(argc!=3)
    {
        std::cerr<<"usage: SRCDClosureKernels REQUEST_FILE OUTPUT_FILE"<<std::endl;
        return 2;
    }
    std::ifstream in(argv[1]);
    std::ofstream out(argv[2]);
    std::string line;
    std::size_t count(0);
    while(std::getline(in,line))
    {
        ++count;
        if(line.empty()) continue;
        try
        {
            out<<answer(line)<<"\n";
        }
        catch(const std::exception& e)
        {
            std::cerr<<"request "<<count<<" ("<<line<<"): "<<e.what()<<std::endl;
            return 1;
        }
    }
    return out.good()?0:1;
}
