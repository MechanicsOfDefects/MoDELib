/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDParameters_cpp_
#define model_SRCDParameters_cpp_

#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>

#include <SRCDParameters.h>
#include <StrUtilities.h>
#include <TextFileParser.h>

namespace model
{
    const std::array<std::string,SRCDFamilies::size> SRCDFamilies::names={"a1","a2","a3","a1v","a2v","a3v","sfp","sfbp","cf","cp"};

    int SRCDFamilies::index(const std::string& name)
    {
        for(int k=0;k<size;++k)
        {
            if(names[k]==name) return k;
        }
        throw std::runtime_error("SRCDFamilies: no population named "+name);
    }

    const std::array<std::string,SRCDSpecies::size> SRCDSpecies::names={"v","i","2i","3i"};

    int SRCDSpecies::index(const std::string& name)
    {
        for(int s=0;s<size;++s)
        {
            if(names[s]==name) return s;
        }
        throw std::runtime_error("SRCDSpecies: no mobile species named "+name);
    }

    namespace
    {
        bool isPrismatic(const int& k)
        {
            return k<6;
        }
    }

    SRCDLatticeGeometry::SRCDLatticeGeometry(const double& a_SI,const double& c_SI) :
    /* init */ a(a_SI)
    /* init */,c(c_SI)
    /* init */,omega(std::sqrt(3.0)/4.0*a*a*c)
    /* init */,b_b(c/2.0/std::sqrt(6.0))
    /* init */,b_pi(c/2.0/std::sqrt(2.0))
    /* init */,b_e(b_pi)
    /* init */,s_tilde(std::sqrt((c/a)*(c/a)/9.0+1.0/12.0))
    /* init */,l_tilde(std::sqrt((c/a)*(c/a)/9.0+1.0/3.0))
    /* init */,ledgeHeight(omega/(a/std::sqrt(4.0/(3.0*a*a)+1.0/(c*c))))
    {
        const double pi(M_PI);
        for(int k=0;k<SRCDFamilies::size;++k)
        {
            const std::string& name(SRCDFamilies::names[k]);
            if(isPrismatic(k))
            {// prismatic loops, pure edge: b.n = a, |b| = a, R = lambda sqrt(m) with lambda = sqrt(Omega/(pi b.n)) (eq:radius)
                edgeComponent(k)=a;
                burgers(k)=a;
                radiusScale(k)=std::sqrt(omega/(pi*a));
            }
            else if(name=="sfp")
            {// pyramid: base edge L = lambda sqrt(m), lambda = sqrt(2) a (eq:Rsfp); partial dislocations only
                edgeComponent(k)=0.0;
                burgers(k)=0.0;
                radiusScale(k)=std::sqrt(2.0)*a;
            }
            else if(name=="sfbp")
            {// bipyramid: lambda = a (eq:Rsfbp)
                edgeComponent(k)=0.0;
                burgers(k)=0.0;
                radiusScale(k)=a;
            }
            else if(name=="cf")
            {// faulted basal loop: b.n = c/2, |b| = (a^2/3 + c^2/4)^(1/2)
                edgeComponent(k)=c/2.0;
                burgers(k)=std::sqrt(a*a/3.0+c*c/4.0);
                radiusScale(k)=std::sqrt(omega/(pi*c/2.0));
            }
            else
            {// perfect basal loop: b.n = c, |b| = c
                edgeComponent(k)=c;
                burgers(k)=c;
                radiusScale(k)=std::sqrt(omega/(pi*c));
            }
        }
    }

    std::map<std::string,double> readSRCDInputs(const std::string& fileName)
    {
        std::ifstream file(fileName);
        if(!file.is_open())
        {
            throw std::runtime_error("SRCDParameters: cannot open "+fileName);
        }
        // the names of the entries; each value is then read by TextFileParser
        std::vector<std::string> keys;
        std::string line;
        while(std::getline(file,line))
        {
            const size_t pound(line.find('#'));
            const std::string content(line.substr(0,pound));
            const size_t equal(content.find('='));
            if(equal!=std::string::npos && content.find(';')!=std::string::npos)
            {
                keys.push_back(StrUtilities::removeSpaces(content.substr(0,equal)));
            }
        }
        TextFileParser parser(fileName);
        std::map<std::string,double> out;
        for(const auto& key : keys)
        {
            const std::string text(parser.readString(key,false));
            size_t used(0);
            double value(0.0);
            try
            {
                value=std::stod(text,&used);
            }
            catch(const std::invalid_argument&)
            {
                continue; // a named option (e.g. closure=smooth)
            }
            if(StrUtilities::removeSpaces(text.substr(used)).empty())
            {
                if(out.count(key))
                {
                    throw std::runtime_error("SRCDParameters: "+key+" is given twice in "+fileName);
                }
                out.emplace(key,parser.readScalar<double>(key,false));
            }
        }
        return out;
    }

    namespace
    {
        double required(const std::map<std::string,double>& inputs,const std::string& name,const std::string& fileName)
        {
            const auto iter(inputs.find(name));
            if(iter==inputs.end())
            {
                throw std::runtime_error("SRCDParameters: "+fileName+" has no entry "+name);
            }
            return iter->second;
        }
    }

    template<int dim>
    SRCDParameters<dim>::SRCDParameters(const std::string& fileName_in) :
    /* init */ fileName(fileName_in)
    /* init */,inputs(readSRCDInputs(fileName))
    /* init */,geometry(required(inputs,"lattice_a",fileName),required(inputs,"lattice_c",fileName))
    /* init */,d0(required(inputs,"d0",fileName))
    /* init */,formationEnergyVacancy(required(inputs,"e_f_v",fileName))
    /* init */,networkDensityMultiplier(required(inputs,"network_density_multiplier",fileName))
    /* init */,prismaticCascadePartition(required(inputs,"prismatic_cascade_partition",fileName))
    /* init */,trapSiteDensity(required(inputs,"trap_site_density_m3",fileName))
    /* init */,grainBoundarySinkStrength(required(inputs,"grain_boundary_sink_strength_m2",fileName))
    /* init */,closure(TextFileParser(fileName).readString("closure",false))
    /* init */,closureWidthFloor(required(inputs,"closure_width_floor",fileName))
    /* init */,closureActivationNumber(required(inputs,"closure_activation_number",fileName))
    /* init */,closureActivationWidth(required(inputs,"closure_activation_width",fileName))
    {
        for(int s=0;s<SRCDSpecies::size;++s)
        {
            migrationEnergy(s)=required(inputs,"migration_energy_"+SRCDSpecies::names[s],fileName);
            migrationSplit(s)=required(inputs,"migration_split_"+SRCDSpecies::names[s],fileName);
        }
        if(StrUtilities::removeSpaces(closure)!="smooth")
        {
            throw std::runtime_error("SRCDParameters: the closure "+closure+" is not built (smooth only)");
        }
    }

    template<int dim>
    double SRCDParameters<dim>::input(const std::string& name) const
    {
        return required(inputs,name,fileName);
    }

    template struct SRCDParameters<3>;
}
#endif
