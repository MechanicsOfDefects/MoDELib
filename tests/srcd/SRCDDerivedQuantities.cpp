/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 1: evaluates the parameters, the derived quantities and the diffusion tensors of a parameter file at the
// temperatures and grain orientations of an input file, and writes them as text (17 significant digits) for
// python/srcd/validation/validate_pr.py, which compares them with the manuscript (V1) and AIMMS's bundle (V2).
//
// Usage: SRCDDerivedQuantities PARAMETER_FILE INPUT_FILE OUTPUT_FILE
//   INPUT_FILE lines: "T <kelvin>", "R <r00 r01 r02 r10 r11 r12 r20 r21 r22>" (crystal to laboratory) and
//   "S <Delta E^i> <Delta E^v>" (a pair of migration splits for the coexistence window, eq:window)

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <SRCDParameters.h>
#include <SRCDTransport.h>

using namespace model;

int main(int argc,char** argv)
{
    if(argc!=4)
    {
        std::cerr<<"usage: SRCDDerivedQuantities PARAMETER_FILE INPUT_FILE OUTPUT_FILE"<<std::endl;
        return 2;
    }
    try
    {
        const SRCDParameters<3> p(argv[1]);

        std::vector<double> temperatures;
        std::vector<Eigen::Matrix3d> rotations;
        std::vector<std::pair<double,double>> splits;
        std::ifstream input(argv[2]);
        if(!input.is_open()) throw std::runtime_error(std::string("cannot open ")+argv[2]);
        std::string line;
        while(std::getline(input,line))
        {
            std::istringstream words(line);
            std::string kind;
            if(!(words>>kind)) continue;
            if(kind=="T")
            {
                double T;
                words>>T;
                temperatures.push_back(T);
            }
            else if(kind=="R")
            {
                Eigen::Matrix3d R;
                for(int i=0;i<3;++i) for(int j=0;j<3;++j) words>>R(i,j);
                rotations.push_back(R);
            }
            else if(kind=="S")
            {
                double si,sv;
                words>>si>>sv;
                splits.emplace_back(si,sv);
            }
        }

        std::ofstream out(argv[3]);
        out<<std::setprecision(17);
        for(const auto& entry : p.inputs)
        {
            out<<"input "<<entry.first<<" "<<entry.second<<"\n";
        }
        const SRCDLatticeGeometry& g(p.geometry);
        out<<"geometry omega "<<g.omega<<"\n";
        for(int k=0;k<SRCDFamilies::size;++k)
        {
            out<<"geometry lambda_"<<SRCDFamilies::names[k]<<" "<<g.radiusScale(k)<<"\n";
            out<<"geometry edge_component_"<<SRCDFamilies::names[k]<<" "<<g.edgeComponent(k)<<"\n";
            out<<"geometry burgers_"<<SRCDFamilies::names[k]<<" "<<g.burgers(k)<<"\n";
        }
        out<<"geometry b_b "<<g.b_b<<"\n";
        out<<"geometry b_pi "<<g.b_pi<<"\n";
        out<<"geometry b_e "<<g.b_e<<"\n";
        out<<"geometry s_tilde "<<g.s_tilde<<"\n";
        out<<"geometry l_tilde "<<g.l_tilde<<"\n";
        out<<"geometry ledge_height "<<g.ledgeHeight<<"\n";
        out<<"specimen network_density_multiplier "<<p.networkDensityMultiplier<<"\n";
        out<<"specimen prismatic_cascade_partition "<<p.prismaticCascadePartition<<"\n";
        out<<"closure "<<p.closure<<" "<<p.closureWidthFloor<<" "<<p.closureActivationNumber<<" "<<p.closureActivationWidth<<"\n";

        for(int s=0;s<SRCDSpecies::size;++s)
        {
            out<<"energies "<<SRCDSpecies::names[s]<<" "
               <<SRCDTransport::basalMigrationEnergy(p.migrationEnergy(s),p.migrationSplit(s))<<" "
               <<SRCDTransport::axialMigrationEnergy(p.migrationEnergy(s),p.migrationSplit(s))<<"\n";
            for(size_t t=0;t<temperatures.size();++t)
            {
                const double T(temperatures[t]);
                out<<"mean "<<s<<" "<<t<<" "<<SRCDTransport::meanDiffusivity(p.d0,p.migrationEnergy(s),T)<<"\n";
                out<<"anisotropy "<<s<<" "<<t<<" "<<SRCDTransport::anisotropy(p.migrationSplit(s),T)<<"\n";
                for(size_t r=0;r<rotations.size();++r)
                {
                    const Eigen::Matrix3d D(SRCDTransport::tensor(p,s,T,rotations[r]));
                    out<<"tensor "<<s<<" "<<r<<" "<<t;
                    for(int i=0;i<3;++i) for(int j=0;j<3;++j) out<<" "<<D(i,j);
                    out<<"\n";
                }
            }
        }
        for(size_t t=0;t<temperatures.size();++t)
        {
            out<<"vacancy_fraction "<<t<<" "<<SRCDTransport::equilibriumVacancyFraction(p.formationEnergyVacancy,temperatures[t])<<"\n";
            for(size_t q=0;q<splits.size();++q)
            {
                const auto window(SRCDTransport::coexistenceWindow(splits[q].first,splits[q].second,temperatures[t]));
                out<<"window "<<q<<" "<<t<<" "<<window.first<<" "<<window.second<<"\n";
            }
        }
    }
    catch(const std::exception& e)
    {
        std::cerr<<"SRCDDerivedQuantities: "<<e.what()<<std::endl;
        return 1;
    }
    return 0;
}
