/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDParameters_H_
#define model_SRCDParameters_H_

#include <array>
#include <map>
#include <string>

#include <Eigen/Dense>

namespace model
{
    /*! Physical constants of the SRCD module, CODATA 2018 (exact in the SI since 2019). The manuscript's numbers are
     *  computed with these; MoDELib's own kB values elsewhere are rounded (8.617e-5 eV/K, 1.38064852e-23 J/K) and would
     *  move every Arrhenius factor by about 4e-5 relative, so the module does not use them.
     */
    struct SRCDConstants
    {
        static constexpr double kB_eV=8.617333262e-5;       // Boltzmann constant [eV/K]
        static constexpr double eV_J=1.602176634e-19;       // electron volt [J]
    };

    /*! The ten immobile populations (manuscript tab:cd-families), in the order of the parameter file. */
    struct SRCDFamilies
    {
        static constexpr int size=10;
        static const std::array<std::string,size> names;    // a1 a2 a3 a1v a2v a3v sfp sfbp cf cp
        static int index(const std::string& name);
    };

    /*! The four mobile species (manuscript eq:mobile-set, tab:S-mobile). */
    struct SRCDSpecies
    {
        static constexpr int size=4;
        static const std::array<std::string,size> names;    // v i 2i 3i
        static int index(const std::string& name);
    };

    /*! The quantities that follow from the lattice constants alone (manuscript sec:rag, tab:cd-families, eq:radius,
     *  eq:Rsfp, eq:Rsfbp, eq:sfp-shape, sec:S-basal-data), in SI. They are computed here from a and c and compared
     *  with the values the parameter file carries (written from AIMMS's kernel inputs).
     */
    struct SRCDLatticeGeometry
    {
        const double a;                 // lattice constant a [m]
        const double c;                 // lattice constant c [m]
        const double omega;             // atomic volume sqrt(3)/4 a^2 c [m^3]
        Eigen::Array<double,1,SRCDFamilies::size> edgeComponent;   // (b.n)_k [m]; 0 for the pyramid and bipyramid
        Eigen::Array<double,1,SRCDFamilies::size> radiusScale;     // lambda_k [m]
        Eigen::Array<double,1,SRCDFamilies::size> burgers;         // |b_k| [m]; 0 for the pyramid and bipyramid
        const double b_b;               // base-edge partial (c/2)/sqrt(6) [m]
        const double b_pi;              // inclined-edge partial (c/2)/sqrt(2) [m]
        const double b_e;               // equator partial of the bipyramid, = b_pi [m]
        const double s_tilde;           // slant-height factor of the pyramid
        const double l_tilde;           // inclined-edge factor of the pyramid
        const double ledgeHeight;       // h = Omega / (a d_{10-11}) [m]

        SRCDLatticeGeometry(const double& a_SI,const double& c_SI);
    };

    /*! The SRCD parameters of one material, read from a file of Library/SRCD/ by MoDELib's TextFileParser.
     *
     *  The file holds the kernels' inputs in SI (energies in eV), the specimen's conditions and the closure settings.
     *  Every input is kept by name in `inputs`; the ones the module uses so far are also members. The lattice geometry
     *  is computed from a and c (`geometry`), never read.
     *
     *  The template argument is the space dimension of the host (DefectiveCrystal); SRCD is three-dimensional.
     */
    template<int dim>
    struct SRCDParameters
    {
        static_assert(dim==3,"SRCD is three-dimensional");

        const std::string fileName;
        const std::map<std::string,double> inputs;          // every numeric entry of the file, by name
        const SRCDLatticeGeometry geometry;

        // transport (manuscript eq:Dtensor, eq:Emsplit, eq:Deff)
        const double d0;                                    // D_0 [m^2/s]
        Eigen::Array<double,1,SRCDSpecies::size> migrationEnergy;  // E^m_eff [eV]
        Eigen::Array<double,1,SRCDSpecies::size> migrationSplit;   // Delta E^m = E_33 - E_22 [eV]
        const double formationEnergyVacancy;                // E^f_v [eV]

        // the specimen's conditions (manuscript eq:rhoN0-group, eq:cascade-fraction-specimen)
        const double networkDensityMultiplier;
        const double prismaticCascadePartition;
        const double trapSiteDensity;                       // [1/m^3]
        const double grainBoundarySinkStrength;             // [1/m^2]

        // the closure (manuscript sec:moments)
        const std::string closure;
        const double closureWidthFloor;
        const double closureActivationNumber;
        const double closureActivationWidth;

        SRCDParameters(const std::string& fileName_in);

        double input(const std::string& name) const;        // an entry of the file; throws if it has none
    };

    /*! Reads every `name=number;` entry of a parameter file with TextFileParser. */
    std::map<std::string,double> readSRCDInputs(const std::string& fileName);
}
#endif
