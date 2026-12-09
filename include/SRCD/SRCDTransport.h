/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDTransport_H_
#define model_SRCDTransport_H_

#include <cmath>
#include <stdexcept>
#include <utility>

#include <Eigen/Dense>

#include <SRCDParameters.h>

namespace model
{
    /*! The anisotropic transport of the four mobile species (manuscript eq:Dtensor, eq:Emsplit, eq:pm, eq:pinned-pm,
     *  eq:Deff, eq:Dten). Axis 3 of the crystal frame is [0001]; a grain's tensor is C2G D C2G^T, with C2G the rotation
     *  from crystal to laboratory axes, as ClusterDynamicsParameters rotates its tensors.
     */
    struct SRCDTransport
    {
        typedef Eigen::Matrix<double,3,3> MatrixDim;

        //! E^m_22 = E_eff - Delta E / 3 [eV] (eq:Emsplit)
        static double basalMigrationEnergy(const double& effective,const double& split)
        {
            return effective-split/3.0;
        }

        //! E^m_33 = E_eff + 2 Delta E / 3 [eV] (eq:Emsplit)
        static double axialMigrationEnergy(const double& effective,const double& split)
        {
            return effective+2.0*split/3.0;
        }

        //! p^m(T) = exp(-Delta E / (6 kB T)) (eq:pm, eq:pinned-pm)
        static double anisotropy(const double& split,const double& T)
        {
            return std::exp(-split/(6.0*SRCDConstants::kB_eV*T));
        }

        //! Dbar^m(T) = D_0 exp(-E_eff / kB T) = (det D^m)^(1/3) [m^2/s] (eq:Deff)
        static double meanDiffusivity(const double& d0,const double& effective,const double& T)
        {
            return d0*std::exp(-effective/(SRCDConstants::kB_eV*T));
        }

        //! diag(D_0 e^{-E_22/kT}, D_0 e^{-E_22/kT}, D_0 e^{-E_33/kT}) [m^2/s] (eq:Dtensor)
        static MatrixDim crystalTensor(const double& d0,const double& effective,const double& split,const double& T)
        {
            const double kT(SRCDConstants::kB_eV*T);
            const double d22(d0*std::exp(-basalMigrationEnergy(effective,split)/kT));
            const double d33(d0*std::exp(-axialMigrationEnergy(effective,split)/kT));
            return Eigen::Vector3d(d22,d22,d33).asDiagonal();
        }

        //! C2G D C2G^T, the tensor of a grain in the laboratory frame [m^2/s] (eq:Dten)
        static MatrixDim laboratoryTensor(const MatrixDim& crystal,const MatrixDim& C2G)
        {
            if((C2G.transpose()*C2G-MatrixDim::Identity()).cwiseAbs().maxCoeff()>1e-10)
            {
                throw std::runtime_error("SRCDTransport: the grain orientation is not a rotation (C2G^T C2G differs from I by more than 1e-10)");
            }
            return C2G*crystal*C2G.transpose();
        }

        //! c^{v,eq}(T) = exp(-E^f_v / kB T), the thermal vacancy fraction (tab:S-mobile)
        static double equilibriumVacancyFraction(const double& formationEnergy,const double& T)
        {
            return std::exp(-formationEnergy/(SRCDConstants::kB_eV*T));
        }

        //! g(p) = 2 / (1 + p^-3) = A_c(p) / A_a(p) (eq:window)
        static double orientationRatio(const double& p)
        {
            return 2.0/(1.0+std::pow(p,-3));
        }

        //! The coexistence window of eq:window: x_a / x_c = g(p^v) / g(p^i); open exactly when Delta E^i > Delta E^v,
        //! decided on the splits (p decreases with the split), so that it is exact where the two exponentials round to
        //! one double.
        static std::pair<double,bool> coexistenceWindow(const double& splitInterstitial,const double& splitVacancy,const double& T)
        {
            return std::make_pair(orientationRatio(anisotropy(splitVacancy,T))/orientationRatio(anisotropy(splitInterstitial,T)),
                                  splitInterstitial>splitVacancy);
        }

        //! The tensor of species s of a parameter set at temperature T in a grain of orientation C2G.
        template<int dim>
        static MatrixDim tensor(const SRCDParameters<dim>& p,const int& s,const double& T,const MatrixDim& C2G)
        {
            return laboratoryTensor(crystalTensor(p.d0,p.migrationEnergy(s),p.migrationSplit(s),T),C2G);
        }
    };
}
#endif
