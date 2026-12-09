/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDAdmissible_H_
#define model_SRCDAdmissible_H_

#include <SRCDParameters.h>
#include <SRCDState.h>

namespace model
{
    /*! The kernels' consistency rule on a state (the manuscript's empty-family rule): a family is evaluated as empty
     *  when it holds fewer than 1e-100 clusters or defects per host atom (a floor of representation), or when its
     *  moments are not a family's (a non-positive second moment, or fewer defects than clusters). Shared by the mean
     *  field (SRCDMeanField, PR 6) and the fast step (SRCDFastStep, PR 8), which applies it to the immobile state
     *  interpolated to a quadrature point, as AIMMS's MobileKinetics applies SurrogateKernel::admissible. It needs no
     *  SUNDIALS.
     */
    struct SRCDAdmissible
    {
        static constexpr int N=SRCDState::size;
        static constexpr int F=SRCDFamilies::size;
        static constexpr double representableFamilyFloor=1e-100;

        static int numberIndex(const int& k) { return SRCDState::blocks[SRCDState::numberOfClusters].first+k; }
        static int contentIndex(const int& k) { return SRCDState::blocks[SRCDState::storedDefects].first+k; }
        static int secondMomentIndex(const int& k) { return SRCDState::blocks[SRCDState::secondMoment].first+k; }

        //! The state as the kernels evaluate it (z); returns how many families the consistency rule emptied.
        static int admissible(const double* y,double* z)
        {
            int emptied(0);
            for(int i=0;i<N;++i) z[i]=y[i];
            for(int k=0;k<F;++k)
            {
                const int n(numberIndex(k)), c(contentIndex(k)), q(secondMomentIndex(k));
                if(z[n]<representableFamilyFloor || z[c]<representableFamilyFloor)
                {
                    z[n]=z[c]=z[q]=0.0;
                }
                else if(!(z[q]>0.0) || z[c]<z[n])
                {
                    z[n]=z[c]=z[q]=0.0;
                    ++emptied;
                }
            }
            return emptied;
        }
    };
}
#endif
