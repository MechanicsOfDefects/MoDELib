/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 *
 * Copied from AIMMS at commit 908940e (material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/
 * kinetics/closure/family_geometry.hpp), converted to MoDELib: class SRCDFamilyGeometry with static members, the
 * families indexed in the order of SRCDFamilies. Declared in include/SRCD/COPIED_FROM_AIMMS.md.
 */

#ifndef model_SRCDFamilyGeometry_H_
#define model_SRCDFamilyGeometry_H_

#include <cmath>

namespace model
{
    /*! The geometry of the ten immobile families (manuscript tab:cd-families, eq:radius, eq:Rsfp, eq:sfp-shape,
     *  eq:Rsfbp, eq:fbasal, eq:Esfp, eq:Lbasal, eq:gate-removal).
     *
     *  Families in the order of SRCDFamilies: a1 a2 a3 (prismatic interstitial loops), a1v a2v a3v (prismatic vacancy
     *  loops), sfp (pyramid), sfbp (bipyramid), cf (faulted basal loop), cp (perfect basal loop).
     *  Every length grows as l = lambda sqrt(m): R = lambda sqrt(m), lambda = sqrt(Omega/(pi (b.n))) for a loop;
     *  m = L^2/(2a^2) for the pyramid, m = L^2/a^2 for the bipyramid; s_tilde = sqrt((c/a)^2/9 + 1/12),
     *  l_tilde = sqrt((c/a)^2/9 + 1/3). No value of tab:F11 is in this class: every length reaches it as an argument.
     */
    struct SRCDFamilyGeometry
    {
        static constexpr double pi=3.14159265358979323846;
        static constexpr double sqrtThree=1.73205080756887729353;

        enum Family : int {a1=0,a2,a3,a1v,a2v,a3v,sfp,sfbp,cf,cp};
        enum Shape : int {loop=0,pyramid,bipyramid};
        enum Habit : int {prismatic=0,basal};
        enum Character : int {interstitial=0,vacancy};

        static constexpr Shape shapeOf(const int& k)
        {
            return k==sfp? pyramid : (k==sfbp? bipyramid : loop);
        }
        static constexpr Habit habitOf(const int& k)
        {
            return (k==sfp || k==sfbp || k==cf || k==cp)? basal : prismatic;
        }
        static constexpr Character characterOf(const int& k)
        {
            return (k==a1 || k==a2 || k==a3)? interstitial : vacancy;
        }
        static constexpr int polarityOf(const int& k)
        {
            return characterOf(k)==interstitial? +1 : -1;
        }
        static constexpr bool isLoop(const int& k)
        {
            return shapeOf(k)==loop;
        }

        //! l = lambda sqrt(m)
        template <class T>
        static T lengthOfSize(const T& lambda, const T& size)
        {
            using std::sqrt;
            if(size<=0.0) return T(0.0);
            return lambda*sqrt(size);
        }

        //! m = (l/lambda)^2
        template <class T>
        static T sizeOfLength(const T& lambda, const T& length)
        {
            const T ratio(length/lambda);
            return ratio*ratio;
        }

        //! eq:radius: lambda = sqrt(Omega/(pi (b.n)))
        template <class T>
        static T loopRadiusScale(const T& omega, const T& edgeComponent)
        {
            using std::sqrt;
            return sqrt(omega/(pi*edgeComponent));
        }

        //! eq:radius: pi R^2 (b.n)/Omega
        template <class T>
        static T loopContent(const T& radius, const T& edgeComponent, const T& omega)
        {
            return pi*radius*radius*edgeComponent/omega;
        }

        template <class T> static T loopArea(const T& radius) { return pi*radius*radius; }
        template <class T> static T loopPerimeter(const T& radius) { return 2.0*pi*radius; }

        //! eq:radius: rho = 2 pi R N
        template <class T>
        static T lineDensity(const T& radius, const T& numberDensity) { return 2.0*pi*radius*numberDensity; }

        //! eq:Rsfp, eq:Rsfbp
        template <class T> static T pyramidContent(const T& baseEdge, const T& a) { return baseEdge*baseEdge/(2.0*a*a); }
        template <class T> static T bipyramidContent(const T& baseEdge, const T& a) { return baseEdge*baseEdge/(a*a); }

        template <class T>
        struct PyramidShape
        {
            T tanPhi;               // 2 (c/a)/sqrt(3)
            T apexHeightPerEdge;    // h/L = (c/a)/3
            T slantHeightFactor;    // s_tilde
            T inclinedEdgeFactor;   // l_tilde
        };

        //! eq:sfp-shape
        template <class T>
        static PyramidShape<T> pyramidShape(const T& cOverA)
        {
            using std::sqrt;
            const T ninth(cOverA*cOverA/9.0);
            return {2.0*cOverA/sqrtThree,cOverA/3.0,sqrt(ninth+1.0/12.0),sqrt(ninth+1.0/3.0)};
        }

        template <class T> static T baseArea(const T& baseEdge) { return sqrtThree/4.0*baseEdge*baseEdge; }
        template <class T> static T pyramidalFaceArea(const T& baseEdge, const T& sTilde) { return 0.5*sTilde*baseEdge*baseEdge; }

        template <class T>
        struct FaultAreas
        {
            T basal;
            T pyramidal;
        };

        //! The fault areas of one cluster of base edge L (pyramid, bipyramid) or radius R (loops).
        template <class T>
        static FaultAreas<T> faultAreas(const int& k, const T& length, const T& sTilde)
        {
            switch(shapeOf(k))
            {
                case pyramid: return {baseArea(length),3.0*pyramidalFaceArea(length,sTilde)};
                case bipyramid: return {T(0.0),6.0*pyramidalFaceArea(length,sTilde)};
                case loop:
                default: return {k==cf? loopArea(length) : T(0.0),T(0.0)};
            }
        }

        //! The fault areas per stored defect (eq:fbasal): independent of the size.
        template <class T>
        static FaultAreas<T> faultAreasPerDefect(const int& k, const T& a, const T& sTilde)
        {
            const T a2(a*a);
            switch(k)
            {
                case sfp: return {sqrtThree/2.0*a2,3.0*sTilde*a2};
                case sfbp: return {T(0.0),3.0*sTilde*a2};
                case cf: return {sqrtThree/2.0*a2,T(0.0)};
                default: return {T(0.0),T(0.0)};
            }
        }

        template <class T>
        struct EdgeLengths
        {
            T base;
            T inclined;
        };

        //! eq:Esfp, eq:Lbasal; the perimeter of a loop.
        template <class T>
        static EdgeLengths<T> edgeLengths(const int& k, const T& length, const T& lTilde)
        {
            switch(shapeOf(k))
            {
                case pyramid: return {3.0*length,3.0*lTilde*length};
                case bipyramid: return {3.0*length,6.0*lTilde*length};
                case loop:
                default: return {loopPerimeter(length),T(0.0)};
            }
        }

        template <class T>
        static T totalLineLength(const int& k, const T& lambda, const T& size, const T& lTilde)
        {
            const EdgeLengths<T> e(edgeLengths(k,lengthOfSize(lambda,size),lTilde));
            return e.base+e.inclined;
        }

        //! eq:gate-removal: m_gb = (d/lambda)^2
        template <class T>
        static T boundaryGateSize(const T& distance, const T& lambda) { return sizeOfLength(lambda,distance); }
    };
}
#endif
