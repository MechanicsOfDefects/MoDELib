/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDSizeMeasures_H_
#define model_SRCDSizeMeasures_H_

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <SRCDFamilyGeometry.h>
#include <SRCDKinetics.h>
#include <SRCDLoopObservables.h>

namespace model
{
    /*! The measures of a crystal's state that sec:results-single-crystal reports (tab:zry2-crystal-size and its text),
     *  over the nodes A of a mesh with their volumes V_A = sum over the node's elements of V_e / 10 (eq:mixture).
     *
     *  A region mixture (AIMMS's volume_mixture of the size study's postprocess_study.py): for a habit, with each node's
     *  visible density N_vis,A and diameter d_vis,A at the 2 nm cut (eq:visible-observables, SRCDLoopObservables),
     *
     *      N = sum_A V_A N_vis,A / sum_A V_A,      d = sum_A V_A N_vis,A d_vis,A / sum_A V_A N_vis,A,
     *
     *  the sums over the region's nodes, and its volume fraction sum_region V_A / sum_all V_A. The regions:
     *  - the whole crystal (the table's entries);
     *  - the interior, the nodes farther than delta = 50 nm from an absorbing face, d_A > delta (the text's interior
     *    measures; the boundary region is its complement, the text's 100, 70, 42 and 17 %);
     *  - shells of the distance to the absorbing faces, [low, high) (AIMMS's boundary_profile);
     *  - the shells beside the prism faces and beside the basal faces of a box crystal (AIMMS's face_profiles): a node's
     *    distance to each pair of faces from the box's extent, its nearest face's axis (x or y: a prism face, z: the basal
     *    face, the crystal's axes [2-1-10], [01-10], [0001]), and only nodes farther than delta from every other face.
     *
     *  eq:mixture (AIMMS's loop_populations.mixture_distribution): the size distribution of a loop family over a region
     *  is the volume-weighted mixture of the nodal log-normals, binned in the diameter d = 2 lambda sqrt(m): bins of
     *  width w (0.5 nm, widened when more than 400 are needed) from the diameter of the family's smallest size m^min_k
     *  (eq:bin-def) to the diameter of the 6-sigma quantile of the widest node; per bin
     *
     *      f = sum_A V_A N_A F_A / sum_A V_A,
     *
     *  with F_A the fraction of the node's log-normal (eq:lognormal) in the bin (the tails below the smallest size and
     *  beyond the quantile in the first and last bins), and the density-weighted mean diameter and mean size in the
     *  bin (closed forms of the log-normal's partial moments). A monodisperse node is one bin. The bins sum to the
     *  region's volume mean of the family's number density.
     */
    struct SRCDSizeMeasures
    {
        typedef SRCDFamilyGeometry G;
        static constexpr double visibilityCut=2e-9;          // tab:zry2-crystal-size's caption: the 2 nm cut
        static constexpr double binningQuantile=6.0;         // AIMMS's BINNING_QUANTILE_Z
        static constexpr int mostBins=400;                   // AIMMS's MOST_BINS
        static constexpr double binWidth=0.5e-9;             // AIMMS's size_distribution_mixtures default

        //! The eight loop families of eq:mixture, in AIMMS's order (the pyramid and bipyramid are not loops).
        static std::vector<int> loopFamilies() { return {G::a1,G::a2,G::a3,G::a1v,G::a2v,G::a3v,G::cf,G::cp}; }

        static const char* familyName(const int& k)
        {
            static const char* names[]={"a1","a2","a3","a1v","a2v","a3v","sfp","sfbp","cf","cp"};
            return names[k];
        }

        struct Region
        {
            double volumeFraction=0.0;
            long nodes=0;
            std::array<double,4> visible{};     // N_a [1/m^3], d_a [m], N_c, d_c (d 0 where nothing is visible)
        };

        //! The visible observables of every node, per habit (0 prismatic, 1 basal): N_vis,A and d_vis,A.
        template <class Row>
        static std::vector<std::array<double,4>> nodalVisible(const std::vector<Row>& y,const SRCDKineticInputs& in)
        {
            std::vector<std::array<double,4>> v(y.size());
            const std::vector<int> habits[2]={SRCDLoopObservables::prismatic(),SRCDLoopObservables::basal()};
            for(size_t i=0;i<y.size();++i)
            {
                const SRCDLoopObservables::Population pop(SRCDLoopObservables::population(y[i].data(),in));
                for(int h=0;h<2;++h)
                {
                    const SRCDLoopObservables::Visible seen(SRCDLoopObservables::visible(pop,in,habits[h],visibilityCut));
                    v[i][2*h]=seen.density;
                    v[i][2*h+1]=seen.diameter;
                }
            }
            return v;
        }

        //! A region mixture over the nodes `inside` selects (the sums in node order).
        template <class Inside>
        static Region mixture(const std::vector<std::array<double,4>>& visible,const std::vector<double>& volumes,
                              const Inside& inside)
        {
            Region r;
            double all(0.0), total(0.0), counts[2]={0.0,0.0}, weighted[2]={0.0,0.0};
            for(size_t i=0;i<volumes.size();++i)
            {
                all+=volumes[i];
                if(!inside(i)) continue;
                ++r.nodes;
                total+=volumes[i];
                for(int h=0;h<2;++h)
                {
                    const double count(volumes[i]*visible[i][2*h]);
                    counts[h]+=count;
                    weighted[h]+=count*visible[i][2*h+1];
                }
            }
            r.volumeFraction=total/all;
            for(int h=0;h<2;++h)
            {
                r.visible[2*h]=total>0.0? counts[h]/total : 0.0;
                r.visible[2*h+1]=counts[h]>0.0? weighted[h]/counts[h] : 0.0;
            }
            return r;
        }

        //! Per node of a box crystal: the axis of its nearest face (0, 1: a prism face; 2: the basal face) and its
        //! distance to the nearest face of the two other axes (AIMMS's face_profiles: from the nodes' extent), in the
        //! positions' unit times `scale`. The distances are scaled before they are compared, as the study scales them
        //! to nm (np.minimum(nodes - min, max - nodes) * 1e9), so that a node equidistant from two faces, or at a
        //! shell's edge, falls where it falls in the study.
        template <class Point>
        static void faceAxes(const std::vector<Point>& x,std::vector<int>& axis,std::vector<double>& otherFaces,
                             const double& scale=1.0)
        {
            std::array<double,3> low, high;
            low.fill(std::numeric_limits<double>::infinity());
            high.fill(-std::numeric_limits<double>::infinity());
            for(const Point& p : x) for(int k=0;k<3;++k) { low[k]=std::min(low[k],double(p[k])); high[k]=std::max(high[k],double(p[k])); }
            axis.assign(x.size(),0);
            otherFaces.assign(x.size(),0.0);
            for(size_t i=0;i<x.size();++i)
            {
                std::array<double,3> d;
                for(int k=0;k<3;++k) d[k]=std::min(double(x[i][k])-low[k],high[k]-double(x[i][k]))*scale;
                // numpy's argmin and np.partition(d, 1)[1]: the first smallest, then the second smallest value
                int a(0);
                for(int k=1;k<3;++k) if(d[k]<d[a]) a=k;
                std::array<double,3> sorted(d);
                std::sort(sorted.begin(),sorted.end());
                axis[i]=a;
                otherFaces[i]=sorted[1];
            }
        }

        // ── the profiles against the distance to the absorbing faces (fig:pc-gb-1, AIMMS's boundary_profiles) ────
        /*! numpy's linspace(0, max d, bins + 1): edge i is i (max d / bins), the last exactly max d. */
        static std::vector<double> profileEdges(const std::vector<double>& d,const int& bins)
        {
            const double top(*std::max_element(d.begin(),d.end()));
            std::vector<double> e(bins+1);
            const double step(top/bins);
            for(int i=0;i<bins;++i) e[i]=i*step;
            e[bins]=top;
            return e;
        }

        /*! Per bin of `edges` (numpy's digitize - 1, clipped to the bins: a node at max d in the last), the volume
         *  weight sum V_A and the V_A-weighted means of every entry (raw) and of max(entry, 0); empty bins carry 0. */
        template <class Row>
        static void profile(const std::vector<Row>& y,const std::vector<double>& volumes,const std::vector<double>& d,
                            const std::vector<double>& edges,std::vector<double>& weight,std::vector<Row>& raw,
                            std::vector<Row>& clipped)
        {
            const size_t B(edges.size()-1);
            weight.assign(B,0.0);
            raw.assign(B,Row{});
            clipped.assign(B,Row{});
            for(size_t i=0;i<y.size();++i)
            {
                const long up(std::upper_bound(edges.begin(),edges.end(),d[i])-edges.begin());
                const size_t b(static_cast<size_t>(std::min<long>(std::max<long>(up-1,0),static_cast<long>(B)-1)));
                weight[b]+=volumes[i];
                for(size_t e=0;e<y[i].size();++e)
                {
                    raw[b][e]+=volumes[i]*y[i][e];
                    clipped[b][e]+=volumes[i]*std::max(y[i][e],0.0);
                }
            }
            for(size_t b=0;b<B;++b) if(weight[b]>0.0) for(size_t e=0;e<raw[b].size();++e) { raw[b][e]/=weight[b]; clipped[b][e]/=weight[b]; }
        }

        /*! The V_A-weighted means of every entry over the nodes `inside` selects (AIMMS's interior_means), and their
         *  volume fraction. */
        template <class Row,class Inside>
        static Row regionMeans(const std::vector<Row>& y,const std::vector<double>& volumes,const Inside& inside,double& fraction)
        {
            Row m{};
            double total(0.0), all(0.0);
            for(size_t i=0;i<y.size();++i)
            {
                all+=volumes[i];
                if(!inside(i)) continue;
                total+=volumes[i];
                for(size_t e=0;e<m.size();++e) m[e]+=volumes[i]*y[i][e];
            }
            if(total>0.0) for(double& x : m) x/=total;
            fraction=total/all;
            return m;
        }

        // ── eq:mixture ────────────────────────────────────────────────────────────────────────────────────────────
        struct Distribution
        {
            std::vector<double> edges;          // bin edges in the diameter [m]
            std::vector<double> density;        // [1/m^3] per bin
            std::vector<double> meanDiameter;   // [m] per bin, 0 where empty
            std::vector<double> meanSize;       // per bin, 0 where empty
            double total=0.0;                   // the region's volume mean of the number density [1/m^3]
            long nodes=0, populated=0;
        };

        static double ndtr(const double& z) { return 0.5*std::erfc(-z/std::sqrt(2.0)); }

        //! eq:mixture of family k over the nodes `inside` selects.
        template <class Row,class Inside>
        static Distribution distribution(const std::vector<Row>& y,const std::vector<double>& volumes,
                                         const SRCDKineticInputs& in,const int& k,const Inside& inside)
        {
            Distribution D;
            const double lam(in.lambda[k]), smallest(in.mMin[k]);
            double totalVolume(0.0);
            std::vector<double> N, m, s, mu, V;
            for(size_t i=0;i<y.size();++i)
            {
                if(!inside(i)) continue;
                ++D.nodes;
                totalVolume+=volumes[i];
                const SRCDLoopObservables::Population p(SRCDLoopObservables::population(y[i].data(),in));
                if(p.numberDensity[k]>0.0 && p.meanSize[k]>0.0 && volumes[i]>0.0)
                {
                    const double s2(std::max(std::log(std::max(p.width[k],1.0)),0.0));
                    N.push_back(p.numberDensity[k]); m.push_back(p.meanSize[k]); V.push_back(volumes[i]);
                    s.push_back(std::sqrt(s2)); mu.push_back(std::log(p.meanSize[k])-0.5*s2);
                }
            }
            D.populated=static_cast<long>(N.size());
            double width(binWidth);
            if(N.empty() || !(totalVolume>0.0))
            {
                D.edges={0.0,width}; D.density={0.0}; D.meanDiameter={0.0}; D.meanSize={0.0};
                return D;
            }
            const double dLow(2.0*lam*std::sqrt(smallest));
            double mHigh(-std::numeric_limits<double>::infinity()), mLargest(0.0);
            for(size_t a=0;a<N.size();++a)
            {
                mHigh=std::max(mHigh,s[a]>0.0? std::exp(mu[a]+binningQuantile*s[a]) : m[a]);
                mLargest=std::max(mLargest,m[a]);
            }
            const double dHigh(std::max({2.0*lam*std::sqrt(mHigh),dLow+width,2.0*lam*std::sqrt(mLargest)+width}));
            if((dHigh-dLow)/width>mostBins) width=(dHigh-dLow)/mostBins;
            const long kLow(static_cast<long>(std::floor(dLow/width))), kHigh(static_cast<long>(std::ceil(dHigh/width)));
            for(long j=kLow;j<=kHigh;++j) D.edges.push_back(width*static_cast<double>(j));
            const size_t B(D.edges.size()-1);
            std::vector<double> mEdges(D.edges.size()), logM(D.edges.size());
            for(size_t e=0;e<D.edges.size();++e)
            {
                const double r(D.edges[e]/(2.0*lam));
                mEdges[e]=r*r;
                logM[e]=std::log(std::max(mEdges[e],1e-300));
            }
            std::vector<double> binned(B,0.0), half(B,0.0), first(B,0.0);
            std::vector<double> z(D.edges.size());
            for(size_t a=0;a<N.size();++a)
            {
                const double weight(V[a]*N[a]);
                if(s[a]>0.0)
                {
                    for(size_t e=0;e<z.size();++e) z[e]=(logM[e]-mu[a])/s[a];
                    z.front()=-std::numeric_limits<double>::infinity();
                    z.back()=std::numeric_limits<double>::infinity();
                    const double h(std::exp(0.5*mu[a]+s[a]*s[a]/8.0)), f(std::exp(mu[a]+0.5*s[a]*s[a]));
                    for(size_t b=0;b<B;++b)
                    {
                        const double fraction(ndtr(z[b+1])-ndtr(z[b]));
                        binned[b]+=weight*(fraction>0.0? fraction : 0.0);
                        half[b]+=weight*(ndtr(z[b+1]-0.5*s[a])-ndtr(z[b]-0.5*s[a]))*h;
                        first[b]+=weight*(ndtr(z[b+1]-s[a])-ndtr(z[b]-s[a]))*f;
                    }
                }
                else
                {   // monodisperse: the bin of the mean size (numpy's searchsorted(side="right") - 1, clipped)
                    const long upper(std::upper_bound(mEdges.begin(),mEdges.end(),m[a])-mEdges.begin());
                    const size_t b(static_cast<size_t>(std::min<long>(std::max<long>(upper-1,0),static_cast<long>(B)-1)));
                    binned[b]+=weight;
                    half[b]+=weight*std::sqrt(m[a]);
                    first[b]+=weight*m[a];
                }
                D.total+=weight;
            }
            D.total/=totalVolume;
            D.density.resize(B); D.meanDiameter.resize(B); D.meanSize.resize(B);
            for(size_t b=0;b<B;++b)
            {
                D.density[b]=binned[b]/totalVolume;
                D.meanDiameter[b]=binned[b]>0.0? 2.0*lam*half[b]/binned[b] : 0.0;
                D.meanSize[b]=binned[b]>0.0? first[b]/binned[b] : 0.0;
            }
            return D;
        }
    };
}
#endif
