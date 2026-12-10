/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDDoseSchedule_H_
#define model_SRCDDoseSchedule_H_

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace model
{
    /*! The dose schedule of the mean field (manuscript sec:surrogate: "run from a pristine state to the dose of each
     *  measurement at its temperature"; sec:split: the dose gamma = int G dt is the marching variable): the displacement
     *  rate G as a function of time, constant on each segment. An irradiation is one segment; an irradiation followed
     *  by an anneal is two, the second at G = 0. Within a segment the right-hand side does not depend on time.
     */
    struct SRCDDoseSchedule
    {
        struct Segment
        {
            double displacementRate=0.0;   // G [dpa/s], held over the segment
            double endTime=0.0;            // [s]; the segment runs from the previous end (0 for the first) to here
        };

        std::vector<Segment> segments;

        SRCDDoseSchedule()=default;

        explicit SRCDDoseSchedule(const std::vector<Segment>& s) : segments(s)
        {
            if(segments.empty()) throw std::invalid_argument("SRCDDoseSchedule: at least one segment");
            double previous(0.0);
            for(std::size_t k=0;k<segments.size();++k)
            {
                if(!(segments[k].displacementRate>=0.0) || !std::isfinite(segments[k].displacementRate))
                {
                    throw std::invalid_argument("SRCDDoseSchedule: segment "+std::to_string(k)
                                                +": the displacement rate is a finite number >= 0");
                }
                if(!(segments[k].endTime>previous) || !std::isfinite(segments[k].endTime))
                {
                    throw std::invalid_argument("SRCDDoseSchedule: segment "+std::to_string(k)
                                                +": the end times must increase");
                }
                previous=segments[k].endTime;
            }
        }

        //! An irradiation at G to a final dose, then an anneal of the given duration (none at 0).
        static SRCDDoseSchedule irradiation(const double& G,const double& finalDose,const double& annealDuration=0.0)
        {
            if(!(G>0.0) || !(finalDose>0.0)) throw std::invalid_argument("SRCDDoseSchedule: G and the dose are positive");
            std::vector<Segment> s{{G,finalDose/G}};
            if(annealDuration>0.0) s.push_back({0.0,finalDose/G+annealDuration});
            return SRCDDoseSchedule(s);
        }

        std::size_t size() const { return segments.size(); }
        double endTime() const { return segments.back().endTime; }
        double startTime(const std::size_t& k) const { return k==0? 0.0 : segments[k-1].endTime; }

        //! The segment holding time t (the last at and beyond the end).
        std::size_t segmentAt(const double& t) const
        {
            for(std::size_t k=0;k<segments.size();++k) if(t<segments[k].endTime) return k;
            return segments.size()-1;
        }

        //! gamma(t) = int_0^t G dt [dpa]
        double doseAt(const double& t) const
        {
            double dose(0.0), previous(0.0);
            for(const Segment& s : segments)
            {
                if(t<=previous) break;
                const double upper(t<s.endTime? t : s.endTime);
                dose+=s.displacementRate*(upper-previous);
                previous=s.endTime;
            }
            return dose;
        }

        //! The time at which the dose is first reached (within the irradiating segments).
        double timeAtDose(const double& dose) const
        {
            double reached(0.0), previous(0.0);
            for(const Segment& s : segments)
            {
                const double added(s.displacementRate*(s.endTime-previous));
                if(s.displacementRate>0.0 && reached+added>=dose) return previous+(dose-reached)/s.displacementRate;
                reached+=added;
                previous=s.endTime;
            }
            throw std::invalid_argument("SRCDDoseSchedule: the dose is beyond the schedule");
        }
    };
}
#endif
