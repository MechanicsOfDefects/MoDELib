/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_SRCDState_H_
#define model_SRCDState_H_

#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace model
{
    /*! The pointwise state of the SRCD model (manuscript tab:S-state, sec:ledger): four mobile concentrations, the
     *  three moments (n, c, q) of the ten families, the network density, the six accumulators and the two
     *  grain-boundary ledgers; 43 entries, of which the first 35 are the unknowns of eq:Neq.
     *
     *  The entries are named, so that every rate, record and test addresses an entry by its name; the order is the
     *  table's and is held equal to python/srcd/network/declaration.py (PR 2's validation).
     */
    struct SRCDState
    {
        static constexpr int size=43;
        static constexpr int unknowns=35;   // eq:Neq

        static constexpr std::array<const char*,size> names={
            "c_v","c_i","c_2i","c_3i",
            "n_a1","n_a2","n_a3","n_a1v","n_a2v","n_a3v","n_sfp","n_sfbp","n_cf","n_cp",
            "c_a1","c_a2","c_a3","c_a1v","c_a2v","c_a3v","c_sfp","c_sfbp","c_cf","c_cp",
            "q_a1","q_a2","q_a3","q_a1v","q_a2v","q_a3v","q_sfp","q_sfbp","q_cf","q_cp",
            "rho_N",
            "production_v","recombination_v","sink_v","production_i","recombination_i","sink_i",
            "boundary_loops_v","boundary_loops_i"};

        /*! The blocks of tab:S-state, each [first, last). */
        enum Block {mobileSpecies, numberOfClusters, storedDefects, secondMoment, network, accumulators,
                    boundaryLedgers, blockCount};
        static constexpr std::array<const char*,blockCount> blockNames={
            "mobile_species","number_of_clusters","stored_defects","second_moment","network","accumulators",
            "boundary_ledgers"};
        static constexpr std::array<std::pair<int,int>,blockCount> blocks={{
            {0,4},{4,14},{14,24},{24,34},{34,35},{35,41},{41,43}}};

        /*! u of eq:walker: the signed defect content of each entry (+ interstitial, - vacancy), 0 elsewhere. */
        static constexpr std::array<int,size> hostWeights={
            -1,1,2,3,
            0,0,0,0,0,0,0,0,0,0,
            1,1,1,-1,-1,-1,-1,-1,-1,-1,
            0,0,0,0,0,0,0,0,0,0,
            0,
            0,0,0,0,0,0,
            0,0};

        /*! The two inventories of eq:inventories as rows every reaction leaves unchanged:
         *  V_tot - production_v + recombination_v + sink_v + boundary_loops_v, and the same for I. */
        static constexpr std::array<int,size> vacancyLedger={
            1,0,0,0,
            0,0,0,0,0,0,0,0,0,0,
            0,0,0,1,1,1,1,1,1,1,
            0,0,0,0,0,0,0,0,0,0,
            0,
            -1,1,1,0,0,0,
            1,0};
        static constexpr std::array<int,size> interstitialLedger={
            0,1,2,3,
            0,0,0,0,0,0,0,0,0,0,
            1,1,1,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,0,0,
            0,
            0,0,0,-1,1,1,
            0,1};

        /*! The index of a named entry; throws for an unknown name. */
        static int index(const std::string& name)
        {
            for(int k=0;k<size;++k)
            {
                if(name==names[k])
                {
                    return k;
                }
            }
            throw std::runtime_error("SRCDState: no entry named "+name);
        }
    };
}
#endif
