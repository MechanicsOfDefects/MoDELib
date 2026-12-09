/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

// SRCD PR 2: writes the layout of SRCDState (entries, blocks, weights) as text for
// python/srcd/validation/validate_pr.py, which holds it equal to the declaration of python/srcd/network/.
//
// Usage: SRCDStateLayout OUTPUT_FILE
//   lines "entry <index> <name> <host weight> <vacancy ledger> <interstitial ledger>",
//         "block <name> <first> <last>", "size <n>", "unknowns <n>"

#include <fstream>
#include <iostream>

#include <SRCDState.h>

using namespace model;

int main(int argc,char** argv)
{
    if(argc!=2)
    {
        std::cerr<<"usage: SRCDStateLayout OUTPUT_FILE"<<std::endl;
        return 2;
    }
    std::ofstream out(argv[1]);
    out<<"size "<<SRCDState::size<<"\n"<<"unknowns "<<SRCDState::unknowns<<"\n";
    for(int k=0;k<SRCDState::size;++k)
    {
        if(SRCDState::index(SRCDState::names[k])!=k)
        {
            std::cerr<<"SRCDState::index does not invert names at "<<k<<std::endl;
            return 1;
        }
        out<<"entry "<<k<<" "<<SRCDState::names[k]<<" "<<SRCDState::hostWeights[k]<<" "
           <<SRCDState::vacancyLedger[k]<<" "<<SRCDState::interstitialLedger[k]<<"\n";
    }
    for(int b=0;b<SRCDState::blockCount;++b)
    {
        out<<"block "<<SRCDState::blockNames[b]<<" "<<SRCDState::blocks[b].first<<" "<<SRCDState::blocks[b].second
           <<"\n";
    }
    return out.good()?0:1;
}
