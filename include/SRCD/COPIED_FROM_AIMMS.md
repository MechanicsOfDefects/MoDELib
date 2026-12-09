# What the SRCD module copies from AIMMS

The SRCD part of AIMMS is public under GPL v2, and MoDELib may copy from it (migration plan, `decision:srcd-public`),
on four conditions:

1. MoDELib's own infrastructure comes first (`SimplicialMesh`, `GmshReader`, `LagrangeElement`, `TextFileParser`,
   `include/FEM`, Eigen); a piece is copied only where MoDELib has nothing that does the job.
2. Nothing of AIMMS is a dependency in any form: no include path, library, Python import, submodule or build step
   reaches AIMMS. A copied piece is converted to MoDELib's names and conventions and lives in this repository.
3. Every copy is declared here: what, from which file of AIMMS at which commit, why, and how it is checked.
4. A copied kernel is checked against AIMMS bit for bit with the same compiler flags, then to round-off.

The reference is AIMMS at commit `908940e`, read only through `git archive`; nothing is changed in AIMMS.

| What | AIMMS source (at `908940e`) | Where in MoDELib | Why copied | Check |
|---|---|---|---|---|
| AIMMS's stoichiometry, as reference data only: the state, the weights and every edge's tail, head, role and deposits | `model/kinetics/generated/rate_equation_structure.json` (SHA-256 in the bundle) | `tests/srcd/reference/pr02_reaction_graph/values.json`, written by `export_aimms_references.py --case pr02_reaction_graph` | The V2 reference of PR 2; no code reads it but the validation | PR 2: the declaration written anew from the manuscript equals it entry by entry on the 142 common edges; the 27 edges AIMMS has beyond the manuscript are findings |
| The parameter values of Zircaloy-2 (Harte's specimen) at 573 K: the 162 kernel inputs, the specimen's conditions, the closure settings | the run record `20261202_160132_908940e_zry2_573K_cube_600nm_to_30dpa_tensor_nsub2` (`parameters_used.json`, `provenance.json`, `specimen_fit.json`), which holds the stage-m values of `parameters/stage_m_fit_values.json` | `Library/SRCD/Zircaloy2_Harte_573K.txt`, written by `python/srcd/tools/convert_parameters.py`; the parameter record beside it | Data: the fitted values are the manuscript's, not code | The file's header holds the records' SHA-256; `TextFileParser` reads every one of the 162 kernel inputs as the record's double (PR 1); the lattice geometry MoDELib derives equals the file's within AIMMS's one-ulp change (PR 1); `derived_by_the_kernels` (`m_min`, `m_col_star`, `m_dis`) waits for the basal energies (PR 4) |

## Written anew, not copied

Code written for MoDELib from the manuscript's equations, in MoDELib's conventions, and checked against AIMMS's
reference bundles (V2) and the manuscript (V1). AIMMS's code was read as the reference, never copied.

| What | Manuscript | Where in MoDELib | AIMMS reference (at `908940e`) | Check |
|---|---|---|---|---|
| The parameter file's reader | `sec:mig-parameters` (plan) | `SRCDParameters<dim>` on `TextFileParser` (`include/SRCD/SRCDParameters.h`, `src/SRCD/SRCDParameters.cpp`) | `model/kinetic_parameters.py` | PR 1: every input the record's double |
| The lattice geometry: Omega, lambda_k, (b.n)_k, b_k, the partials, s~, l~, h | `tab:cd-families`, `eq:radius`, `eq:Rsfp`, `eq:Rsfbp`, `eq:sfp-shape`, `sec:S-basal-data` | `SRCDLatticeGeometry` (in SI, from a and c) | `model/derived_quantities.py` (in nm) | PR 1: V2 within AIMMS's one-ulp change; V1; B02 |
| The transport: E_22, E_33, p, Dbar, the tensor in the crystal and laboratory frames, c^{v,eq}, the coexistence window | `eq:Dtensor`, `eq:Emsplit`, `eq:pm`, `eq:pinned-pm`, `eq:Deff`, `eq:Dten`, `eq:window`, `tab:S-mobile` | `SRCDTransport` (`include/SRCD/SRCDTransport.h`) | `model/transport_tensors.py` | PR 1: V2 within AIMMS's one-ulp change at 50 temperatures and three orientations; V1; B13; B14's window |
| The physical constants | CODATA 2018 | `SRCDConstants` | `BOLTZMANN_EV_PER_K` | the same exact values; MoDELib's rounded kB values are not used |
| The reaction graph: the 142 edges of P1 to P15 and J^min, their deposits, and the ledger columns by one rule | `tab:rag-processes`, `tab:reduced-walk`, `eq:walker`, `eq:nu`, `eq:inventories`, `eq:coal-cp`, `eq:rhoN`, `eq:rhoN-rad`, `eq:SvL`, `eq:bc` | `python/srcd/network/declaration.py`; the walker example `python/srcd/network/walker_example.py` | `model/network_declaration.py` (its generated structure file) | PR 2: B03 on every internal edge; every edge closes both inventories; V2 exact on every deposit |
| The state: 43 named entries, the blocks, the host weights and the two ledger rows | `tab:S-state`, `eq:Neq`, `eq:walker`, `eq:inventories` | `SRCDState` (`include/SRCD/SRCDState.h`) | the structure file's `state` and `weights` | PR 2: equal to the declaration and to AIMMS's, exactly |
