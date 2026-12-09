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
| The parameter values of Zircaloy-2 (Harte's specimen) at 573 K: the 162 kernel inputs, the specimen's conditions, the closure settings | the run record `20261202_160132_908940e_zry2_573K_cube_600nm_to_30dpa_tensor_nsub2` (`parameters_used.json`, `provenance.json`, `specimen_fit.json`), which holds the stage-m values of `parameters/stage_m_fit_values.json` | `Library/SRCD/Zircaloy2_Harte_573K.txt`, written by `python/srcd/tools/convert_parameters.py`; the parameter record beside it | Data: the fitted values are the manuscript's, not code | The file's header holds the records' SHA-256; every value reads back as the record's double; the derived quantities equal `derived_by_the_kernels` (PR 1) |
