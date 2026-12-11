# python/srcd: the SRCD module's scripts

Spatially resolved cluster dynamics of zircaloy, rebuilt on MoDELib's infrastructure (the migration plan, Overleaf
project of the zircaloy SRCD manuscript, `srcd_migration_plan/srcd_migration_plan.tex`). Nothing here imports AIMMS.

| Path | What it does |
|---|---|
| `run_cases.py`, `run_cases.ipynb` | Run the validated cases: a pull request's validation at the quick or full level (`--pr N`, `--all`), the tutorial (`--tutorial`), and `--list` the cases with their manuscript labels and run times; the notebook calls the same functions. The manual's chapter on the SRCD module explains how to read a report against the manuscript and how to merge the series. |
| `run_srcd.py` | Runs one case and writes its record (`record.json`: MoDELib commit and dirty flag, input hashes, machine, command, wall time). |
| `validation/validate_pr.py` | Runs a pull request's validation: `--pr N [--level quick\|full] [--build DIR] [--references DIR] [--out DIR]`; writes `validation_report.md` and `.json`; exits 1 on a failed check. |
| `validation/cases/prNN.yaml` | A pull request's cases: the manuscript's values with their labels and printed digits (transcribed once from Overleaf `ea6fe45`), the benchmarks, and what is not evaluated with its reason. |
| `validation/compare.py` | The comparison rules (V1, V2) and the report. |
| `network/declaration.py` | The reduced reaction graph declared from the manuscript's tables (`tab:rag-processes`, `tab:reduced-walk`): the state's 43 entries, the edges with their deposits as named amounts, the ledger rule of `eq:inventories`, the conservation check of `eq:walker` (B03). |
| `network/walker_example.py` | The graph walk of the manuscript's example (`eq:walker-example-rates`). |
| `tools/convert_parameters.py` | Writes `Library/SRCD/*.txt` from an AIMMS run's parameter record (standard library only). |
| `validation/closure_requests.py` | PR 3's requests: the lattice of family states and every closure, geometry and capture evaluation compared with AIMMS (one list, read by the exporter and the validator; the bundle holds its SHA-256). |
| `validation/closure_quadrature.py` | Quadrature of the log-normal in NumPy (B05), written anew: the closed forms are never used in it. |
| `validation/capacitance_bem.py` | The manuscript's boundary-element computation of the capacitances (B07), copied verbatim. |
| `validation/basal_requests.py` | PR 4's requests: the basal energies, gates, rates, emission, Gauss-Hermite rules and family averages compared with AIMMS (one list, read by the exporter and the validator). |
| `figures/basal_energies.py`, `figures/basal_collapse_573K.py` | The manuscript's basal scripts, copied verbatim; the validation runs them and compares the first's output with `figures/basal_energies_output.txt`. |
| `network/write_reaction_graph.py` | Writes `include/SRCD/SRCDReactionGraph.h` from the declaration (the 142 edges, their deposits and amounts, the gate kinds); `--check` exits 1 if the header differs from what it would write. |
| `validation/kinetics_reference.py` | AIMMS's Python reference of the kinetics (each process of `tab:rag-processes` written from its equation), copied with its header; V1 of PR 5 compares each process class with it. |
| `validation/extract_run_states.py` | Extracts the states of AIMMS's 600 nm, 100 nm and mean-field runs (trajectory means and nodal states at checkpoints 4 to 18) for PR 5's requests; needs pyarrow, run by the author. |
| `validation/kinetics_requests.py` | PR 5's request set: admissible states under six option sets, basal-active, dissolving and small-vacancy-loop states, the run states, B04's seed (one list, read by the exporter and the validator; the bundle holds its SHA-256). |
| `meshes/crystal_meshes.py` | The meshes of a single crystal (`sec:S-mesh`, `eq:mesh-size`): the graded cube by Gmsh's Python wheel (run as a script, never linked; Delaunay, seed 0, one thread) with the delivered face size held to 3 %, and the tensor cube (Kuhn's six tetrahedra a box). `python3 crystal_meshes.py graded|tensor ... --out DIR`. |
| `meshes/polycrystal_meshes.py` | The grown polycrystal's mesh from its record (the periodic power diagram of its seeds and weights, regularized, the grains' polyhedra, Gmsh's size fields). `python3 polycrystal_meshes.py --record JSON --out DIR`. |
| `figures/polycrystal_figures.py` | The seven figures of `sec:results-polycrystal` drawn from MoDELib's polycrystal run (matplotlib's Agg canvas); called by PR 12's full validation. |
| `validation/gather_findings.py` | Gathers the findings for the manuscript and the printed values held as expected failures from the case files into `validation/findings_for_the_manuscript.md`, for the author; `--check` holds the document to the case files (CTest `srcd_findings`). |
| `validation/export_aimms_references.py` | Writes the AIMMS reference bundles from an export of AIMMS at the pinned commit and the run records. Used by the author, who has AIMMS; run it with an interpreter on which AIMMS is not installed (`python3 -I`). |

## Building and validating

```
cmake -S . -B build -DBUILD_SRCD=ON      # off by default; needs Eigen, as MoDELib does, and Python 3 with NumPy and PyYAML
cmake --build build -j
ctest --test-dir build -L srcd            # or: python3 python/srcd/validation/validate_pr.py --pr 1 --build build
```

The validations are registered with CTest under the label `srcd` (with `numerical` or `integration` for the quick
ones), so `ctest --preset quick` runs them. V1 compares with the manuscript (a printed value is reproduced when the
computed value rounds to it at its printed figures); V2 compares with AIMMS's bundles in `tests/srcd/reference/`
(discrete outcomes exactly; pointwise quantities within the change of AIMMS's own result when one of its inputs moves
by one ulp, measured on AIMMS and carried in the bundle). A check the case file declares under `expected_failures`, with
its reason, is a strict expected failure: reported, and it fails the report only if it passes.

### PR 7: the meshes

`tests/srcd/SRCDMeshes MESH.msh absorbing|reflecting|periodic PREFIX` reads a Gmsh 2.2 file through MoDELib's
`SimplicialMesh` into the quadratic space (`include/SRCD/SRCDMeshes.h`) and prints its counts, face sets and free nodes.
The validation reads the reported meshes from the folder named by `SRCD_REPORTED_MESHES` (copies are allowed; each is
checked by its SHA-256; the 100 nm cube is committed in `tests/srcd/meshes/`), and `--level full` adds the 600 nm cube
and the polycrystal (about 3 GB). The graded cubes are compared with AIMMS's generator on the platform the bundle was
made on (Gmsh's graded meshes differ between platforms); the tensor cubes and the polycrystal are compared with the
reported files byte for byte. On Windows, MSVC is used (the executable needs a 256 MB stack), and the projects folder's
longest paths exceed `MAX_PATH`, so copy the meshes to a short folder.

### PR 8: the fast step

`tests/srcd/SRCDFastStep PARAMETER_FILE CASE_FILE OUTPUT_PREFIX` solves the fast step of `sec:split` (the mobile species
by reaction and anisotropic diffusion at the immobile state held, `include/SRCD/SRCDFastStep.h`) for each case block of
the case file and writes `PREFIX.txt` (counts, the Newton and GMRES histories, the measures) and one `PREFIX_NAME.field`
per run (each node's topological key and values). The quick level (about 3.5 minutes) runs the reported 100 nm cube's
seed solve at AIMMS's tolerances and ten times tighter, the balance identities (B23), the manufactured solution on Kuhn
cubes of 4 to 32 divisions (B22) and the 600 nm tensor cube's iteration counts. The nodal fields are compared per species
in the max norm over the nodes, |q_M - q_A| <= s_A + s_M, with the pointwise counts reported beside (a value stable to
the last bit has s = 0). On Windows, MSVC is used with a 256 MB stack. `SRCDMeanField` (PR 6) must be built with Clang
and `-ffp-contract=off`, as the CMake sets: an MSVC build of it misses PR 6's V2 by about 1.6 times.

### PR 9: the march

`tests/srcd/SRCDMarch PARAMETER_FILE CASE_FILE OUTPUT_PREFIX` marches the SRCD on a mesh (`include/SRCD/SRCDMarch.h`,
`sec:split`): over each interval between snapshots n_sub substeps, a fast step every n_fast-th substep counted over the
whole march, the slow step of every node on CVODE with the mobile block frozen (the nodes over OpenMP threads; nodes whose
rows agree integrated once; a failed node integrated again on the fitted boundary profile, `sec:S-robust`), then the
neighbor averaging of `eq:neighbor-average`. Each snapshot writes the volume means, the habit totals of the means and the
visible entries of `tab:zry2-crystal-size` (the nodal mixture over the whole crystal at the 2 nm cut); a checkpoint holds
the state and the march's counters, and a run resumed from it continues bit for bit (it refuses a checkpoint of another
parameter file, mesh or controls, or one whose time is no snapshot of the run). `kind construction` integrates one
material point as B25's reference. The quick level (about 12 minutes on 20 threads) runs the reported 100 nm cube (the
table's digits) and AIMMS's gates B24 to B28 on Kuhn unit cubes; the full level adds the march at tolerances ten times
tighter (V2 against AIMMS's rerun and the run's record, per quantity over the doses) and the refined cube of the text
(12,549 nodes, four substeps). `OMP_NUM_THREADS` or the case file's `threads` sets the slow step's threads; the results do
not depend on them. Build it as `SRCDMeanField` is built, with SUNDIALS (and OpenMP where found).

### PR 10: the single-crystal size study

`SRCDMarch`'s `layer NM` and `profiles BINS` lines add to each snapshot the interior means (the nodes farther than NM
from an absorbing face) and the profiles against the distance to the nearest face; its `kind measures` reads states a
march wrote and prints the measures of `sec:results-single-crystal` (`include/SRCD/SRCDSizeMeasures.h`): the visible
counts of the nodal mixture over the whole crystal, the interior and the shells (all faces, prism faces, basal faces),
and `eq:mixture` of the eight loop families. The quick level (about 15 minutes) marches the committed 100 nm cube and
measures its states, and reads the interior fraction of the 300 nm, 1500 nm and 600 nm tensor meshes at their first
snapshot; the full level marches the 300, 600 and 1500 nm cubes and the 600 nm tensor cube to 30 dpa (hours: the 600 nm
cube about five on 12 threads) for `tab:zry2-crystal-size`, the text's numbers and V2 against AIMMS's four records. Set
`SRCD_REPORTED_MESHES` to a folder holding the reported meshes (PR 7) and, to reuse marches already made by the case's
blocks, `SRCD_PR10_RUNS` (a folder per run: `case.txt`, `march.txt`, the states).

### PR 11: the loop realization

`SRCDMarch`'s `kind realize` draws discrete loops from one state (`include/SRCD/SRCDLoopRealization.h`,
`sec:loop-realization`, `seed SEED INDEX`): K = round(sum w_e) per family, the element by its weight, the center by
rejection in the element, the size from the nearest node's log-normal rescaled to the family mean. It writes the table
`PREFIX_NAME_loops.csv` and MoDELib's microstructure inputs (`PREFIX_NAME_prismaticLoops.txt`, a PrismaticLoop
individual specification, and `PREFIX_NAME_frankLoops.txt`, FrankLoops), and reads both back through MoDELib's
specification classes; `kind nodes` writes the nodes' positions (`PREFIX_NAME.nodes`), on which a state of another code
is ordered. The quick level realizes the committed 100 nm cube's state at 30 dpa; with `SRCD_REPORTED_MESHES` and
`SRCD_PR11_AIMMS_STATE` (AIMMS's 600 nm state at 30 dpa, which the exporter writes beside the bundle) it compares with
AIMMS's realization: the counts exactly, the positions and radii by two-sample Kolmogorov-Smirnov tests at 5 % family-wise (Bonferroni over the 16 tests).

### PR 12: the polycrystal

`SRCDMarch`'s `rotations PATH` line (per grain `REGION r11 ... r33`, the crystal-to-sample rotation of the mesh record)
rotates each grain's diffusion tensors and loop frames; every grain boundary is absorbing; `distance_check no` skips the
check of the distance index against the loop over every triangle (minutes on the 1.24 million nodes). The quick level
marches the 16-grain periodic cell (`sec:results-polycrystal`) to its first snapshot and realizes AIMMS's state at 30
dpa (`SRCD_PR12_AIMMS_STATE`); the full level marches it to 30 dpa (AIMMS took 6.4 h on 20 threads), measures and
realizes its states, checks the section's numbers and draws the seven figures (`figures/polycrystal_figures.py`).
`SRCD_PR12_RUN` names a march already made by the case's block. AIMMS's record is read twice: the bundle's numbers are
checked against the text by the same arithmetic, so every reading of the text is held to what AIMMS computed.

## The parameter file

```
python3 -I python/srcd/tools/convert_parameters.py RUN_DIR Library/SRCD/Zircaloy2_Harte_573K.txt
```

`RUN_DIR` is a run of AIMMS at `908940e` (`parameters_used.json`, `provenance.json`, `specimen_fit.json`). The record
says `provisional` because AIMMS resolves the stage-m values as overrides of its trial table: every fitted value is an
override, and only four structural entries (equal one-third shares of the a-loop families and the tie
`epsilon_a_v = epsilon_a`) come from the trial file. The converter refuses a record that takes anything else from it.

The specimen's own values (Harte's `epsilon_a,g` and `s_mat,g`) are conditions of the run, not kernel inputs, and the
file keeps them in a section of their own.

## A reference bundle

```
python3 -I python/srcd/validation/export_aimms_references.py \
    --aimms-export AIMMS_EXPORT --run RUN_DIR --case pr01_derived_quantities \
    --out tests/srcd/reference/pr01_derived_quantities
```

For `pr03_closure` add `--closure-module PATH`: AIMMS's compiled `zircaloy_closure_kernels`, built from the same export
by AIMMS's own bridge (the script refuses a module whose `aimms_build_source.json` names another source folder), and add
`validation/tests/radiation_damage/spatially_resolved_cluster_dynamics/reference/capacitances_bem.json` to the export.
For `pr04_basal` add `--kinetics-module PATH`: AIMMS's compiled `zircaloy_kinetics_kernels`, built from the same
export (the script refuses a module built from another source folder).
For `pr05_kinetics` add `--kinetics-module PATH` and `--requests FILE`, the request set written by
`kinetics_requests.py --parameters Library/SRCD/Zircaloy2_Harte_573K.txt --run-states STATES --out FILE` from the
states of `extract_run_states.py`; the smooth closure's numbers are read from the run's provenance. The bundle is
compressed and kept under 1 MB, which sets the request count (520).
For `pr09_march` add `--march-module PATH` (AIMMS's compiled `zircaloy_march_kernels`), `--refined-run RUN_DIR` (the
refined calculation of the text, read from its record only), `--meshes DIR` (the two 100 nm meshes) and `--threads N`;
`--run` names the reported 100 nm run (`20261202_002010_65d257a_..._compact_nsub2`). The case marches the run again with
AIMMS's driver at the run's tolerances and ten times tighter, and reads the nodal states of both records from their
checkpoints for the table's visible entries.
For `pr10_crystal_size` `--run` names the 100 nm run; the four other runs of `tab:zry2-crystal-size` are read from beside it, with the size study's `comparison.json`. For `pr11_loop_realization` add `--meshes DIR` and `--state-out FILE` (AIMMS's 600 nm state at 30 dpa, written outside the repository for the validation's V2). For `pr12_polycrystal` add `--meshes DIR` and `--state-out FILE`; `--run` names the polycrystal's record (`20261202_171251_af2cef4_stage_m_harte_0p5um_16g_to30dpa`, accepted by `RUN_EXCEPTIONS`), whose 18 checkpoints are read with the arithmetic of AIMMS's figure scripts.
For `pr06_mean_field` add `--surrogate-module PATH`: AIMMS's compiled `zircaloy_surrogate_kernels`, built from the same
export into `AIMMS_CACHE` (the script refuses a module built from another source folder, or one that AIMMS's
`compiled_surrogate` would not load); `--run` names the mean-field run of `tab:zry2-crystal-size`
(`20261202_001907_65d257a_zry2_573K_mean_field_to_30dpa`), made at 65d257a and accepted by `RUN_EXCEPTIONS`. The case
reruns it with the driver's own `run_surrogate` at the run's tolerances and at tolerances ten times tighter (s_A).

A one-ulp change is measured by moving each input of a request that is not zero (one ulp from zero turns an empty family
into a nonempty one, another branch); a result on such a state is held to its own ulp.

`AIMMS_EXPORT` is `git archive 908940e material_models/__init__.py material_models/radiation_damage aimms solvers
geometry interfaces backend`, extracted outside every repository. The script refuses to run when a module comes from
anywhere but the export, checks that the export resolves the run's kernel inputs bit for bit, computes each case twice
and refuses unless both agree bit for bit, and writes `arrays.npz`, `values.json` and `manifest.json` (the SHA-256 of
every file and the run record it read).
