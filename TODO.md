# Development TODO

## Needed for the full FMM release

The full release scope includes finite and periodic domains, stress and
concentration/climb, and inclusion integration. Current production-oriented
settings in the Library templates are `multipoleMode=FMM`, `coreType=Cai`,
`fmmTreeDepth=4`, `fmmInterpolationOrder=3`, `fmmTranslationCacheMiB=1024`,
`fmmM2LUseSVD=1`, and `fmmM2LSVDTolerance=1.e-2`. These are development
defaults, not a guarantee of accuracy for every geometry.
A release explicitly limited to finite-domain CPU calculations can precede
periodicity and inclusion acceleration, provided those limitations are documented
and its validation is complete. Experimental work below does not block that scope.

### True periodic FMM: exterior operator and physical conventions

Step 1 is implemented as an internal explicit-image neighborhood: interaction
entries reference a central source box and a physical lattice shift. Shifted
P2P/segment evaluation and M2L reuse the original source geometry and moments.
`localImageShifts` is an internal assembly option for this component, not a
user-selected approximation to a periodic solution. It is not populated from
`periodicImageSize`. Periodic Cai/Helmholtz kernels and per-grain concentration/climb are connected;
validation and unsupported cases are tracked below. `periodicImageSize`
controls direct (`none`) image sums and is retained for displacement/flux paths
that still use finite images, including when `multipoleMode=FMM`. It does not
control the implemented periodic FMM stress or concentration/climb operators.

- [ ] **Extend periodic FMM to displacement and diffusion flux.** Provide shared
  near/far evaluators and exterior periodic operators for the supported cores,
  covering partial and full periodicity. Define the displacement reference and
  macroscopic jump consistently with plastic slip and applied loading; retain
  the per-grain anisotropic diffusion convention for flux.
  Route network/meshed-loop displacement and DDqt flux/streamline queries through
  these evaluators, with geometry-cache invalidation and source-strength updates.
  Validate against converged direct references, including local vector directions,
  periodic-face behavior and the relation between concentration gradients and flux.
  Until this extension is implemented and validated, keep `periodicImageSize`
  and the existing finite-image displacement/flux evaluations; do not empty their
  shift lists or replace these fields with unsupported-field errors.

- [x] **Step 2: Cai exterior periodic root operator.** Cached root-moment to
  root-local map for one, two and three periodic directions, subtracting the
  exact explicit neighborhood. Integrated into the low-level FMM and shared
  segment evaluator options, with persistent translation reuse.
- [x] **Step 3: initial Cai operator construction.** Gaussian Ewald evaluation
  for stress and anisotropic diffusion, including partial-periodic finite-part
  potential references and full-periodic zero modes. Tests cover Ewald splitting
  invariance, lattice translations, a converged one-direction image reference,
  root cache reuse, neutrality and segment-integrated stress.
- [ ] Extend operator validation across explicit neighborhood sizes, lattice
  skewness, physical scales and interpolation orders. Quantify separate lattice
  truncation, initialization quadrature and FMM interpolation errors; the current
  construction tolerance is not a bound on total field error.
- [x] **Step 4: Cai stress connection.** Production network stress uses the
  periodic exterior map and geometry-selected explicit neighborhood, with a
  fully periodic root Burgers-neutrality check. Macroscopic stress remains in
  the elastic load controller; the exterior operator has zero homogeneous stress.
- [ ] Improve and quantify periodic face accuracy: the initial depth-2 closed-loop
  regression reaches a maximum 0.94% face mismatch at order 6 (3.4% at order 5).
  Investigate exterior-neighborhood size versus interpolation order and cost.
- [ ] Extend stress validation to winding networks, boundary-crossing remeshing,
  macroscopic strain control and long multi-step periodic simulations. Periodic
  interaction energy is not accelerated by this stress operator.
- [x] Connect periodic Cai concentration/climb to same-grain seam lattices and
  grain-continuous FEM corrections. Reject fully periodic single grains and
  rank-3 self-connected diffusion grains; do not add background compensation.
- [x] Stabilize Cai analytical segment stress and concentration integrals.
  Stress uses rationalized line-integral differences instead of subtracting
  primitive stress tensors; concentration uses an atanh expression and a stable
  first-moment remainder. The fixed-source 2D image sum now converges through
  1024 layers and agrees with independent quadrature (stress 1.3e-8 relative,
  concentration differences 3.1e-13). The permanent stability test covers near,
  far, axial and short-segment cases. Historical coupled comparisons using the
  unstable endpoint stress reference are not established FMM errors.
- [x] Fixed-source periodic Cai concentration and climb-operator validation:
  permanent rank-1/rank-2 single-grain and fully periodic convex-bicrystal tests.
  Positive sources use a shared anchor; neutral sources compare absolute fields.
  Stabilized direct sums are extrapolated only after checking their convergence.
  Includes nodal near/far assembly, periodic faces, linearity and grain isolation.
  This validates operator actions without relying on coupled reference solves;
  velocity trajectories and topology-changing evolution remain separate checks.
- [x] Fixed-source periodic Helmholtz concentration and climb-operator validation:
  the same rank-1/rank-2 and convex-bicrystal fixtures as Cai, order 6 at depths
  2 and 4. Independent adaptive line quadrature and stabilized image-shell
  extrapolation give worst field/operator errors 6.21e-5/2.93e-5. Extending the
  rank-2 reference to 512 layers changes the extrapolated field by 1.11e-8.
  Permanent tests also check periodic faces, linearity and grain isolation.
  This validates unsplit full-core FMM operator actions, not coupled trajectories
  or periodic ewaldFMM. Results: ../MoDELib2/benchmarks/periodic_helmholtz_validation_20261201/.
- [ ] Make direct diffusion references use the same per-grain image topology.
  The global image set currently differs from FMM in periodic polycrystals.
  Stabilize the potential gauge for large partial-periodic reference sums before
  treating them as converged benchmarks.
- [x] Extend the shared periodic concentration evaluator to arbitrary point
  queries. Public DD concentration queries now use cached leaf locals and the
  same segment near kernels, moments and grain-periodic closure as CD/climb.
  Geometry invalidation and source-strength refresh are checked against batches;
  direct image sums are restricted to explicit `none` mode. FMM stress no longer
  silently falls back to direct evaluation outside the prepared tree.
- [x] Remove redundant DD particle-source FMM branches and inputs. Production
  stress, concentration and climb now accept segment sources only. Removed
  source sampling/upload preparation and the independent preconditioner cutoff;
  retired `fmmSourcePointsPerLength` and `climbPreconditionerCutoff`. Historical
  particle snapshots/buffers live under tests, outside the production library.
- [x] Add permanent `periodicEvolutionCai` and `periodicEvolutionHelmholtz`
  regressions: coupled CD/DD with stress feedback, rank 1, order 6/depth 2,
  explicit geometric remeshing, convergence assertions, periodic total
  concentration, and direct-reference stress/concentration/climb-operator checks
  after geometry changes. Failed inputs and CSV diagnostics are retained.
- [x] Resolve the periodic climb timestep failures (2026-12-07). Seam pieces
  now restrict their physical Catmull-Rom spline rather than refitting a cubic
  at artificial boundary nodes. Before the fix, a 0.067 b seam piece produced
  curvature 18.3/b instead of 0.0914/b and cDD about 1e127. This was a local
  line-tension error shared by direct and FMM paths, not an exterior-operator
  error. The adaptive stepper also retains double precision instead of
  overflowing finite climb rates when narrowing to float, and diagnoses
  nonfinite controlling velocities explicitly.
  Both 20-step coupled regressions now pass without changing their accuracy
  or convergence tolerances: two physical remesh events and one seam change
  per core. Tests additionally require representable clock advancement and
  seam-invariant tangent/curvature (maximum curvature discrepancy 9.24e-16).
  Maximum sampled stress error is 4.80e-4 against the converged reference.
  This validates these fixtures, not arbitrary long-run trajectories.
  Diagnostic artifacts: ../MoDELib2/benchmarks/fmm_checkpoint/.
- [ ] Extend coupled trajectory validation beyond the passing rank-1 fixtures:
  loop disappearance, other periodic ranks, restart and matched direct/FMM
  trajectory comparisons. The older 60-step Cai comparison did not change
  topology; the new 20-step Cai/Helmholtz tests cover remeshing and crossings.
- [ ] Validate full periodicity across opposite faces, conservation and
  compatibility, invariance under lattice translations, and convergence with
  operator accuracy in production simulations. Low-level Cai tests now exercise
  the infinite exterior operator; end-to-end periodic physics remains pending.

### Periodic dipole stress validation

Implemented `periodicDipoleStress`: two opposite straight edge dislocations on
parallel planes, translated in opposite glide directions. Line-only periodicity
is checked against the analytical infinite-line Cai field; adding glide
periodicity is checked against a converged transverse image sum. Center stress
repeats with the full glide period, not generally the half period.

- [ ] Eliminate the numerical source-crossing discontinuity: at depth 2/order 6,
  the 2D/3D dipole tests show a residual about 0.030%/0.031% of peak sampled stress
  as the crossing distance decreases to 1e-7 box lengths. Tests currently enforce
  a 0.1% numerical-continuity threshold; they do not establish exact continuity.

### Inclusion physics integration

Finite-domain inclusion FMM is implemented with whole-shape enclosing-box
ownership, integrated volume moments and analytical near fields. Large sources
can remain at internal/root boxes. Compact-source M2L handles additional
separated pairs, including root/protruding sources, with exact near fields.
Analytical source-to-local sampling has been removed.

- [x] Register finite-domain inclusion kernels in the shared FMM framework,
  with geometry/eigenstrain/tree invalidation and registered stress targets.
- [x] Validate crossing spheres, rotated ellipsoids and convex polyhedra against
  direct fields, including interface targets, affine trees and mixed source levels.
- [x] Test production none/FMM/ewaldFMM routing and cache reuse/invalidation.
- [ ] Qualify mixed DD/inclusion trajectories and large inclusion populations;
  current tests validate inclusion superposition and production query routing,
  not a coupled many-step inclusion benchmark.
- [x] Periodic inclusion exterior operator for spheres, ellipsoids and convex
  polyhedra, ranks 1--3. Fully periodic stress has zero mean; partial periodicity
  retains free-space open directions. Cached volume moments and root translations
  supplement geometry-selected exact/compact near images.
- [x] Permanent periodic inclusion tests against converged, extrapolated direct
  analytical sums, including zero-mean normalization, boundary-spanning sources,
  lattice invariance and Ewald-split independence.
- [ ] Qualify large periodic inclusion populations and evolving mixed DD/inclusion
  trajectories; quantify face interpolation accuracy beyond the fixed fixtures.

### Development checkpoint status (2026-12-07)

This is a development checkpoint, not a full FMM release. The specific evolving-
periodic failures below have been resolved; broader trajectory qualification
remains release work. Static operator accuracy alone does not establish it.

- [x] Register inclusion names with fixed crystal-structure IDs: incoherent=0,
  BCC chi=1/sigma=2, FCC L12=1. Generators/Python accept names; saved text and
  binary records retain numeric IDs.
- [x] Construct named phases lazily per grain and reuse their gamma surfaces.
  Remove enabledSecondPhases from code and Library inputs; missing data is an
  error only when that phase is requested. Tests cover cache reuse, missing
  unused/requested data, request-order independence and saved-ID construction.
- [x] Correct remeshing insertion points to the common glide planes; preserve
  the boundary-node regression associated with the step-30205 failure.
- [x] Rebuild DDqt after shared class-layout changes. Viewer regression and a
  copied inclusion tutorial frame sequence 0 -> 10 -> 0 pass. Restarting the
  inclusion tutorial at 170 reproduces step 171 and completes through 172;
  the reported SIGTERM was not reproduced as a solver failure.
- [x] Fix `solvedQuantityCoupling` to exercise supported single-grain periodic
  ranks 0/1/2, preserving rollback, cache, sink and fixed-point assertions.
  Fully periodic single-grain rejection remains covered by
  `clusterPeriodicityGuard`. Add a velocity-above-FLT_MAX timestep regression.
- [x] Rerun coupling, junction spline and both strengthened periodic evolution
  regressions: 4/4 passed. The earlier checkpoint run was 75/78; these changes
  address all three failures rather than excluding them.
- [x] Complete the expanded checkpoint run: 86/86 regressions passed in
  251.55 seconds on 2026-12-07. Fresh DDomp, DDqt, microstructureGenerator,
  pyMoDELib and selected test targets built successfully. CPU/macOS Clang 20,
  OpenMP four threads by default (test-specific overrides retained), offscreen Qt.
  The manual compiled successfully during the preceding scope review.
  Results: `../MoDELib2/benchmarks/fmm_checkpoint/final-ctest.log` and
  `final-results.xml`; selection and build targets are saved alongside them.
  This passes the development checkpoint gate; release qualifications above
  and experimental work below remain open.

### Release validation

Priority: evolving periodic regressions with verified crossings/remeshing;
per-grain direct references (arbitrary-point concentration APIs are implemented);
accuracy qualification; inclusion integration; then platform/documentation checks.
Do not count static fixed-source tests as trajectory validation.


- [ ] Complete a documented multi-timestep validation matrix for glide and climb:
  finite single crystals and polycrystals, remeshing, loop disappearance,
  near-boundary configurations, restart, and DDqt field evaluation.
- [ ] Compare against `multipoleMode=none` at matched geometry/core, checking
  stress, concentration, velocities, solve-group convergence, trajectories,
  and physical observables. Include accuracy sweeps and time/memory scaling.
- [ ] Repeat build and regression checks on Linux/GCC and macOS; record the
  compiler, Eigen/Kokkos backend, thread count, and reproducible input snapshots.
- [ ] Verify persistent-cache correctness and memory bounds across geometry,
  tree, material, kernel, and parameter changes over long runs.
- [ ] If GPU support is advertised, validate the existing device path on actual
  hardware against the CPU reference, including full timesteps. Faster grouped
  GPU products are an optional optimization, not a prerequisite for correctness.

Finite-domain accuracy baseline added on 2026-12-02: initial annealing frame,
9,924 nodes, Cai/depth 4, orders 3 and 4; the direct coupled solve is stable under
100-fold tighter outer tolerances. Fixed-source concentration, coupled velocity
and manufactured fixed-RHS tests are archived in
`../MoDELib2/benchmarks/climb_early_20261202/`. Restart 52 is retained as an
ill-conditioned diagnostic, not the sole default-accuracy benchmark. This does
not complete the multi-timestep/platform validation items above.

### Documentation and input migration

- [x] Add shared FMM and inclusion chapters and describe direct image sums,
  periodic closure, shared evaluators, kernels and cache/SVD behavior. Reconcile
  Library SVD defaults and phase-input migration.
- [ ] Complete a final release-support matrix and review all documentation
  against the validated domain/backend combinations.
- [ ] Document required inputs, including `climbGMRESPhysicalRelativeTolerance`
  (supplied value `1.e-10`, no omission fallback), defaults, and migration steps.
- [ ] Publish accuracy guidance and reproducible benchmark procedures; distinguish
  GMRES residual tolerance, interpolation error, and optional SVD truncation error.
- [ ] Keep unsupported configurations explicitly rejected and document the
  boundary between supported release features and experimental modes.

## Experimental and deferred work

These investigations are not prerequisites for the baseline CPU FMM release.

### DDD relaxation through loop insertion and junction release

These mechanisms address configurations trapped by parent-loop glide constraints.
They are proposed physics/topology extensions, independent of FMM. Preserve the
loop representation: do not annihilate a configuration by deleting individual
network segments. Distinguish net Burgers cancellation from release of the
constraints carried by the underlying loop memberships.

- [ ] **Loop bundles in the generic topology layer.** Implement `LoopBundle`
  in the `LoopNetwork` classes, rather than as dislocation-specific state in
  `DislocationSegment`. A bundle groups loop memberships on a `NetworkLink`;
  retain access to their oriented loop-link incidences so repeated passages and
  signs are unambiguous. `NetworkLink` stores the bundles; `LoopNetwork` manages
  membership, merging, separation and transfer during connection, disconnection,
  splitting, contraction and remeshing. Avoid ownership cycles. Preserve bundle
  identity/lineage through remeshing and restart. The topology layer enforces
  membership consistency and loop closure; dislocation physics supplies Burgers
  cancellation tests, reaction criteria and admissible geometry.
- [ ] **Atomic finite-segment junction formation.** Replace formation through
  independently committed single-node junctions with one transaction that
  creates a finite-length shared segment. Determine both endpoints and the
  participating loop passages, validate both connections and glide constraints,
  then commit all required splits/connections and bundle assignment together.
  If the complete junction is inadmissible or the operation fails, leave the
  network unchanged. Do not manufacture an arbitrarily short segment merely
  to satisfy topology; require a physically/geometrically admissible extent.
  A point contact alone remains a collision candidate, not a persistent node
  junction. Provide the transaction in `LoopNetwork`; determine the candidate
  geometry and physical acceptance in the dislocation layer.
  Lifecycle: formation creates a bundled segment, remeshing preserves the
  bundle, and actual junction destruction can release its residual point contact.
- [ ] **Parallel dipole: insert an additional prismatic reaction loop.** Split
  the existing links at overlap endpoints and make the reaction loop share the
  actual nodes/links of the dipole, not merely coincident coordinates. Orient
  its long sides to cancel the existing signed Burgers contributions; its short
  sides connect the parallel planes. Keep all original loops closed. For general
  mixed-character geometry, check whether the connecting loop is prismatic
  rather than assuming it is.
- [ ] **Single-node junction release triggered by junction-segment destruction.**
  Record the participating loop memberships before a junction segment is
  destroyed by a topology operation. After the operation, check whether those
  loops share only a surviving node, with no remaining shared junction segment.
  Release the participating loop passages into separate, Burgers-balanced
  network-node groups while preserving each loop's connectivity and closure.
  Capture the disappearing link's bundle memberships before editing connectivity.
  Use segment destruction as the trigger, rather than a junction-age timeout or
  indiscriminate release of all point contacts. Atomic segment formation above
  supersedes the previous plan to allow junction formation over two separate
  single-node events; retain conservative handling of legacy point junctions.
  Distinguish actual junction destruction from ordinary subdivision/replacement
  during remeshing; retain the connection if the junction continues through
  other links. At nodes involving additional loops, release only groups whose
  junction connection disappeared, preserving genuine remaining junctions.
  Prevent immediate numerical re-merging of an accepted release.
- [ ] Test atomic junction formation, including rejection/failure of the second
  endpoint with no partial first-endpoint edits, and point contacts that must
  not become persistent junctions. Test destruction-triggered release,
  bundle-preserving remeshing/restart, and multi-loop nodes with remaining
  junction links. Verify loop closure, Burgers balance, bundle membership and
  unchanged topology/geometry after rejected transactions.
- [ ] **Small residual circuits on different glide planes.** Detect small
  circuits such as two dipole segments and a connecting segment attached to
  zero-Burgers links. Insert a compensating loop along the existing circuit
  when one consistent oriented Burgers vector cancels every edge. A general
  circuit need not be purely prismatic. Cancellation alone is insufficient:
  release surviving loops from the cancelled structure's node constraints.
- [ ] **Three-loop release rule.** If a segment carries three loop contributions
  and two cancel, release the third loop from the cancelling pair. Compute
  cancellation using signed Burgers vectors relative to one common segment
  orientation: b1_signed + b2_signed = 0. Leave the cancelling pair together
  and separate the third loop's endpoint memberships onto its own network
  nodes. Preserve all three loops; do not delete the shared segment as a
  shortcut. Check adjacent links at both endpoints so each separated group
  conserves Burgers content and any genuine additional junction is retained.
- [ ] Define physical activation criteria (separation, circuit size, character,
  energy/force and kinetics) separately from conservative topology operations.
  Account for the signed volume b dot A and any associated point-defect exchange
  for prismatic reactions; Burgers conservation alone does not establish that
  a reaction is physically admissible.
- [ ] Add permanent tests for all three configurations, including the surviving
  loop's ability to move after cancellation. Check loop closure, oriented
  Burgers balance, correct shared-link ownership, absence of residual artificial
  pinning, periodic consistency, and stability under repeated reaction/remesh
  passes. Include cases where release must be rejected.

### DDqt scripting and reproducible tutorial figures

DDqt already initializes an embedded Python interpreter in pybind11-enabled
builds. Expose a viewer API on that foundation; this is separate from the FMM
release requirements.

- [ ] Introduce a small Python viewer API for opening simulations, selecting
  frames, controlling actor visibility/coloring/line thickness, setting cameras
  and clipping planes, explicitly computing fields/streamlines, and exporting
  images or frame sequences. Support saving/restoring visualization settings.
- [ ] Route GUI controls and scripts through the same underlying operations.
  Execute Qt/VTK viewer changes on the GUI thread and ensure frame loading,
  requested field computations and rendering finish before image export.
- [ ] Start with `DDqt --script figure.py`; report script failures clearly and
  return a failing exit status for unsuccessful scripted runs. Add a Run Script
  menu afterward; an interactive Python console is an optional extension.
- [ ] Give tutorials companion scripts that generate reproducible figures after
  successful simulation runs, with explicit frames, camera settings, display
  options and export dimensions. Use these for the manual Capabilities gallery;
  do not add gallery figures until they are supplied/generated as requested.
- [ ] Add tests for scripted frame selection, settings round trips, GUI/API
  consistency, computation-before-export ordering, and image export. Document
  Python build requirements and example scripts; do not assume a hidden-window
  run provides headless rendering without separately validating the backend.

### Additional periodic physics (outside the baseline release scope)

The baseline release explicitly rejects fully periodic single-grain CD and
rank-3 self-connected diffusion grains. Supporting these is an extension, not
an unresolved requirement for the supported convex-grain topology. Keep the
rejections tested and documented; do not introduce background compensation.

- [ ] **Concentration compatibility beyond the supported topology.** For full periodicity, account
  explicitly for zero net source in the steady diffusion equation, the mean
  concentration, and the zero-mean Green function solving delta minus 1/V.
  Integrate source balance into CD/climb rather than silently subtracting the
  source mean. Specify the far-boundary conditions for partial periodicity.

### Periodic Cai dipole energy validation

- [ ] Implement the periodic Cai elastic interaction-energy operator (the existing
  free-space segment endpoint energy alone is not an infinite periodic energy).
- [ ] Benchmark energy per unit line length of two opposite, straight edge
  dislocations, first periodic only along their line direction. Sweep plane
  separation h and opposite glide displacements +/-s; use the same Cai core in
  the analytical reference, include consistent self terms and avoid double
  counting. Compare energy differences relative to a stated reference state.
- [ ] Check energy derivatives against the Peach--Koehler forces on both lines.
- [ ] With glide-direction periodicity L, verify interaction energy repeats for
  s -> s+L/2, since relative separation is 2s. This is distinct from stress at a
  fixed box-center observer, which generally repeats only for s -> s+L.

Periodic interaction energy blocks only a release that advertises accelerated
periodic energy calculations; stress/concentration/climb support does not imply it.

### Optional SVD compression and cache optimization

Implemented: `fmmM2LUseSVD`, tolerance-controlled grouped M2L factors, persistent
translation caching across timesteps, actual-size budget accounting, and removal
of redundant compact coefficients for grouped operators. Library templates enable
SVD with tolerance `1.e-2`; dense products remain selectable with `fmmM2LUseSVD=0`. The unsplit Cai depth-4 stress/concentration benchmarks and cache tests
are complete; further optimization is experimental.

- [ ] Reduce cold stress setup cost, especially factorizations of candidates
  subsequently rejected by the budget; retain reuse of rejection decisions.
- [ ] Improve translation selection under a fixed memory budget and measure
  amortization over realistic evolving geometries before considering a default change.
- [ ] Reassess time, memory, and accuracy at matched physical-field accuracy;
  do not interpret a per-matrix SVD tolerance as a total field-error guarantee.

Latest benchmark (2026-12-01): warm full stress speedup 1.07x, full concentration
1.10x, and concentration far field 1.44x versus dense grouped translations.
Cold stress setup was about 180 s. Stress compressed blocks increased from 16
to 38; concentration retained cache decreased from 47.4 to 19.5 MiB versus the
previous SVD implementation. Timing gains are modest and workload-dependent.
Results: `../MoDELib2/benchmarks/svd_actual_budget_20261201/`.

### Load-aware, force-based adaptive far-field accuracy

- [ ] Investigate relaxing far-field accuracy when the applied loading dominates
  the dislocation far field. Control the error in the Peach--Koehler force
  projected onto allowed segment motion, rather than using average stress
  magnitude or relative far-field stress error alone.
- [ ] Combine a physics-based absolute force-error allowance, informed by the
  applied driving stress, with a relative force-error tolerance. Keep near
  interactions accurate and safeguard local cancellation of applied/internal
  stress, weakly driven segments, obstacles, junctions, and near-equilibrium motion.
- [ ] Validate representative targets against a tighter evaluation, including
  potentially controlling nodes; assess both Chebyshev interpolation and SVD
  truncation errors. A per-matrix SVD tolerance is not a total force-error bound.
- [ ] Explore a small set of discrete accuracy levels with persistent translation
  caches, switching infrequently as loading changes to avoid repeated SVD setup.
  Validate velocity/trajectory accuracy and net speedup under changing loads.

### Kernel-specific multipole expansions

- [ ] Compare analytical/Taylor kernel-specific moments with the existing
  segment-integrated interpolation coefficients at matched accuracy, counting
  translation cost, memory, setup, and compatibility with the shared framework.

### Ewald FMM accuracy and performance

Use `multipoleMode=FMM` with `coreType=Cai` for current work. Keep
`ewaldFMM` available for controlled experiments; its optimization is deferred.

- [ ] Separate long-field interpolation error into self-box, neighbor-box,
  and well-separated contributions before choosing an optimization.
- [ ] Test one extra level of internal long-field refinement at fixed Ewald
  width and interpolation order 4. Preserve the original short-field 27-box
  stencil. Integrate fine source coefficients directly from segments and
  evaluate fine target locals without projecting back onto the coarse basis.
- [ ] Evaluate the implemented SVD machinery specifically for Ewald self/neighbor
  operators. Do not assume these blocks have low rank or that the unsplit FMM
  benchmarks establish their performance. Compression must not be confused
  with interpolation refinement.
- [ ] Benchmark at matched total accuracy, counting initialization, geometry
  updates, translation-cache memory, field evaluation, and GMRES applications.
- [ ] Choose settings that control both short-field truncation and long-field
  interpolation errors before reconsidering Ewald FMM as the default.

#### Current evidence (2026-11-08)

Shared full/near/far interfaces and cached Ewald self/neighbor translations
are implemented and tested. Full kernels use their direct expressions.
The remaining accuracy issue is independent of that refactor.

Frozen annealing benchmark: 53 loops, 1060 segments, 5300 targets; Helmholtz
core width 2; depth 3, interpolation order 4, Ewald width factor 0.75.
Relative L2 errors, normalized by the direct full field:

| Field | Short truncation | Long interpolation | Combined |
|---|---:|---:|---:|
| DD stress | 1.150% | 0.964% | 1.510% |
| DD concentration | 0.893% | 0.145% | 0.900% |

Increasing order does not reduce the truncation floor. Decreasing Ewald
width suppresses truncation but increases interpolation error. Field-error
norms do not add; concentration source strengths were held fixed.

Diagnostic scripts, frozen-input hashes and full results are in the sibling
workspace `../MoDELib2/benchmarks/ewald_error_decomposition_20261108/`.
Timing comparisons are in `../MoDELib2/benchmarks/common_near_far_20261108/`.

### GPU grouped M2L optimization

Keep Eigen grouped matrix products on CPU. Device backends retain the
ungrouped Kokkos translation path until a faster grouped implementation is validated.

- [ ] Evaluate KokkosBlas/batched or vendor GEMM for grouped M2L on GPU.
  Preserve cached grouping and translations, cache-budget fallbacks, and
  target-owned accumulation in deterministic pair order.
- [ ] Benchmark on actual GPU backends and check stress, concentration, and
  climb velocities against the Eigen reference before enabling the new path.

The handwritten tiled Kokkos prototype was removed after the 2026-11-09
CPU benchmark: M2L was 3.44x slower than Eigen and the complete timestep was
6.6% slower. Output differences were at roundoff level; GPU performance was
not tested. Benchmark inputs and results remain in the sibling workspace
`../MoDELib2/benchmarks/portable_m2l_cpu_20261109/`.

### Anisotropic elasticity with grain-continuous corrections

For grain-specific anisotropic DD reference fields, use the existing
`NodeSharingPolicy::grainContinuous` for the FEM displacement correction.
Separate correction DOFs at GBs must remain coupled: the total displacement
and traction must satisfy the perfectly bonded interface conditions.

- [ ] Implement grain-oriented anisotropic elastic tensors and consistent
  grain-specific DD displacement/stress reference fields.
- [ ] Assemble the correction problem with separate grain-side GB DOFs and
  impose `[u_correction] = -[u_DD]`, so `[u_total] = 0`.
- [ ] Enforce total traction balance using outward normals:
  `(sigma_DD^+ + sigma_correction^+) n^+ +
   (sigma_DD^- + sigma_correction^-) n^- = 0`.
  Include the known DD traction mismatch in the interface loading.
- [ ] Select and validate the interface coupling formulation and its rigid-mode
  constraints. Do not turn this into independent per-grain elasticity solves;
  stress transmission across GBs must be retained.
- [ ] Test displacement-jump cancellation, traction balance, patch tests,
  mesh convergence, and recovery of the common-isotropic continuous-correction
  result when the reference field is shared across grains.

This discontinuity concerns the correction field, not a physical opening or
sliding of the GB. Anisotropy alone does not require discontinuous total
displacement; a common-reference formulation remains an alternative.
