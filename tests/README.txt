CTest categories and presets
============================

From the repository root, using the standard build/ directory:
  cmake --preset default
  cmake --build --preset default --parallel 4
  ctest --preset quick

On a fresh build, supply the usual compiler and dependency options to cmake.
The default configure preset uses Unix Makefiles and does not override compiler,
physics species counts, assertions, or dependency paths in an existing cache.
Presets require CMake/CTest 3.20 or newer. Tests must be built before running them.

Presets:
  quick        Excludes simulation, long, and benchmark labels.
  numerical    Mathematical results and numerical algorithms.
  integration  IO, API ownership, topology, and viewer behavior.
  simulation   Complete simulation regressions, including spatialCDtest.
  benchmark    Explicit performance measurements; prints timing output.
  all          Every registered test, including long runs and benchmarks.

Examples:
  ctest --preset quick --parallel 4
  ctest --preset simulation
  ctest --preset benchmark
  ctest --preset all
  ctest --preset simulation -N

Labels may overlap. They control selection and timing summaries, not physics,
correctness checks, or default execution. Bare ctest still runs everything.
For a different build directory, use the labels directly:
  ctest --test-dir /path/to/build --output-on-failure -LE '^(simulation|long|benchmark)$'
  ctest --test-dir /path/to/build --output-on-failure -L '^numerical$'

spatialCDtest has labels simulation;long;ClusterDynamics. Its original settings,
experimental data, numerical reference checks, report location and timeout are
unchanged. It is registered only for the supported 4-mobile/8-immobile build.
A preset selecting no tests reports an error instead of a misleading success.
See spatialCDtest/README.txt for retained reports and comparison tolerances.

ellipsoidalStressBenchmark measures stress-evaluation timings and ratios. It runs
serially to avoid contention with other CTest tests. It has no machine-dependent
speed threshold; correctness is checked separately by ellipsoidalInclusion.
CTest retains its output in build/Testing/Temporary/LastTest.log; the benchmark
preset also prints it. Benchmark timings are not deterministic regression data.

Assign labels explicitly next to each new add_test call. Use numerical for
algorithm/reference checks, integration for interacting components, simulation
for complete runs, and benchmark for explicit timing experiments. Add long to
expensive tests regardless of their primary category. Optional GUI/Python tests
appear only when their targets are enabled.

Permanent periodic Cai stress regressions
========================================

Requires MODELIB_ENABLE_KOKKOS=ON. Both tests are registered with CTest and
included in the numerical preset; no tutorial or saved benchmark data is needed.

  cmake --build build --target testPeriodicDipoleStress testPeriodicNetworkStress
  ctest --test-dir build -R '^(periodicDipoleStress|periodicNetworkStress)$' --output-on-failure

periodicDipoleStress (testPeriodicDipoleStress.cpp):
  Two straight edge dislocations along z, with opposite Burgers vectors along x,
  on planes y=+/-h/2; positions x=+/-s. Stress is sampled at the box center.
  Uses the Cai core a/L=0.025, h/L=0.30, nu=0.30, depth 2, order 6.
  - Line-only periodicity: analytical infinite straight Cai dislocation reference.
  - Line and glide periodicity: independent infinite-line sum over 8193 x images.
  - Full periodicity: glide repetition and boundary-crossing checks.
  - Full-tensor relative L2 tolerance: 5e-4 for the 1D/2D reference comparisons.
  - Crossing discrepancies at epsilon/L=1e-5 and 1e-7 must be below 1e-3 of
    peak sampled Frobenius stress norm. The measured residual is about 3e-4;
    passing this test does NOT mean exact continuity has been established.
  - Center stress repeats after s advances by L, not generally L/2. The half
    period applies to relative separation and mutual interaction energy.
  CTest writes build/tests/periodicDipoleStress.csv, containing all sampled
  stress components and reference values (NaN where no 3D reference is used).
  Console output contains L2 errors and the crossing-distance refinement study.
  The executable also accepts an optional CSV path when run directly.

periodicNetworkStress (testPeriodicNetworkStress.cpp):
  Exercises DislocationNetwork::stress(), lazy preparation, lattice-translated
  targets, opposite periodic faces, and 1D/2D/3D periodic Green references.
  Includes a converged direct image-sum comparison in the singly periodic case.
  Builds its own temporary configuration and does not modify tutorial inputs.

The infinite-dipole interaction-energy test is planned in TODO.md. It is not
registered as a passing test until the periodic Cai energy operator exists.

benchmarkPeriodicClimb (manual benchmark, not a CTest):
  Arguments: repository mode periodicRank imageLayers steps fixedDt fullStress
  outputDirectory interpolationOrder. Output directory must not already exist.
  Builds an isolated skew single-crystal (rank 1/2) or convex bicrystal (rank 3)
  fixture, writes total nodal concentrations, nodal velocities and timing/memory
  summaries, and requires coupled convergence at every step. fixedDt=0 uses the
  computed timestep. A fixed timestep must be checked against actual displacements.
  fullStress=0 isolates diffusion/climb with line-tension driving; this does not
  eliminate unused stress-plan initialization from cold solve timings.
  BENCH_GRAIN_IMAGES_ONLY=1 restricts this particular bicrystal's direct image set
  to its two same-grain periodic seams (global basis columns 0 and 1). Use this
  diagnostic only with fullStress=0; stress must retain all global directions.
  It is not a general per-grain reference implementation. Peak RSS includes
  diagnostic field evaluation as well as the solver. Array L2 comparisons at
  matching nodes are not continuum-volume-weighted L2 norms.

  Fixed-source reference convergence (no solve or time evolution): set
  BENCH_REFERENCE_SWEEP=1 and periodicRank=2. Samples 16 quadrature targets on
  the same initial geometry with prescribed unit scalar nodal velocities.
  BENCH_REFERENCE_GAUSS=4 or 8 uses line quadrature outside image layers [-2,2]
  to avoid cancellation in far endpoint stress; 0 uses endpoints everywhere.
  BENCH_REFERENCE_MAX_IMAGES selects the largest sampled layer count (default
  256, maximum 1024). Concentration is also compared relative to a fixed anchor,
  subtracting that gauge per image. Raw nonneutral 2D potential is not convergent.
  BENCH_COMPARE_FMM=1 writes FMM stress at the same targets; use mode FMM.
  This diagnostic does not alter production kernels or reference image policies.

caiSegmentStressStability (testCaiSegmentStressStability.cpp):
  Tests the stabilized analytical Cai stress and concentration shape integrals
  against independent 64-point line quadrature in anisotropic diffusion.
  Covers short and ordinary segments, nearly axial targets at both ends, and
  distances up to 1e6 b. Checks stress under segment/Burgers reversal and the
  old stress expression where it is well-conditioned. No image-sum or FMM
  approximation is involved in this local-kernel regression.
  The default endpoint branch in PeriodicReferenceSweep now uses these stable
  analytical formulas; archived earlier sweeps used the former expressions.

periodicCaiConcentration1/2/3 (PeriodicConcentrationValidation.h):
  Fixed geometry and prescribed source strengths; no stress, FEM solve, GMRES,
  coupled iteration, remeshing or time evolution. Cases 1/2 are skew single
  grains with one/two periodic directions. Case 3 is a globally fully periodic
  convex bicrystal, with only two same-grain diffusion directions per grain.
  Uses the production DislocationConcentrationEvaluator and ScreenedClimbAssembly,
  including the nodal near matrix and far FMM contribution. Samples all climb
  quadrature targets and grain-continuous FEM nodes at depth 2/order 6, Cai width
  2 b, using the fixture's anisotropic diffusion tensors.
  Two prescribed vectors: positive unit scalar velocities (nonzero source), and
  a spatially varying signed vector normalized to zero integrated source in each
  grain. For the first, both methods subtract the same per-grain anchor; for the
  second, absolute concentration/operator values are compared without an offset.
  Direct analytical image sums use each grain's own periodic lattice, with
  N=16,32,64,128,256. Extrapolate the measured leading tail in 1/(N+1/2)^2 for
  rank 1 and 1/(N+1/2) for rank 2. Require successive extrapolations to change by
  <1e-5 relative, and FMM fields/operator products to differ by <1e-3 relative.
  Also checks same-grain face agreement (<1e-3 of maximum sampled field),
  linearity, assembled versus projected field agreement (<1e-10), and exact
  zero cross-grain leakage. Temporary fixtures are removed after success;
  failed fixtures are preserved and their path printed.
  Manual runs use benchmarkPeriodicClimb with BENCH_FIXED_CONCENTRATION=1;
  BENCH_CONCENTRATION_MAX_IMAGES can extend the reference to 512 or 1024.
  This validates the Green operator action, not a solved velocity trajectory.

periodicCaiConcentration2Depth4 repeats the two-direction case at depth 4,
order 6. The manual depth-4/order-4 check gave 0.174% relative field error
and 0.147% same-grain face mismatch, failing the chosen 0.1% criterion.
Order 6 passed at both depths. Library defaults are not changed by these tests.

Core consistency (Cai and Helmholtz, unsplit FMM)
------------------------------------------------
Near interactions, far interactions and periodic exterior closure all use the
selected physical core. There is no classical-tail substitution, separation
guard or benchmark environment override. Periodic translation cache keys retain
the core type and width. Ewald split kernels keep their existing decomposition.
The discarded classical-tail experiments and measurements remain archived under
MoDELib2/benchmarks/classical_annealing_d4_guard05_20261201.

Periodic Helmholtz concentration and climb validation:
  periodicHelmholtzConcentration1/2/3 and periodicHelmholtzConcentration2Depth4
  reuse the Cai fixed-source geometry, with BENCH_CORE_TYPE=Helmholtz. Rank 3
  is a globally periodic convex bicrystal; each grain has rank-2 diffusion.
  They compare the production field evaluator and assembled climb Green operator
  on prescribed positive and neutral source strengths, without a coupled solve.
  Nonneutral fields share a per-grain anchor; neutral fields are compared without
  a fitted constant. Face continuity, linearity and zero cross-grain leakage are
  also checked. Interpolation order is 6; errors must be below 1e-3.
  The independent Helmholtz reference uses adaptive 8/16-point line quadrature,
  splitting at the closest point, and image-shell Richardson extrapolation.
  Beyond metric distance 60 core widths the exponential correction is below
  exp(-60) relative to each Coulomb shape integral and is omitted only in this
  reference evaluation. Production near/far/closure retain the full core.
  helmholtzConcentrationReference checks a tenfold tighter quadrature tolerance
  at on-segment, near-segment, endpoint and distant anisotropic sample points.
  benchmarkPeriodicClimb with BENCH_FIXED_CONCENTRATION=1, BENCH_CORE_TYPE=Helmholtz
  and BENCH_CONCENTRATION_MAX_IMAGES=512 retains an extended reference sweep.

Periodic evolving FMM regression:
  periodicEvolutionCai and periodicEvolutionHelmholtz run the coupled CD/DD solve
  with stress feedback, one periodic direction, order 6 and depth 2. A loop starts
  across the periodic seam; geometric remeshing is enabled explicitly. Tests
  require physical-node removal and a change in seam-node count, not just calls
  to the remesher. Each solve must converge, and total FEM+DD concentration must
  obey periodic face constraints. Every timestep must be finite, positive and
  advance the floating-point simulation clock. Seam-piece tangents and curvature
  are checked against the unsplit physical spline (absolute tolerance 1e-10).
  At the initial, post-event and sampled later
  geometries, the live stress cache is compared with converged 64/128/256-image
  direct line quadrature, and concentration/climb operator actions are checked
  with the independent stabilized reference. Stress tolerance is 1%, fixed-source
  field/operator tolerance 0.1%; reference convergence is checked separately.
  These field/operator checks do not themselves bound trajectory or velocity error.
  Inputs, CSV diagnostics and logs are retained on failure. Long-run physical
  robustness, other periodic ranks, restart and loop extinction remain separate
  release checks. BENCH_EVOLUTION_REGRESSION=1 enables the fixture in
  benchmarkPeriodicClimb; pass fullStress=1 for the full coupled test.

Public DD field routing is covered by periodicCaiConcentration* and
periodicHelmholtzConcentration*: public arbitrary-point batches and single FEM-node
queries must agree with the production FMM batch evaluator to relative 1e-10,
including strength changes and geometry-cache rebuilding. Translated queries
check periodic wrapping. periodicImageSize=0 ensures direct-image bypasses fail.
screenedDislocationAssembly also checks finite Helmholtz FMM and ewaldFMM point
queries, grain filtering, and rejection of targets outside the prepared tree.

Segment-only DD FMM cleanup:
  Production FMMStressEvaluator accepts segment sources, and concentration/climb
  channels accept ClimbSourceSegment only. Particle-kernel tests remain in the
  generic FMM tests; historical sampling benchmarks use TestParticleSnapshot.h.
  dislocationFieldSampling also verifies rejection of retired DD source-density
  and preconditioner-cutoff settings, plus lazy segment field preparation.

Finite-domain inclusion FMM
---------------------------
ctest --test-dir build -R '^inclusionStress' --output-on-failure

inclusionStressFMM checks full-extent internal-box ownership for spheres, rotated
ellipsoids and convex polyhedra spanning leaf boxes, exact analytical near fields,
far convergence at orders 3/4/6, mixed source levels, protruding/root sources,
cache invalidation, concurrent read-only queries and affine trees. It also checks
rotation covariance of the analytical polyhedron tensor stress.
inclusionStressIntegration checks production none/FMM/ewaldFMM routing, batch and
lazy queries, cache reuse after static updates, changed eigenstrain and removal,
and preservation of the periodic direct path. It does not validate an infinite
periodic inclusion operator or a coupled DD/inclusion trajectory.


### Periodic inclusion stress

`testPeriodicInclusionStress shape rank` supports shape 0 (sphere), 1 (rotated
ellipsoid), 2 (convex polyhedron), and periodic ranks 1--3. Nine CTest cases named
`periodicInclusion{shape}Rank{rank}` compare orders 3/4 with analytical image sums
at four increasing radii. Overlapping extrapolations check reference convergence.
For rank three the cubic-sum mean is removed using the center stress of a
uniformly eigenstrained cube times the inclusion/cell volume fraction; this
matches the production zero-mean convention without using the periodic kernel
as a reference. The tests also check periodic-correction-only error, Ewald split
independence, translated queries and face limits; rank three includes a source
straddling the boundary. Skew-lattice kernel checks test translation and split
invariance. Long mixed DD/inclusion trajectories are not covered by these tests.

Timestep and coupling fixture regressions:
  solvedQuantityCoupling covers ranks 0, 1 and 2 for a single grain; the unsupported
  fully periodic single-grain case belongs to clusterPeriodicityGuard. It retains
  rollback, cache equivalence, periodic sink and fixed-point checks and verifies
  that a finite climb velocity above FLT_MAX yields a positive adaptive timestep.
  Periodic seam subdivision now restricts the physical Catmull-Rom cubic instead
  of fitting independent cubics on shrinking seam pieces. This prevents artificial
  line-tension spikes and their exponential amplification in climb concentration.

frankLoopBoundaryClearance checks density-generated centers against every grain
physical/grain boundary, exclusion of same-grain periodic faces, bounded rejection for impossible clearance with
overlap exclusion disabled, zero-factor compatibility and nonfinite input.
