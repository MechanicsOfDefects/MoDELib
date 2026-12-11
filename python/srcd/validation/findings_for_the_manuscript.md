# Findings for the manuscript

Gathered by `python/srcd/validation/gather_findings.py` from the case files of the SRCD migration (`python/srcd/validation/cases/prNN.yaml`); do not edit by hand. Each pull request records the details the manuscript (`Zr_SRCD_v7.tex`) does not give or gives otherwise, and the printed values its validation holds as expected failures, with what AIMMS's record gives. Labels are the manuscript's.

## PR 2: The reaction graph and the state

- aimms_only: P16, the cascade dissolution of loops and its knockdown, is in neither tab:rag-processes (fifteen classes) nor tab:reduced-walk; the manuscript names it once, as inactive in the calibration (sec:S-data-sources). Its edges cannot be rebuilt from the manuscript. (pattern `^P16_`, count `16`)
- aimms_only: The trap-site nucleation edges (AIMMS's decision 11, the manuscript's version 5, eq:trap-nucleation) are not in version 7; opt-in in AIMMS and firing at zero with the control off. (pattern `^P5_cascade_(a1|a2|a3)_unpinned$`, count `3`)
- aimms_only: The joined-cascade edges (AIMMS's decision 12, the manuscript's version 6, eq:nuc-shadow-kept) are not in version 7; opt-in in AIMMS and firing at zero with the control off. (pattern `^P5_cascade_(a1|a2|a3|a1v|a2v|a3v|sfp|sfbp)_joined$`, count `8`)
- outside_tables: The network's thermal recovery is eq:rhoN's, not an edge of tab:reduced-walk. (label `P10_network_recovery`)
- outside_tables: The network's radiation recovery is eq:rhoN-rad's, not an edge of tab:reduced-walk. (label `P10_network_radiation_recovery`)
- outside_tables: The network's thermal vacancy emission is the second term of eq:SvL, not an edge of the tables. (label `P11_network_vacancy_emission`)
- outside_tables: A grain boundary's thermal vacancy emission in the mean field is read from eq:bc's c^v_th; the tables give the absorption only, and tab:rag-general says the boundary sink is mean field only. (label `P13_boundary_vacancy_emission`)
- readings: tab:reduced-walk prints P7's deposit on the captured species as "-|m^m| on m". Read as m's concentration, the capture of a 2i or a 3i breaks u^T nu_e = 0 (B03) on 20 edges; the declaration removes one cluster (the reading AIMMS also takes). (edge_pattern `^P7_`, literal_violations `20`)
- readings: tab:reduced-walk says P15's and J^min's content returns to "the mobile species" (k -> M); the declaration returns it to the monomer of the family's polarity, as AIMMS does. (edge_pattern `^(P15_|Jmin_)`)
- readings: tab:reduced-walk gives P12's deposit as Theta^(j) moved from tail to head, which describes the collapses; the coalescence cf + cf -> cp is declared from eq:coal-cp per firing at rate omega_c nu_LL phi_LL n_cf. (edge_pattern `^P12_coalescence`)
- readings: The ledger columns are not printed per edge in the manuscript; the declaration derives them from eq:inventories by one rule (production at the cascade, sink or boundary_loops at the network and a grain boundary, recombination -Delta I on an internal edge), and every one equals AIMMS's.

## PR 3: The log-normal closure, the family geometry and the capture efficiencies

- eq:smooth-width: sec:A-closure-edges says the model keeps the clamp, eps = 0, while sec:S-projection says the joint calibration uses a common width floor of 0.05, which the parameter file the runs used (Library/SRCD/Zircaloy2_Harte_573K.txt, from AIMMS's record) sets (closure = smooth, closure_width_floor = 0.05).
- eq:Zsk: the manuscript applies A_c to 'the three basal states' while the chain has four basal families (sfp, sfbp, cf, cp); A_c is applied to all four, as in AIMMS.
- eq:nature-bias names i and v on the six prismatic variants; AIMMS applies beta_IV to the capture of i, 2i and 3i on the interstitial prismatic loops (rate_kernels.hpp, family_context), and so does MoDELib (not stated in the manuscript).
- eq:Zsk, eq:KL: Z0 and Z_N of 2i and 3i are taken as those of i (not stated in the manuscript).
- eq:lognormal: the degenerate cases (empty family, Delta < 1 with eps = 0, the monodisperse gate, the underflow of c^2 below 1e-308) are choices of the code the manuscript does not state.

## PR 4: The basal chain and emission

- eq:mstar and tab:gates: the joint calibration's kappa_p = 0.6197 (the parameter file, AIMMS's runs) lies above 0.579, where the bipyramid's critical size drops to the floor of the ladder: in the runs every bipyramid collapses as it forms (m*_bcol = 2, m^min_cp = 2), and m*_col = 210.2, near the lower end of 200-1000. tab:gates prints the reference kappa_p's 400 and about 900.
- eq:mstar: the manuscript's script returns m*_coal = 0 where Delta E_coal < 0 at every size; the code places it on the floor of the ladder, m^min of the vacancy families (2), as the sentence after eq:mstar says. Not applied either way.
- eq:basal-transfer: the kinetics take nu_t constant above the gate at its value at the gate (2H_k), the lower bound of eq:nu-col; the manuscript reads eq:basal-transfer as eq:basal-chain 'up to its weak dependence on Delta g_t'.
- eq:S-em-moments and eq:S-Jmin: the family's effective c^{v,eq}_k, <alpha_k>/(Delta^{-1/8} xi_k(m_bar) Z_{k,v} Dbar^v), at which family-level emission balances family-level capture, is a choice of the code (AIMMS's), not written in the manuscript.
- sec:A-emission: a TODO comment of the manuscript source (after eq:eps-sfp) says the values of gamma_b, gamma_pi, b_b, b_pi, K_b, K_pi are not yet set, while sec:S-basal-data sets them.

Printed values held as expected failures (the check, then what was measured):

- `m_bcol_at_kappa_low`: "about 2700" read with four significant figures (the reading as written); 2729.35 rounds to 2700 at the two figures of an integer's non-zero digits, held beside it (m_bcol_at_kappa_low_about), a reading chosen after the run.
- `cavity_crossover`: "about 1570" read with four significant figures (the reading as written); 1568.45 rounds to 1570 at three figures, held beside it (cavity_crossover_about), a reading chosen after the run.
- `b10_16_nodes`: B10's 1e-8 is not met at the edge of the domain fixed before the run: 16 against 64 nodes differ by 1.98e-8 for the bipyramid at Delta = 1.5 and m_bar = 50 (AIMMS's default of 16 nodes, DEFAULT_GAUSS_HERMITE_NODES); 64 nodes agree with adaptive quadrature to 7e-15, so the miss is the 16-node rule's, not the kernel's.
- `binding_sfp_10`: the manuscript prints 0.98 eV; the energies give 0.9742, which rounds to 0.97, and the manuscript's own script prints 0.974 (basal_energies_output.txt): a rounding of the typeset text
- `novc_binding_sfp_10`: tab:S-novc prints 0.98 eV; computed 0.9742 (the script prints 0.97)
- `novc_alpha_sfp_10`: tab:S-novc prints 9.6e-6 1/s; computed 9.690e-6, which rounds to 9.7e-6 (the script prints 9.69e-06)
- `novc_binding_sfp_100`: tab:S-novc prints 1.18 eV; computed 1.1743, which rounds to 1.17 (the script prints 1.17)
- `nu_above_floor_450K_0.6eV`: sec:S-basal says nu_t exceeds 1e8 1/s at 450-750 K; at 450 K with 2H_k = 0.6 eV the rate at the gate is 9.2e6 1/s (the statement holds at 2H_k = 0.5 eV, and at 573 K for every admissible 2H_k, as fig:collapse-573K says)

## PR 5: The kinetics (rate kernels, right-hand side, Jacobian)

- AIMMS's Python reference (kinetics_reference.py) and its kernel disagree on what the thermal-emission switch silences in P10: the reference keeps c^v_th in the network's exchange speed (eq:rhoN), the kernel drops it (v1_P10).
- sec:S-numfull says the slow step integrates 'the immobile system of each node, 37 unknowns' and factors 'dense local blocks of dimension 37'. The model's state has 35 unknowns (eq:Neq: 4 mobile, 30 moments, rho_N), of which the slow step integrates the 31 immobile ones with the four mobile frozen (AIMMS's jacobian_blocks: immobile 31 x 31); 37 matches neither. For the author.
- On the Zircaloy-2 file (kappa_p = 0.6197) the bipyramid's collapse gate is at the floor of the vacancy ladder (PR 4), so every bipyramid made by cascade nucleation collapses at nu_bcol, 1.9e9 1/s at 573 K: the stiffest mode of the right-hand side whenever production is on. AIMMS's B04 and B12 were sized for its trial set, where m*_bcol = 891.

Printed values held as expected failures (the check, then what was measured):

- `v1_P10`: With the thermal emission off (the request words 011010), the network's exchange speed of eq:rhoN in AIMMS's Python reference keeps the thermal vacancy concentration c^v_th, while AIMMS's kernel, and MoDELib's (equal to it bit for bit), drop it with the switch: 11 of 142 requests differ, by up to 2.4e-8 of P10's largest entry (c^v_th / c^v at 673 K). AIMMS's own V1 test holds P10 with every switch on only. With emission on P10 agrees to round-off. For the author: which the switch means.
- `b06_manuscript_surrogate`: sec:S-numfull states agreement with central differences to 1e-10; the Richardson-extrapolated differences of AIMMS's B06 reach 1.6e-10 (row-relative) and 1.5e-7 (entry-relative) at the surrogate's states, the differences' own error. AIMMS's B06 holds 1e-6, met.
- `b06_manuscript_slow_step`: sec:S-numfull states agreement with central differences to 1e-10; the slow step's states reach 3.4e-10 (row-relative) and 1.7e-7 (entry-relative), the differences' own error. AIMMS's B06 holds 1e-6, met.
- `b12_transfer`: AIMMS's integrated collapse holds what the pyramid and bipyramid lose equal to what the faulted and perfect loops gain to 1e-6 (on its trial set nothing else moves in 2e-7 s). On the Zircaloy-2 file the seed's interstitials (c_i falls by 4.5e-11) annihilate 1.0e-11 of the dense faulted loops' content in the run: 5.7e-4 of the transfer. The ledger closes to 2e-16 through it.

## PR 6: The mean field (CVODE, the dose schedule, the visible observables)

- Finding 1, settled by the author (decision:platform-tolerance, 9 December 2026): s_A + s_M measured on one platform does not bound the difference between two once the trajectory reaches its plateau (past 5 dpa the tenfold tightening moves the Windows runs by 1e-9 to 1e-10 relative while the macOS record differs by 1e-6 to 1e-8; at most 1.2e-4 relative in an entry and 1.1e-5 in a visible density or diameter, at 0.4 dpa). A comparison with a record from another platform is therefore held to d_P + s_A + s_M, the platforms' measured difference plus the same-platform bound; MoDELib's states equal AIMMS's Windows rerun bit for bit, so |q_M - q_A| = d_P there.
- The run of tab:zry2-crystal-size was made at AIMMS 65d257a, before the pinned 908940e; the exporter accepts it (RUN_EXCEPTIONS) because the model's folder differs by one line the surrogate does not read and the 162 kernel inputs are equal bit for bit.

## PR 7: The meshes (graded and tensor cubes, the grown polycrystal; MoDELib's quadratic space on them)

- MoDELib's LagrangeElement found a quadratic node by its position, with CompareVectorsByComponent<double,3,float>, whose float tolerance is not a strict weak ordering: on the 600 nm cube it made 533,424 nodes, six duplicated, against 533,418. A node is now found by its topology (the global ids of the vertices it is made from and their weights, include/FEM/LagrangeElement.h, FiniteElement.h), its position computed as before; an element type without the topology keeps the position lookup.
- Under MSVC LagrangeElement's static baryNodalCoordinates were read before StarsAndBars's static table was set (the order of static initialization across translation units), so every node sat at the element's first vertex; they are now computed from StarsAndBars<dim+1,degree>::sAb() itself.
- An executable that includes SimplicialMesh needs more than MSVC's 1 MB stack on the 600 nm cube (PlanarMeshFace's recursion): SRCDMeshes links with /STACK:268435456. On the author's Windows machine executables built by Clang that include SimplicialMesh were removed by the antivirus, so the PR's numbers were made with MSVC.

## PR 8: The fast step (the steady mobile block on the quadratic space; inexact Newton, GMRES, two-level preconditioner)

- MoDELib's weak-form expressions (include/FEM's BilinearWeakForm and LinearWeakForm) integrate products of shape functions with known coefficients; the fast step's reaction is a pointwise nonlinear rate with its Jacobian, evaluated from the immobile state interpolated to each quadrature point, so SRCDFastStep.h writes the element sums out itself on LagrangeElement<3,2>'s shape functions and GaussLegendre<3,4>.
- Eigen's restarted GMRES (unsupported/Eigen/IterativeSolvers) preconditions from the left and stops on the preconditioned residual relative to its start; eq:forcing bounds the true relative residual (AIMMS preconditions from the right and stops on it). On the 100 nm seed one call left the true residual about ten times above the forcing term, so SRCDFastStep calls Eigen's GMRES again from its own iterate, asked for the reduction still needed, until the true residual meets the term (two calls a solve here); the counts are the sums.

## PR 9: The march (the Lie split, the slow step per node, neighbor averaging, checkpoints) and the 100 nm cube

- P14's gate on a crystal with no absorbing face (d = infinity, as AIMMS's march gives it) made MoDELib's dual-number quotient in the log-normal gate infinity times zero, a non-finite Jacobian, and CVODE's corrector failed in the first microsecond of the slow step. The gates now return their exact limits at an infinite threshold (0 above, 1 below); no value at a finite threshold changes (PRs 1 to 8 pass again on the rebuilt tree).
- V2 compares each quantity's largest difference over the doses with its largest sensitivities (PR 8's rule for a field, applied to a trajectory), plus the rounding of the sums over the nodes, 2 (n - 1) u sum |w_i y_i| / sum w_i (each code's sum within (n - 1) u sum |terms| whatever its order). Without that term five quantities whose tightening moves nothing (s = 0: the sfbp family's n, c and q, two production ledgers, rho_N at the seed) differ by 1e-15 to 4e-15 relative, the order of the two codes' sums. Accepted by the author on 2026-12-09.
- AIMMS's locked smoke march (its provisional parameter set, which MoDELib has no parameter file for) is not ported: left out by the author's decision of 2026-12-09; the gates B24 to B28 run on the Harte parameter file.
- The first slow step deduplicates one node fewer than AIMMS's rerun (5,634 cases against 5,633): a pair of rows at the deduplication's relative tolerance 1e-8 falls on the other side of it; from the second step every node is its own case in both codes.
- MoDELib's checkpoint is a binary file of its own (the rows as their bits, the counters, an identity of the parameter file's and the mesh's hashes and the controls), not AIMMS's Arrow IPC: a restart is held within MoDELib (B24), as the plan states.
- B26 on the closed crystal has no cold baseline (no pure-diffusion start exists without absorbing faces); the warm mean is gated alone, as AIMMS's test does. B27 on the absorbing crystal is recorded, not gated, as in AIMMS.
- The table's citation of PR 3 in SRCDLogNormalClosure.h named a label the manuscript does not have (sec:moment-reduction); it is sec:moments.

## PR 10: The single-crystal size study (interior and near-face measures, eq:mixture, the four cubes)

- The sentence "The basal loops reach a constant mean diameter of 118.6 nm at 30 dpa, 12 % above the mean field value of 106 nm, while the prismatic loops reach 7.7e21 m^-3 and 7.5 nm" of sec:results-single-crystal matches no measure of the four cubes in AIMMS's records: the size study's comparison.json holds none of the three numbers, and the bundle's interiors and shells at 30 dpa give 106.6 nm, 5.83e21 m^-3 and 9.43 nm in the 1500 nm interior and 94.6 nm, 4.89e21 m^-3 and 11.0 nm in the 600 nm interior. Their source (another run or a mean-field calculation at a matched sink) is open for the author; they are not checked here.

Printed values held as expected failures (the check, then what was measured):

- `v2_1500_means`: Accepted by the author's decision of 2026-12-10: agreement with the published results is enough, and every printed value of sec:results-single-crystal is met (V1). MoDELib's 1500 nm march differs from AIMMS's record by at most 5.0e-6 relative (largest ratio to the bound 5.0, quantity 7, 15 of 43 above); Cause: round-off grows in the march past about 10 dpa (measured: the difference rises tenfold from 5 to 30 dpa); AIMMS's own march rerun on Windows differs from its macOS record by up to 8.0e-7 relative in the same pattern, and is bit for bit the same on 12 and 24 threads.
- `v2_1500_visible`: Accepted by the author's decision of 2026-12-10: agreement with the published results is enough, and every printed value of sec:results-single-crystal is met (V1). The visible entries of the 1500 nm march differ from AIMMS's record by at most 2.7e-6 relative (ratio 3.7, 2 of 4 above); Cause: round-off grows in the march past about 10 dpa (measured: the difference rises tenfold from 5 to 30 dpa); AIMMS's own march rerun on Windows differs from its macOS record by up to 8.0e-7 relative in the same pattern, and is bit for bit the same on 12 and 24 threads.
- `v2_1500_regions`: Accepted by the author's decision of 2026-12-10: agreement with the published results is enough, and every printed value of sec:results-single-crystal is met (V1). The 1500 nm march's 30 dpa interior and shells hold AIMMS's nodes exactly and differ by at most 3.4e-6 relative (bound 7.4e-7); Cause: round-off grows in the march past about 10 dpa (measured: the difference rises tenfold from 5 to 30 dpa); AIMMS's own march rerun on Windows differs from its macOS record by up to 8.0e-7 relative in the same pattern, and is bit for bit the same on 12 and 24 threads.

## PR 11: The loop realization (importance, rejection and stratified sampling; MoDELib's microstructure input)

- The two-sample tests are held at 5 % family-wise (Bonferroni over the 16 tests: four groups by x, y, z and the radius, each p >= 0.05/16). Per test at 5 %, the first quick run (seed 20261125 0) missed y for the interstitial a-loops (p = 0.026) and for all loops (0.0499). Nine MoDELib seeds on AIMMS's state agree with one another in y (pairwise p 0.13 to 0.72), and their pooled mean y is 297.6 nm, the 600 nm cube's centre (the field is symmetric). AIMMS's single realization has mean y 312.3 nm, about 2.5 standard errors off centre, so every comparison with it in y is low: a property of that one draw, not a difference between the codes.

## PR 12: The polycrystal (rotated tensors, absorbing grain boundaries, the 16-grain periodic cell)

- rho_N 0.01: AIMMS's record gives 4.5497e14 at 1e-2 dpa (interior mean, d > 50 nm), which rounds to 4.5e14; the text's 4.6e14 is 4.55 rounded a second time. A finding for the author.
- rho_N from 0.1: AIMMS's record gives 5.133e14 to 5.1452e14 from 0.1 dpa (interior mean), which rounds to 5.1e14; the text's 5.2e14 matches no reading (the whole cell is 5.36e14). A finding for the author.
- perfect basal expected: AIMMS's realization gives an expected perfect basal count of 0.3838 in the cell (0.0623 in the interior); the text's 0.3 truncates it. A finding for the author.
- cf interior diameter 30: AIMMS's record gives 96.93 nm (96.6 to 97.9 nm from 0.1 dpa); the text's 96 truncates it. A finding for the author.
- Two readings of the text are not the interior volume mean: the a-loop peak is 5.0 times, and the pyramids 2.1e18 m^-3, the unweighted mean of the profile bins beyond 50 nm (the drawn curve), 4.97 and 2.10e18; the interior volume means give 4.50 and 2.34e18. The vacancy a-loop interior diameter 9.9 nm is the value at 1 dpa (9.9495; 9.9501 at 30 dpa).
- The two-sample tests of the loops are held at 5 % family-wise (Bonferroni over 16 tests), as in PR 11, whose finding explains why: AIMMS's realization is one draw.

Printed values held as expected failures (the check, then what was measured):

- `v2_interior_means`: Accepted by the author's decision of 2026-12-10: agreement with the published results is enough, and every printed value of sec:results-polycrystal is met (V1) but the four findings of the text. The interior means differ from AIMMS's record by at most 2.0e-6 relative (largest ratio to PR 9's tolerance 8.1, quantity 31, 5 of 43 above); Cause: round-off grows in the long march to 30 dpa, as in PR 10's 1500 nm cube, where AIMMS's own march differs between macOS and Windows by up to 8.0e-7 relative in the same pattern; AIMMS's polycrystal record was made on macOS arm64.
- `v2_profiles`: Accepted by the author's decision of 2026-12-10: agreement with the published results is enough, and every printed value of sec:results-polycrystal is met (V1) but the four findings of the text. The profiles differ from AIMMS's record at most 52.6 times PR 9's tolerance (quantity 11, 13 of 43 above), taken bin by bin against each bin's largest value; Cause: round-off grows in the long march to 30 dpa, as in PR 10's 1500 nm cube, where AIMMS's own march differs between macOS and Windows by up to 8.0e-7 relative in the same pattern; AIMMS's polycrystal record was made on macOS arm64.
- `AIMMS's record_rho_N 0.01`, `MoDELib_rho_N 0.01`: AIMMS's record gives 4.5497e14 at 1e-2 dpa (interior mean, d > 50 nm), which rounds to 4.5e14; the text's 4.6e14 is 4.55 rounded a second time. A finding for the author.
- `AIMMS's record_rho_N from 0.1`, `MoDELib_rho_N from 0.1`: AIMMS's record gives 5.133e14 to 5.1452e14 from 0.1 dpa (interior mean), which rounds to 5.1e14; the text's 5.2e14 matches no reading (the whole cell is 5.36e14). A finding for the author.
- `AIMMS's record_perfect basal expected`, `MoDELib_perfect basal expected`: AIMMS's realization gives an expected perfect basal count of 0.3838 in the cell (0.0623 in the interior); the text's 0.3 truncates it. A finding for the author.
- `AIMMS's record_cf interior diameter 30`, `MoDELib_cf interior diameter 30`: AIMMS's record gives 96.93 nm (96.6 to 97.9 nm from 0.1 dpa); the text's 96 truncates it. A finding for the author.
- `perfect basal expected`: MoDELib's realization on AIMMS's 30 dpa state gives an expected perfect basal count of 0.3838 in the cell, as AIMMS's does; the text's 0.3 truncates it. A finding for the author.
