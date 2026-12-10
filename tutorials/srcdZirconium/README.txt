Spatially resolved cluster dynamics (SRCD) of Zircaloy-2 at 573 K

Marches the cluster dynamics of the graded 100 nm cube (every face absorbing) at
573 K and 1e-7 dpa/s to 30 dpa with the SRCD module, measures the size
distributions of its loop families at 30 dpa and draws one realization of its
loops as discrete objects. The model is the zircaloy SRCD manuscript's; the code
cites its equations by label. The parameter file is Library/SRCD's
Zircaloy2_Harte_573K.txt (Harte et al.'s specimen).

Build MoDELib with the module (it is off by default; it needs SUNDIALS' CVODE):
  cmake -S . -B build -DBUILD_SRCD=ON
  cmake --build build -j

From this tutorial directory:
  python3 generateInputFiles.py      [--dose 30] [--threads 0] [--seed 20261107]
  python3 runSimulation.py           [--build ../../build]
  python3 plotResults.py

generateInputFiles.py writes inputFiles/: a copy of the parameter file and of the
mesh, march.txt (the march; its grammar is the header of tests/srcd/SRCDMarch.cpp)
and analysis.txt (the measures and the realization of the march's last state).
runSimulation.py runs SRCDMarch on both into output/; the march takes about ten
minutes on 20 threads (OMP_NUM_THREADS, or --threads). plotResults.py draws into
figures/: visible_loops.png (the visible densities and diameters against the dose),
size_distributions.png (each family's size distribution at the final dose, by
eq:mixture over the whole crystal; the narrow peak at a few nm is the nodes on the
absorbing faces, which hold the boundary values and carry about 18 % of the 100 nm
cube's volume weight: a layer that leaves them out removes it) and
realized_loops.png (the realized loops in the cube).

The realization also writes MoDELib's microstructure inputs,
output/analysis_realization_prismaticLoops.txt (the <a> loops) and
output/analysis_realization_frankLoops.txt (the <c> loops), from which a
dislocation-dynamics microstructure can be started.

A march writes a checkpoint at every snapshot; a run resumed from one continues
bit for bit (add "resume output/march_cube_100nm_checkpoint_K.bin" to the block).
The validations of the module are python/srcd/validation/validate_pr.py; see
python/srcd/README.md.
