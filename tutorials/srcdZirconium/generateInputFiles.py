"""Spatially resolved cluster dynamics (SRCD) of Zircaloy-2 at 573 K: the input files of the tutorial.

Writes into inputFiles/:
  Zircaloy2_Harte_573K.txt   a copy of Library/SRCD's parameter file (edit the copy, never the library's)
  cube_100nm.msh             a copy of the 100 nm cube of tests/srcd/meshes (sec:S-mesh of the manuscript)
  march.txt                  the march of the cube to the final dose, its nodal state written at that dose
  analysis.txt               the measures of that state (eq:mixture) and one realization of its loops
                             (sec:loop-realization)

Then run runSimulation.py (the two cases with SRCDMarch) and plotResults.py (the figures). The case-file grammar is the
header of tests/srcd/SRCDMarch.cpp.
"""
import argparse
import shutil
from pathlib import Path

tutorial = Path(__file__).resolve().parent
repository = tutorial.parents[1]

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--dose", type=float, default=30.0, help="the final dose, dpa (default 30, about ten minutes on 20 threads)")
parser.add_argument("--threads", type=int, default=0, help="OpenMP threads of the slow step (0: the default)")
parser.add_argument("--seed", type=int, default=20261107, help="the seed of the loop realization")
arguments = parser.parse_args()

inputs = tutorial / "inputFiles"
inputs.mkdir(exist_ok=True)

# the parameter file: Zircaloy-2 at 573 K, Harte et al.'s specimen (tab:zry2-parameters)
parameter_name = "Zircaloy2_Harte_573K.txt"
shutil.copy2(repository / "Library" / "SRCD" / parameter_name, inputs / parameter_name)
parameters = {}
for raw in (inputs / parameter_name).read_text(encoding="utf-8").splitlines():
    if "=" in raw and raw.strip().endswith(";") and not raw.lstrip().startswith("#"):
        key, value = raw.split("=", 1)
        parameters[key.strip()] = value.strip().rstrip(";")

# the mesh: the graded 100 nm cube, every face absorbing; its coordinates are in nm
mesh = inputs / "cube_100nm.msh"
shutil.copy2(repository / "tests" / "srcd" / "meshes" / "crystal_cube_100nm_f10_n1_far28_d33_k0.25_seed0.msh", mesh)

# the conditions: temperature (K), dose rate (dpa/s), the specimen's network multiplier s, the prismatic cascade
# partition c_p, the nucleus size m_nuc, and k^2_gb (read on a closed crystal only)
temperature, dose_rate = float(parameters["reference_temperature"]), 1.0e-7
conditions = [temperature, dose_rate, float(parameters["network_density_multiplier"]),
              float(parameters["prismatic_cascade_partition"]), float(parameters["m_nuc_a"]), 0.0]

# the snapshot doses, logarithmic to the final dose (the manuscript's runs write 18)
snapshots = [d for d in (1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.03, 0.1, 0.2, 0.4, 1.0, 2.0, 5.0, 10.0, 14.5, 20.0, 24.5, 30.0)
             if d < arguments.dose] + [arguments.dose]


def words(values):
    return " ".join(repr(v) if not isinstance(v, str) else v for v in values)


# the controls of the manuscript's runs (sec:split): two substeps an interval, a fast step every substep, theta = 0.1
# of eq:neighbor-average, nodes whose rows agree to 1e-8 integrated once, the fast step started warm
common = [f"mesh {mesh.as_posix()} 1e-09 absorbing", "conditions " + words(conditions), "switches 1 1",
          f"march 2 1 0.1 1e-08 {arguments.threads} warm", "slow 1e-06 1e-20 20000", "fast 1e-05 1e-06 0.001 1e-12"]

(inputs / "march.txt").write_text("\n".join(
    ["run cube_100nm", "kind march"] + common
    + ["snapshots " + words(snapshots), "checkpoints yes", f"states {arguments.dose!r}", "layer 50.0", "end"]) + "\n",
    encoding="utf-8")

# the state the march writes at the final dose is its last snapshot: output/march_cube_100nm_<K>.state
state = (tutorial / "output" / f"march_cube_100nm_{len(snapshots)}.state").as_posix()
(inputs / "analysis.txt").write_text("\n".join(
    ["run cube_100nm", "kind measures"] + common
    + [f"snapshots {arguments.dose!r}", f"inputs {state}", "layer 50.0",
       "shells 0 5 10 15 20 30 40 50", f"mixtures {arguments.dose!r}", "end",
       "run realization", "kind realize"] + common
    + [f"snapshots {arguments.dose!r}", f"inputs {state}", f"seed {arguments.seed} {len(snapshots)}", "end"]) + "\n",
    encoding="utf-8")

print(f"wrote {inputs}: {parameter_name}, cube_100nm.msh, march.txt ({len(snapshots)} snapshots to {arguments.dose:g} dpa),"
      " analysis.txt")
