"""Runs the tutorial's two cases with SRCDMarch: the march (inputFiles/march.txt), then the measures and the loop
realization of its last state (inputFiles/analysis.txt). The outputs go to output/.

    python3 runSimulation.py [--build ../../build]
"""
import argparse
import subprocess
import sys
from pathlib import Path

tutorial = Path(__file__).resolve().parent
repository = tutorial.parents[1]

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--build", type=Path, default=repository / "build", help="the CMake build folder (-DBUILD_SRCD=ON)")
arguments = parser.parse_args()

candidates = [arguments.build / "tests" / "srcd" / name for name in ("SRCDMarch", "SRCDMarch.exe")]
candidates += [arguments.build / "tests" / "srcd" / config / "SRCDMarch.exe" for config in ("Release", "RelWithDebInfo")]
executable = next((c for c in candidates if c.exists()), None)
if executable is None:
    sys.exit(f"SRCDMarch is not built in {arguments.build}: cmake -S . -B build -DBUILD_SRCD=ON && cmake --build build")

inputs, output = tutorial / "inputFiles", tutorial / "output"
output.mkdir(exist_ok=True)
parameters = inputs / "Zircaloy2_Harte_573K.txt"
for case, prefix in (("march.txt", "march"), ("analysis.txt", "analysis")):
    print(f"SRCDMarch {case} ...", flush=True)
    subprocess.run([str(executable), str(parameters), str(inputs / case), str(output / prefix)], check=True)
print(f"done: {output}")
