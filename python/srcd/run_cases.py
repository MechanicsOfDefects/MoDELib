#!/usr/bin/env python3
"""Run the SRCD module's validated cases: each pull request's validation at the quick or the full level, and the
tutorial (the manual's chapter "Spatially resolved cluster dynamics of zircaloy", sections "Approving the pull
requests" and "Running the validated cases").

The cases are the ones the pull requests' reports were made from. A case is run by ``validate_pr.py`` in a process of
its own, which writes ``validation_report.md`` and ``validation_report.json`` into its output folder; this script only
sets the environment, runs it and reads the report back. ``run_cases.ipynb`` beside it is the same driver as a notebook.

Usage::

    python3 python/srcd/run_cases.py --list
    python3 python/srcd/run_cases.py --pr 9 --level quick --build build --out runs
    python3 python/srcd/run_cases.py --all --level quick --build build --out runs
    python3 python/srcd/run_cases.py --tutorial --build build

Some levels read files that are not in the repository (the reported meshes, AIMMS's states, marches already made):
pass their folders with ``--meshes``, ``--aimms-state-11``, ``--aimms-state-12``, ``--reuse-10`` and ``--reuse-12``,
or set the environment variables the table below names.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
VALIDATOR = ROOT / "python" / "srcd" / "validation" / "validate_pr.py"
TUTORIAL = ROOT / "tutorials" / "srcdZirconium"


@dataclass(frozen=True)
class Case:
    """One pull request's validation: what it holds, the manuscript's labels its checks cite, and what it needs."""
    pr: int
    title: str
    labels: tuple[str, ...]
    quick_minutes: float                     # measured on 24 threads (Windows AMD64, 2026-12); rounded up
    full_hours: float | None = None          # None: the pull request has no full level
    environment: tuple[str, ...] = ()        # variables the full level reads
    quick_environment: tuple[str, ...] = ()  # variables the quick level reads (most quick levels need none)
    notes: str = ""
    sources: tuple[str, ...] = field(default=())


CASES: tuple[Case, ...] = (
    Case(1, "the module, the parameters and the derived quantities",
         ("tab:S-mobile", "tab:cd-families", "eq:bc", "eq:pinned-pm", "sec:pinned"), 0.1,
         sources=("include/SRCD/SRCDParameters.h", "include/SRCD/SRCDState.h", "Library/SRCD/Zircaloy2_Harte_573K.txt")),
    Case(2, "the reaction graph and the state",
         ("tab:S-state", "tab:rag-processes", "tab:reduced-walk", "eq:inventories", "eq:walker", "eq:rhoN"), 0.1,
         sources=("python/srcd/network/declaration.py", "include/SRCD/SRCDReactionGraph.h")),
    Case(3, "the log-normal closure, the family geometry and the capture efficiencies",
         ("eq:lognormal", "eq:smooth-width", "eq:Zsk", "eq:Csfbp", "eq:KL", "sec:A-closure-edges"), 0.1,
         sources=("include/SRCD/SRCDLogNormalClosure.h", "include/SRCD/SRCDFamilyGeometry.h", "include/SRCD/SRCDCaptureEfficiencies.h")),
    Case(4, "the basal chain and emission",
         ("eq:Ebasal", "eq:basal-chain", "eq:basal-transfer", "eq:S-em-moments", "tab:gates", "fig:collapse-573K"), 0.1,
         sources=("include/SRCD/SRCDBasalEnergies.h", "include/SRCD/SRCDGaussHermiteEmission.h")),
    Case(5, "the kinetics (rate kernels, right-hand side, Jacobian)",
         ("tab:rag-processes", "sec:kernels", "sec:mobile-block", "sec:slow", "eq:Neq", "eq:rhoN"), 0.1,
         sources=("include/SRCD/SRCDKinetics.h", "include/SRCD/SRCDRightHandSide.h")),
    Case(6, "the mean field (CVODE, the dose schedule, the visible observables)",
         ("sec:surrogate", "sec:slow", "eq:visible-observables", "tab:zry2-crystal-size"), 0.1,
         notes="build SRCDMeanField with Clang and -ffp-contract=off, as the CMake sets",
         sources=("include/SRCD/SRCDMeanField.h", "include/SRCD/SRCDDoseSchedule.h", "include/SRCD/SRCDLoopObservables.h")),
    Case(7, "the meshes (graded and tensor cubes, the grown polycrystal)",
         ("sec:S-mesh", "eq:mesh-size", "tab:zry2-crystal-size", "sec:results-polycrystal"), 1.0, 0.1,
         ("SRCD_REPORTED_MESHES",), ("SRCD_REPORTED_MESHES",), sources=("include/SRCD/SRCDMeshes.h", "python/srcd/meshes/")),
    Case(8, "the fast step",
         ("sec:fem", "eq:fe-residual", "eq:fe-tangent", "eq:forcing", "eq:balance-space", "sec:S-numfull"), 3.5,
         quick_environment=("SRCD_REPORTED_MESHES",), sources=("include/SRCD/SRCDFastStep.h", "include/SRCD/SRCDTransport.h")),
    Case(9, "the march, the slow step, checkpoints and the 100 nm cube",
         ("sec:split", "eq:neighbor-average", "eq:boundary-traffic", "sec:S-robust", "tab:zry2-crystal-size"), 12.0,
         0.5, ("SRCD_REPORTED_MESHES",), sources=("include/SRCD/SRCDMarch.h", "tests/srcd/SRCDMarch.cpp")),
    Case(10, "the single-crystal size study",
         ("sec:results-single-crystal", "tab:zry2-crystal-size", "eq:mixture"), 35.0, 13.0,
         ("SRCD_REPORTED_MESHES", "SRCD_PR10_RUNS"), ("SRCD_REPORTED_MESHES",),
         sources=("include/SRCD/SRCDSizeMeasures.h",)),
    Case(11, "the loop realization",
         ("sec:loop-realization", "app:loop-realization", "fig:loop-sampling-stages"), 5.0, 0.5,
         ("SRCD_REPORTED_MESHES", "SRCD_PR10_RUNS", "SRCD_PR11_AIMMS_STATE"),
         sources=("include/SRCD/SRCDLoopRealization.h",)),
    Case(12, "the polycrystal",
         ("sec:results-polycrystal", "fig:pc-gb-1", "fig:pc-loops", "fig:pc-sizedist", "eq:mixture"), 20.0, 16.0,
         ("SRCD_REPORTED_MESHES", "SRCD_PR12_AIMMS_STATE", "SRCD_PR12_RUN"),
         ("SRCD_REPORTED_MESHES", "SRCD_PR12_AIMMS_STATE"),
         sources=("tests/srcd/SRCDMarch.cpp", "python/srcd/figures/polycrystal_figures.py")),
)
BY_PR = {c.pr: c for c in CASES}


def environment(meshes: Path | None = None, reuse_10: Path | None = None, reuse_12: Path | None = None,
                aimms_state_11: Path | None = None, aimms_state_12: Path | None = None) -> dict:
    """The validator's environment: the caller's, with the folders given here set (a folder not given is left as the
    caller's environment has it)."""
    env = dict(os.environ)
    for name, value in (("SRCD_REPORTED_MESHES", meshes), ("SRCD_PR10_RUNS", reuse_10), ("SRCD_PR12_RUN", reuse_12),
                        ("SRCD_PR11_AIMMS_STATE", aimms_state_11), ("SRCD_PR12_AIMMS_STATE", aimms_state_12)):
        if value is not None:
            env[name] = str(Path(value).resolve())
    return env


def missing(case: Case, level: str, env: dict) -> list[str]:
    """The variables the level reads that are not set (the checks that need them then fail or are not evaluated,
    each saying which variable to set)."""
    wanted = case.environment if level == "full" else case.quick_environment
    return [v for v in wanted if not env.get(v)]


def run(pr: int, level: str = "quick", build: Path = ROOT / "build", out: Path = Path("srcd_runs"),
        env: dict | None = None, python: str = sys.executable) -> dict:
    """Run one pull request's validation; return its summary (see :func:`summary`). The report is written into
    ``out/pr<NN>_<level>/``."""
    if pr not in BY_PR:
        raise ValueError(f"no case for PR {pr}; the cases are {sorted(BY_PR)}")
    folder = Path(out) / f"pr{pr:02d}_{level}"
    folder.mkdir(parents=True, exist_ok=True)
    env = environment() if env is None else env
    command = [python, str(VALIDATOR), "--pr", str(pr), "--level", level, "--build", str(Path(build).resolve()),
               "--out", str(folder.resolve())]
    started = time.perf_counter()
    with open(folder / "validate_pr.log", "w", encoding="utf-8") as log:
        code = subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
    result = summary(folder)
    result.update({"exit_code": code, "wall_s": time.perf_counter() - started, "log": str(folder / "validate_pr.log"),
                   "missing_environment": missing(BY_PR[pr], level, env)})
    return result


def summary(folder: Path) -> dict:
    """The verdicts of a report folder: counts of passed, failed, expected failures and checks not evaluated, and the
    failed checks with their measured values."""
    path = Path(folder) / "validation_report.json"
    if not path.exists():
        return {"folder": str(folder), "report": None, "passed": False, "counts": {}, "failed": []}
    report = json.loads(path.read_text(encoding="utf-8"))
    counts = {"passed": 0, "failed": 0, "expected failures": 0, "not evaluated": 0}
    failed = []
    for check in report["checks"]:
        if check["passed"] is None:
            counts["not evaluated"] += 1
        elif check.get("expected_failure"):
            counts["expected failures"] += 1
        elif check["passed"]:
            counts["passed"] += 1
        else:
            counts["failed"] += 1
            failed.append({k: check[k] for k in ("name", "label", "measured", "expected")})
    return {"folder": str(folder), "report": str(Path(folder) / "validation_report.md"), "passed": report["passed"],
            "counts": counts, "failed": failed}


def run_tutorial(build: Path = ROOT / "build", python: str = sys.executable) -> int:
    """The tutorial's three steps (inputs, the march of the 100 nm cube to 30 dpa, the figures) in its folder."""
    for script, arguments in (("generateInputFiles.py", []), ("runSimulation.py", ["--build", str(Path(build).resolve())]),
                              ("plotResults.py", [])):
        code = subprocess.run([python, script, *arguments], cwd=TUTORIAL).returncode
        if code:
            return code
    return 0


def describe() -> str:
    lines = ["PR  quick   full    title (the manuscript's labels its checks cite)"]
    for c in CASES:
        full = f"{c.full_hours:g} h" if c.full_hours else "-"
        lines.append(f"{c.pr:>2}  {c.quick_minutes:>4g} min {full:>6}  {c.title}")
        lines.append(f"{'':16}labels: {', '.join(c.labels)}")
        if c.quick_environment:
            lines.append(f"{'':16}quick level reads: {', '.join(c.quick_environment)}")
        if c.environment:
            lines.append(f"{'':16}full level reads: {', '.join(c.environment)}")
        if c.notes:
            lines.append(f"{'':16}note: {c.notes}")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    what = parser.add_mutually_exclusive_group(required=True)
    what.add_argument("--list", action="store_true", help="list the cases")
    what.add_argument("--pr", type=int, help="run one pull request's validation")
    what.add_argument("--all", action="store_true", help="run every pull request's validation in order")
    what.add_argument("--tutorial", action="store_true", help="run the tutorial")
    parser.add_argument("--level", choices=("quick", "full"), default="quick")
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--out", type=Path, default=Path("srcd_runs"))
    parser.add_argument("--meshes", type=Path, help="SRCD_REPORTED_MESHES: the reported meshes (PR 7)")
    parser.add_argument("--reuse-10", type=Path, help="SRCD_PR10_RUNS: PR 10's marches already made")
    parser.add_argument("--reuse-12", type=Path, help="SRCD_PR12_RUN: PR 12's march already made")
    parser.add_argument("--aimms-state-11", type=Path, help="SRCD_PR11_AIMMS_STATE: AIMMS's 600 nm state at 30 dpa")
    parser.add_argument("--aimms-state-12", type=Path, help="SRCD_PR12_AIMMS_STATE: AIMMS's polycrystal at 30 dpa")
    a = parser.parse_args()
    if a.list:
        print(describe())
        return 0
    if a.tutorial:
        return run_tutorial(a.build)
    env = environment(a.meshes, a.reuse_10, a.reuse_12, a.aimms_state_11, a.aimms_state_12)
    failures = 0
    for pr in ([a.pr] if a.pr else [c.pr for c in CASES]):
        r = run(pr, a.level, a.build, a.out, env)
        verdict = "PASS" if r["passed"] else "FAIL"
        print(f"PR {pr} ({a.level}): {verdict} {r['counts']} in {r['wall_s']:.0f} s; report {r['report']}")
        for f in r["failed"]:
            print(f"    failed: {f['name']}: {f['measured']} (expected {f['expected']}, {f['label']})")
        if r["missing_environment"]:
            print(f"    not set: {', '.join(r['missing_environment'])}")
        failures += not r["passed"]
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
