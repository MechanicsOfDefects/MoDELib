#!/usr/bin/env python3
"""Run a pull request's validation of the SRCD migration and write its report (migration plan, sec:mig-scripts).

    python3 validate_pr.py --pr N [--level quick|full] [--build DIR] [--references DIR] [--out DIR]

It runs the pull request's cases (``cases/prNN.yaml``) through ``run_srcd.run_case``, compares them with the
manuscript (V1) and with AIMMS's reference bundles (V2) by the rules of ``compare.py``, and writes
``validation_report.md`` and ``validation_report.json``, which are attached to the pull request. It exits with 1 when
any check fails. Nothing here imports AIMMS: AIMMS's side is the bundle, checked against its manifest's hashes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))

import compare as cmp  # noqa: E402
from run_srcd import run_case, sha256  # noqa: E402

#: The temperatures the manuscript prints values at; written after the bundle's grid.
PRINTED_TEMPERATURES_K = (473.0, 573.0, 673.0)


def load_bundle(directory: Path) -> tuple[dict, dict, dict]:
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    for name, digest in manifest["files"].items():
        if sha256(directory / name) != digest:
            raise RuntimeError(f"the bundle's {name} does not hash to its manifest's SHA-256")
    arrays = dict(np.load(directory / "arrays.npz"))
    values = json.loads((directory / "values.json").read_text(encoding="utf-8"))
    return manifest, arrays, values


def parse_output(path: Path, n_species: int, n_rotations: int, n_temperatures: int, n_pairs: int) -> dict:
    out = {"input": {}, "geometry": {}, "specimen": {}, "energies": {},
           "mean": np.full((n_species, n_temperatures), np.nan),
           "anisotropy": np.full((n_species, n_temperatures), np.nan),
           "tensor": np.full((n_species, n_rotations, n_temperatures, 3, 3), np.nan),
           "vacancy_fraction": np.full(n_temperatures, np.nan),
           "window_ratio": np.full((n_pairs, n_temperatures), np.nan),
           "window_open": np.zeros((n_pairs, n_temperatures), dtype=bool)}
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        kind = w[0]
        if kind in ("input", "geometry", "specimen"):
            out[kind][w[1]] = float(w[2])
        elif kind == "closure":
            out["closure"] = (w[1], *map(float, w[2:]))
        elif kind == "energies":
            out["energies"][w[1]] = (float(w[2]), float(w[3]))
        elif kind in ("mean", "anisotropy"):
            out[kind][int(w[1]), int(w[2])] = float(w[3])
        elif kind == "tensor":
            out["tensor"][int(w[1]), int(w[2]), int(w[3])] = np.array(w[4:13], dtype=float).reshape(3, 3)
        elif kind == "vacancy_fraction":
            out["vacancy_fraction"][int(w[1])] = float(w[2])
        elif kind == "window":
            out["window_ratio"][int(w[1]), int(w[2])] = float(w[3])
            out["window_open"][int(w[1]), int(w[2])] = w[4] == "1"
    return out


def quantity(result: dict, species: list[str], temperatures: list[float], name: str) -> float:
    """A V1 quantity by its name in the case file."""
    parts = name.split(".")
    if name == "c_over_a":
        return result["input"]["lattice_c"] / result["input"]["lattice_a"]
    if parts[0] in ("input", "geometry"):
        return result[parts[0]][parts[1]]
    if parts[0] == "energies":
        return result["energies"][parts[1]][0 if parts[2] == "22" else 1]
    if parts[0] in ("anisotropy", "mean"):
        return result[parts[0]][species.index(parts[1]), temperatures.index(float(parts[2]))]
    if parts[0] == "vacancy_fraction":
        return result["vacancy_fraction"][temperatures.index(float(parts[1]))]
    raise KeyError(name)


def validate_pr01(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    report = cmp.Report(pr=1)
    manifest, A, values = load_bundle(references / case["bundle"])
    species = values["species"]
    grid = [float(T) for T in A["temperatures_K"]]
    temperatures = grid + list(PRINTED_TEMPERATURES_K)
    pairs = A["split_pairs_eV"]

    input_file = out / "inputs.txt"
    out.mkdir(parents=True, exist_ok=True)
    lines = [f"T {T!r}" for T in temperatures]
    lines += ["R " + " ".join(repr(float(x)) for x in R.ravel()) for R in A["rotations"]]
    lines += [f"S {float(si)!r} {float(sv)!r}" for si, sv in pairs]
    input_file.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")

    parameter_file = ROOT / case["parameter_file"]
    output_file = out / "derived_quantities.txt"
    executable = build / case["executable"]
    run_case([executable, parameter_file, input_file, output_file], out / "run",
             {"parameter_file": parameter_file, "inputs": input_file, "bundle_manifest":
              references / case["bundle"] / "manifest.json"})
    result = parse_output(output_file, len(species), len(A["rotations"]), len(temperatures), len(pairs))
    n = len(grid)

    # --- the parameter file read by TextFileParser: every kernel input the record's double, bit for bit (B01)
    record = json.loads((ROOT / case["parameter_record"]).read_text(encoding="utf-8"))["kernel_inputs_si"]
    missing = sorted(set(record) - set(result["input"]))
    differ = sorted(k for k in record if k in result["input"] and result["input"][k] != record[k])
    report.add(cmp.Check("kernel inputs read by TextFileParser", "exact (the record's double)",
                         not missing and not differ, f"{len(missing)} missing, {len(differ)} differ of {len(record)}",
                         "0 missing, 0 differ", "B01", ", ".join(missing + differ)))
    ties = [("migration_energy_i", "migration_energy_2i"), ("migration_energy_i", "migration_energy_3i"),
            ("migration_split_i", "migration_split_2i"), ("migration_split_i", "migration_split_3i")]
    broken = [f"{a} != {b}" for a, b in ties if result["input"][a] != result["input"][b]]
    report.add(cmp.Check("ties of the interstitial clusters", "exact", not broken, "; ".join(broken) or "all hold",
                         "all hold", "tab:S-mobile, B01"))
    closure = result.get("closure", ("",))
    report.add(cmp.Check("closure settings", "exact", closure == ("smooth", 0.05, 1e-18, 0.1), repr(closure),
                         repr(("smooth", 0.05, 1e-18, 0.1)), "sec:moments"))

    # --- V2: the lattice geometry, against AIMMS's and against the file's own values
    names = values["geometry_names"]
    modelib_geometry = np.array([result["geometry"][g] for g in names])
    cmp.v2_pointwise(report, "lattice geometry vs AIMMS", modelib_geometry, A["geometry"],
                     A["one_ulp_change_geometry"], "eq:radius, eq:Rsfp, eq:Rsfbp, eq:sfp-shape")
    # every geometry entry the file carries, each to the measured change of the AIMMS quantity that defines it (the
    # three prismatic and three vacancy-prismatic scales are one quantity, b_e is b_pi); an entry with none (a, c/2
    # and c as edge components and Burgers vectors) falls to the rule's floor of one ulp
    defining = {name: name for name in names}
    defining.update({f"lambda_{f}": "lambda_a1" for f in ("a2", "a3", "a1v", "a2v", "a3v")})
    defining["b_e"] = "b_pi"
    change = dict(zip(names, A["one_ulp_change_geometry"]))
    file_names = [k for k in result["geometry"] if k in record]
    cmp.v2_pointwise(report, "lattice geometry vs the parameter file (AIMMS's kernel inputs)",
                     [result["geometry"][k] for k in file_names], [record[k] for k in file_names],
                     [change.get(defining.get(k, ""), 0.0) for k in file_names], "tab:cd-families")

    # --- V1: the manuscript
    for item in case["v1"]:
        value = quantity(result, species, temperatures, item["quantity"]) * item.get("scale", 1.0)
        cmp.v1_printed(report, item["name"], value, item["printed"], item["label"])
    for item in case.get("not_evaluated", []):
        cmp.not_evaluated(report, item["name"], item["label"], " ".join(item["reason"].split()))

    # --- AIMMS's benchmarks B02 and B13
    b02 = case["benchmarks"]["B02"]
    omega_a3 = result["geometry"]["omega"] * 1e30
    report.add(cmp.Check("B02 Omega (A^3)", f"abs {b02['Omega_A3']['abs_tol']}",
                         abs(omega_a3 - b02["Omega_A3"]["expected"]) <= b02["Omega_A3"]["abs_tol"], repr(omega_a3),
                         repr(b02["Omega_A3"]["expected"]), "B02"))
    for family, expected in b02["lambda_nm"]["expected"].items():
        value = result["geometry"][f"lambda_{family}"] * 1e9
        report.add(cmp.Check(f"B02 lambda_{family} (nm)", f"abs {b02['lambda_nm']['abs_tol']}",
                             abs(value - expected) <= b02["lambda_nm"]["abs_tol"], repr(value), repr(expected), "B02"))
    g, tol = result["geometry"], b02["identities_rel_tol"]
    a = result["input"]["lattice_a"]
    identities = {"lambda_cp = lambda_cf / sqrt 2": (g["lambda_cp"], g["lambda_cf"] / math.sqrt(2.0)),
                  "lambda_sfp = sqrt 2 a": (g["lambda_sfp"], math.sqrt(2.0) * a),
                  "pi R^2 (b.n) / Omega = m at m = 100 (a1)":
                      (math.pi * (g["lambda_a1"] * 10.0) ** 2 * g["edge_component_a1"] / g["omega"], 100.0),
                  "pi R^2 (b.n) / Omega = m at m = 100 (cf)":
                      (math.pi * (g["lambda_cf"] * 10.0) ** 2 * g["edge_component_cf"] / g["omega"], 100.0)}
    for name, (left, right) in identities.items():
        report.add(cmp.Check(f"B02 {name}", f"rel {tol}", math.isclose(left, right, rel_tol=tol), repr(left),
                             repr(right), "B02"))
    report.add(cmp.Check("B02 lambda_sfbp = a", "exact", g["lambda_sfbp"] == a, repr(g["lambda_sfbp"]), repr(a),
                         "B02"))
    b13 = case["benchmarks"]["B13"]["p_v"]
    for T, expected in b13["expected"].items():
        value = result["anisotropy"][species.index("v"), temperatures.index(float(T))]
        report.add(cmp.Check(f"B13 p^v at {T} K", f"abs {b13['abs_tol']}", abs(value - expected) <= b13["abs_tol"],
                             repr(float(value)), repr(expected), "B13"))
    # eq:Deff: Dbar = (det D)^(1/3), independent of the split (B13); three digits, as B13 holds
    det = np.cbrt(np.linalg.det(result["tensor"][:, :, :n]))
    ratio = det / result["mean"][:, None, :n]
    report.add(cmp.Check("B13 (det D)^(1/3) = Dbar, every species, orientation and temperature", "3 digits",
                         bool(np.all(np.abs(ratio - 1.0) <= 5e-4)), f"max |ratio - 1| = {np.max(np.abs(ratio - 1)):.3g}",
                         "<= 5e-4", "eq:Deff, B13"))

    # --- V2: the transport, against AIMMS's bundle
    cmp.v2_pointwise(report, "diffusion tensors (4 species x 3 orientations x 50 T)", result["tensor"][:, :, :n],
                     A["tensors_m2_s"], A["one_ulp_change_tensors"], "eq:Dtensor, eq:Dten")
    cmp.v2_pointwise(report, "mean diffusivities", result["mean"][:, :n], A["mean_diffusivity_m2_s"],
                     A["one_ulp_change_mean_diffusivity"], "eq:Deff")
    cmp.v2_pointwise(report, "anisotropies", result["anisotropy"][:, :n], A["anisotropy"],
                     A["one_ulp_change_anisotropy"], "eq:pm, eq:pinned-pm")
    cmp.v2_pointwise(report, "thermal vacancy fraction", result["vacancy_fraction"][:n], A["vacancy_concentration"],
                     A["one_ulp_change_vacancy_concentration"], "tab:S-mobile")
    cmp.v2_pointwise(report, "coexistence window x_a / x_c", result["window_ratio"][:, :n],
                     A["window_threshold_ratio"], A["one_ulp_change_window_threshold_ratio"], "eq:window, B14")
    cmp.v2_exact(report, "coexistence window open (exact; B14)", result["window_open"][:, :n], A["window_open"],
                 "eq:window, B14")
    report.manifest = manifest
    return report


VALIDATIONS = {1: validate_pr01}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--pr", type=int, required=True)
    parser.add_argument("--level", choices=("quick", "full"), default="quick")
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--references", type=Path, default=ROOT / "tests" / "srcd" / "reference")
    parser.add_argument("--out", type=Path, default=Path.cwd() / "validation")
    arguments = parser.parse_args()
    if arguments.pr not in VALIDATIONS:
        raise SystemExit(f"no validation is written for PR {arguments.pr}")
    case = yaml.safe_load((HERE / "cases" / f"pr{arguments.pr:02d}.yaml").read_text(encoding="utf-8"))
    report = VALIDATIONS[arguments.pr](case, arguments.build, arguments.references, arguments.out)

    run = json.loads((arguments.out / "run" / "record.json").read_text(encoding="utf-8"))
    header = [f"# SRCD PR {arguments.pr} validation: {case['title']}", "",
              f"- MoDELib commit: `{run['modelib']['commit']}`{' (dirty)' if run['modelib']['dirty'] else ''}",
              f"- AIMMS reference: commit `{report.manifest['aimms_commit']}`, bundle `{case['bundle']}`",
              f"- Manuscript: Overleaf commit `{case['manuscript_commit']}`",
              f"- Level: {arguments.level}; machine: {run['machine']['system']} {run['machine']['machine']}; "
              f"wall time {run['wall_time_s']:.2f} s"]
    (arguments.out / "validation_report.md").write_text(cmp.markdown(report, header), encoding="utf-8", newline="\n")
    (arguments.out / "validation_report.json").write_text(
        json.dumps({"pr": arguments.pr, "passed": report.passed, "run": run,
                    "checks": [c.as_dict() for c in report.checks]}, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"PR {arguments.pr}: {'PASS' if report.passed else 'FAIL'} "
          f"({len(report.failed)} failed of {len(report.checks)}); report in {arguments.out}")
    for check in report.failed:
        print(f"  FAIL {check.name}: {check.measured} (expected {check.expected})")
    return 0 if report.passed else 1


if __name__ == "__main__":
    sys.exit(main())
