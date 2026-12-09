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


def parse_state_layout(path: Path) -> dict:
    layout = {"entries": [], "blocks": {}}
    for line in path.read_text(encoding="utf-8").splitlines():
        words = line.split()
        if words[0] == "entry":
            layout["entries"].append((int(words[1]), words[2], int(words[3]), int(words[4]), int(words[5])))
        elif words[0] == "block":
            layout["blocks"][words[1]] = (int(words[2]), int(words[3]))
        else:
            layout[words[0]] = int(words[1])
    return layout


def aimms_amount_name(symbol: str, templates: dict) -> str:
    """The declaration's symbol written in AIMMS's name by the case file's table (``q_capture[a1,v]`` ->
    ``q_capture_a1_v``); a symbol the table does not name is an error."""
    name, _, rest = symbol.partition("[")
    if name not in templates:
        raise KeyError(f"the case file names no AIMMS amount for {name!r}")
    arguments = rest.rstrip("]").split(",") if rest else []
    return templates[name].format(*arguments)


def declared_column(edge, templates: dict) -> dict:
    """{(entry, AIMMS amount): coefficient} of an edge's full column, the ledger included."""
    column = {}
    for entry, amount in edge.column().items():
        for symbol, coefficient in amount.terms:
            key = (entry, aimms_amount_name(symbol, templates))
            column[key] = column.get(key, 0) + coefficient
    return {k: v for k, v in column.items() if v}


def aimms_column(edge: dict) -> dict:
    column = {}
    for entry, amount, coefficient in edge["deposits"]:
        column[(entry, amount)] = column.get((entry, amount), 0) + coefficient
    return {k: v for k, v in column.items() if v}


def validate_pr02(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    import re
    from collections import Counter

    from network import declaration as dec
    from network import walker_example as walker

    report = cmp.Report(pr=2)
    manifest, A, values = load_bundle(references / case["bundle"])
    out.mkdir(parents=True, exist_ok=True)
    layout_file = out / "state_layout.txt"
    run_case([build / case["executable"], layout_file], out / "run",
             {"bundle_manifest": references / case["bundle"] / "manifest.json"})
    layout = parse_state_layout(layout_file)
    edges = dec.declare()
    entries = dec.state_entries()

    # --- V1: tab:S-state's counts, and the C++ state equal to the declaration
    v1 = case["v1"]
    blocks = dec.state_blocks()
    report.add(cmp.Check("state entries and unknowns", "V1: exact", len(entries) == v1["state_size"] and
                         dec.UNKNOWN_COUNT == v1["unknowns"] == blocks["network"][1],
                         f"{len(entries)} entries, {dec.UNKNOWN_COUNT} unknowns (first {blocks['network'][1]})",
                         f"{v1['state_size']}, {v1['unknowns']}", "tab:S-state, eq:Neq"))
    sizes = {name: last - first for name, (first, last) in blocks.items()}
    report.add(cmp.Check("block sizes", "V1: exact", sizes == v1["blocks"], repr(sizes), repr(v1["blocks"]),
                         "tab:S-state"))
    host, ledger = dec.host_weights(), dec.ledger_weights()
    cpp = [(k, name, h, lv, li) for k, name, h, lv, li in layout["entries"]]
    python = [(k, name, host[name], ledger["v"][name], ledger["i"][name]) for k, name in enumerate(entries)]
    report.add(cmp.Check("SRCDState.h equal to the declaration (names, order, weights)", "exact",
                         cpp == python and layout["size"] == len(entries) and layout["unknowns"] == dec.UNKNOWN_COUNT,
                         f"{sum(a != b for a, b in zip(cpp, python))} of {len(python)} entries differ",
                         "0 differ", "tab:S-state, eq:walker, eq:inventories"))
    report.add(cmp.Check("SRCDState.h blocks", "exact", layout["blocks"] == blocks, repr(layout["blocks"]),
                         repr(blocks), "tab:S-state"))

    # --- V1: the conservation law (B03) and the ledger rule on every edge
    internal = [e for e in edges if e.role == "internal"]
    report.add(cmp.Check("u^T nu_e = 0 on every internal edge", "exact", not dec.check_internal_conservation(edges),
                         f"{len(dec.check_internal_conservation(edges))} of {len(internal)} internal edges violate",
                         "0", "eq:walker, B03"))
    open_books = [e.label for e in edges if any(dec.ledger_balance(e).values())]
    report.add(cmp.Check("every edge closes both inventories", "exact", not open_books,
                         f"{len(open_books)} of {len(edges)} edges leave a ledger row open", "0",
                         "eq:inventories, sec:ledger", ", ".join(open_books)))
    report.add(cmp.Check("walker example: the rows of eq:walker", "V1: exact", walker.rows() == walker.PRINTED_ROWS,
                         repr(walker.rows()), repr(walker.PRINTED_ROWS), "eq:walker-example-rates"))
    report.add(cmp.Check("walker example: u^T nu_e of e1 to e3", "V1: exact",
                         all(b == 0 for b in walker.internal_balances().values()), repr(walker.internal_balances()),
                         "all 0", "eq:walker-example-rates"))
    report.add(cmp.Check("walker example: d/dt u^T c", "V1: exact",
                         walker.content_rate() == walker.PRINTED_CONTENT_RATE, repr(walker.content_rate()),
                         repr(walker.PRINTED_CONTENT_RATE), "eq:walker-example-rates"))

    # --- V2: the state and the weights against AIMMS's structure file
    state = values["state"]
    report.add(cmp.Check("state entries and blocks equal to AIMMS's", "V2: exact",
                         state["entries"] == entries and state["unknown_count"] == dec.UNKNOWN_COUNT
                         and {k: tuple(v) for k, v in state["blocks"].items()} == blocks,
                         f"{sum(a != b for a, b in zip(state['entries'], entries))} entries differ",
                         "0", "tab:S-state"))
    cmp.v2_exact(report, "host weights u equal to AIMMS's", [host[e] for e in entries], values["weights"]["host"],
                 "eq:walker")
    for x in ("v", "i"):
        cmp.v2_exact(report, f"ledger row {x} equal to AIMMS's", [ledger[x][e] for e in entries],
                     values["weights"]["ledger"][x], "eq:inventories")

    # --- V2: the stoichiometric matrix, edge by edge
    templates = case["amount_names"]
    ours = {e.label: e for e in edges}
    theirs = {e["label"]: e for e in values["edges"]}
    common = sorted(set(ours) & set(theirs))
    differing = []
    for label in common:
        e, a = ours[label], theirs[label]
        same = (Counter(e.tail) == Counter(a["tail"]) and Counter(e.head) == Counter(a["head"])
                and e.role == a["role"] and e.process == a["process"]
                and declared_column(e, templates) == aimms_column(a))
        if not same:
            differing.append(label)
    report.add(cmp.Check("common edges: tail, head, role and every deposit equal to AIMMS's", "V2: exact",
                         not differing, f"{len(differing)} of {len(common)} differ", "0", "tab:reduced-walk",
                         ", ".join(differing)))
    entry_count = sum(len(aimms_column(theirs[label])) for label in common)
    report.add(cmp.Check("stoichiometric entries compared", "count", entry_count > 0,
                         f"{entry_count} nonzero entries on {len(common)} edges", "", "eq:nu"))

    # --- findings: the edges that differ must be exactly the recorded ones
    findings = case["findings"]
    aimms_only = sorted(set(theirs) - set(ours))
    explained = []
    for item in findings["aimms_only"]:
        matched = [label for label in aimms_only if re.search(item["pattern"], label)]
        explained += matched
        report.add(cmp.Check(f"finding: AIMMS-only edges {item['pattern']}", "finding (count recorded)",
                             len(matched) == item["count"], f"{len(matched)} edges", str(item["count"]),
                             "tab:rag-processes", item["finding"]))
    unexplained = sorted(set(aimms_only) - set(explained))
    report.add(cmp.Check("AIMMS's edges the declaration lacks, beyond the findings", "exact", not unexplained,
                         f"{len(unexplained)}", "0", "tab:reduced-walk", ", ".join(unexplained)))
    declared_only = sorted(set(ours) - set(theirs))
    report.add(cmp.Check("declared edges AIMMS lacks", "exact", not declared_only, f"{len(declared_only)}", "0",
                         "tab:reduced-walk", ", ".join(declared_only)))
    outside = sorted(e.label for e in edges if e.outside_tables)
    recorded = sorted(item["label"] for item in findings["outside_tables"])
    report.add(cmp.Check("declared edges the tables do not give", "finding (labels recorded)", outside == recorded,
                         ", ".join(outside), ", ".join(recorded), "tab:reduced-walk",
                         " ".join(item["finding"] for item in findings["outside_tables"])))
    for item in findings["readings"]:
        if "literal_violations" in item:
            literal = dec.check_internal_conservation(dec.declare(p7_literal=True))
            report.add(cmp.Check(f"finding: the literal reading of {item['edge_pattern']}", "finding (count recorded)",
                                 len(literal) == item["literal_violations"],
                                 f"{len(literal)} internal edges violate u^T nu_e = 0",
                                 str(item["literal_violations"]), "tab:reduced-walk, B03", item["finding"]))
        else:
            cmp.not_evaluated(report, f"finding: {item.get('edge_pattern', 'ledger')}", "tab:reduced-walk",
                              item["finding"])

    counts = dec.counts_by_process(edges)
    aimms_counts = Counter(e["process"] for e in values["edges"])
    report.add(cmp.Check("edges by process class", "record", True,
                         "; ".join(f"{p} {counts.get(p, 0)}/{aimms_counts.get(p, 0)}" for p in aimms_counts),
                         "declared/AIMMS", "tab:rag-processes"))
    report.manifest = manifest
    return report


VALIDATIONS = {1: validate_pr01, 2: validate_pr02}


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
