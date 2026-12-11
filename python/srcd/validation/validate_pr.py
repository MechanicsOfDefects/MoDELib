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
import inspect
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


def parse_answers(path: Path, requests: list[tuple]) -> list[list[float]]:
    import closure_requests as cr
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) != len(requests):
        raise RuntimeError(f"{len(lines)} answers to {len(requests)} requests")
    out = []
    for line, request in zip(lines, requests):
        numbers = [float(x) for x in line.split()]
        if len(numbers) != cr.outputs(request[0]):
            raise RuntimeError(f"{request[0]} answered {len(numbers)} numbers")
        out.append(numbers)
    return out


def b05_states(spec: dict) -> list[tuple[float, float, float, float, float]]:
    """(n, c, q, m_bar, Delta) of B05's grid."""
    out = []
    for n in spec["densities"]:
        for mean in spec["mean_sizes"]:
            for width in spec["widths"]:
                c = n * mean
                out.append((n, c, width * c * c / n, float(mean), float(width)))
    return out


def derivative_requests(spec: dict) -> list[tuple]:
    """The dual requests whose derivatives are held to central differences, and the activation's edge states."""
    out = []
    for mean in spec["mean_sizes"]:
        for width in spec["widths"]:
            n = 1e-6
            c = n * mean
            q = width * c * c / n
            out += [("fmomd", n, c, q, 0.5), ("fmomd", n, c, q, 1.5), ("densd", n, c, q, 0.7 * mean, 0.05)]
            for eps in (0.0, 0.05):
                for f in (0.5, 2.0):
                    for j in (0.0, 1.0, 2.0):
                        out.append(("gated", n, c, q, f * mean, j, 1.0, eps))
            out.append(("sinkd", "sfp", n, c, q, 4.57e-10, 2.33e-29, 0.315, 0.367))
            out.append(("sinkd", "a1", n, c, q, 1.51e-10, 2.33e-29, 0.315, 0.367))
    for n, c, q in ((5e-19, 1e-17, 3e-16), (1e-6, 1.05e-6, 1.3e-6), (7e-19, 1.03 * 7e-19, 1.2 * 7e-19)):
        out.append(("actd", n, c, q, 1e-18, 0.1))
    return out


def value_request(request: tuple) -> tuple:
    """The request of the value whose derivatives a dual request gives."""
    return ({"fmomd": "fmom", "densd": "dens", "gated": "gate", "actd": "act", "sinkd": "sink"}[request[0]],
            *request[1:])


def validate_pr03(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    import capacitance_bem as bem
    import closure_quadrature as quad
    import closure_requests as cr

    report = cmp.Report(pr=3)
    manifest, A, values = load_bundle(references / case["bundle"])
    inputs = values["inputs"]
    compared = cr.requests(inputs)
    lines = [cr.line(r) for r in compared]
    report.add(cmp.Check("requests equal to the bundle's", "exact (SHA-256 of the request lines)",
                         cr.digest(lines) == values["requests_sha256"] and len(compared) == values["requests"],
                         f"{len(compared)} requests", f"{values['requests']}", "", ""))

    # --- every other request: the nature bias, B05, the derivatives, V1
    nature = cr.nature_requests(inputs)
    b05 = b05_states(case["b05"])
    b05_requests = []
    for n, c, q, mean, width in b05:
        b05_requests += [("fmom", n, c, q, float(a)) for a in case["b05"]["exponents"]]
        b05_requests += [("gate", n, c, q, r * mean, float(j), 1.0, 0.0)
                         for r in case["b05"]["threshold_ratios"] for j in (0, 1, 2)]
    duals = derivative_requests(case["derivatives"])
    h = case["derivatives"]["relative_step"]
    differences = []
    for request in duals:
        for i in range(3):
            for k in (-2, -1, 1, 2):
                moved = list(value_request(request))
                position = i + (2 if request[0] == "sinkd" else 1)
                moved[position] = moved[position] * (1.0 + k * h)
                differences.append(tuple(moved))
    v1 = case["v1"]
    extra = [("shape", v1["shape_axial_ratio"]),
             ("sigma", "sfp", 1.0, 1.0, 1.0, inputs["c_sfp"], inputs["c_sfbp"]),
             ("sigma", "sfbp", 1.0, 1.0, 1.0, inputs["c_sfp"], inputs["c_sfbp"]),
             ("params", 1e-6, 1e-4, 1e-2, 0.05), ("params", 1e-6, 1e-4, 0.999e-2, 0.0),
             ("step", 0.5), ("act", 1e-6, 1e-6, 1e-6, 1e-18, 0.1), ("act", 1e-6, 1.1e-6, 1.3e-6, 1e-18, 0.1),
             ("act", 1e-18, 1.1e-18, 1.3e-18, 1e-18, 0.1)]
    every = compared + nature + b05_requests + duals + differences + extra
    out.mkdir(parents=True, exist_ok=True)
    request_file, answer_file = out / "requests.txt", out / "answers.txt"
    request_file.write_text("\n".join(cr.line(r) for r in every) + "\n", encoding="utf-8", newline="\n")
    run_case([build / case["executable"], request_file, answer_file], out / "run",
             {"requests": request_file, "bundle_manifest": references / case["bundle"] / "manifest.json"})
    answers = parse_answers(answer_file, every)
    position = 0

    def take(count: int) -> list[list[float]]:
        nonlocal position
        position += count
        return answers[position - count:position]

    # --- V2: every compared request against AIMMS's module, by op
    ours = take(len(compared))
    flat = np.array([x for a in ours for x in a])
    aimms, change = A["results"], A["one_ulp_change"]
    ops = np.array([r[0] for r in compared for _ in range(cr.outputs(r[0]))])
    exact_equal = int(np.sum(flat == aimms))
    for op in dict.fromkeys(r[0] for r in compared):
        mask = ops == op
        if op == "charsign":
            cmp.v2_exact(report, f"{op} vs AIMMS", flat[mask], aimms[mask], "eq:growth")
        else:
            cmp.v2_pointwise(report, f"{op} vs AIMMS", flat[mask], aimms[mask], change[mask], OP_LABELS.get(op, ""))
    report.add(cmp.Check("values equal to AIMMS's bit for bit", "record", True,
                         f"{exact_equal} of {flat.size}", "", ""))

    # --- the nature bias (eq:nature-bias): beta = 1 is the capture efficiency; beta_IV multiplies or divides it
    natural = take(len(nature))
    beta = inputs["nature_asymmetry"]
    caps = {(r[1], r[2]): a[0] for r, a in zip(compared, ours) if r[0] == "cap" and r[7] == 1.0}
    wrong = []
    for r, a in zip(nature, natural):
        z = caps[(r[1], r[2])]
        k, m, b = r[1], r[2], r[8]
        prismatic = k in ("a1", "a2", "a3", "a1v", "a2v", "a3v")
        if b == 1.0 or not prismatic:
            expected = z
        elif k in ("a1", "a2", "a3"):
            expected = z * b if m != "v" else z
        else:
            expected = z / b if m == "v" else z
        if a[0] != expected:
            wrong.append(f"{k},{m},beta={b}")
    report.add(cmp.Check("nature bias on the capture efficiencies", "exact (Z beta, Z / beta, or Z)", not wrong,
                         f"{len(wrong)} of {len(nature)} differ", "0", "eq:nature-bias", ", ".join(wrong[:8])))
    by = {(r[1], r[2], r[8]): a[0] for r, a in zip(nature, natural)}
    cross = (by["a1", "i", beta] / by["a1v", "i", beta]) * (by["a1v", "v", beta] / by["a1", "v", beta])
    report.add(cmp.Check("cross ratio X_iI X_vV / (X_iV X_vI) = chi with beta_IV", "rel 1e-14",
                         abs(cross / inputs["chi"] - 1.0) <= 1e-14, repr(cross), repr(inputs["chi"]),
                         "eq:chi, eq:nature-bias"))
    preference = (by["a1", "i", beta] / by["a1v", "i", beta]) * (by["a1", "v", beta] / by["a1v", "v", beta])
    report.add(cmp.Check("beta_IV^2 = X_iI X_vI / (X_iV X_vV)", "rel 1e-14",
                         abs(preference / beta ** 2 - 1.0) <= 1e-14, repr(preference), repr(beta ** 2),
                         "eq:nature-bias"))

    # --- B05: the closed forms against quadrature
    closed = take(len(b05_requests))
    worst_moment, worst_gate, index = 0.0, 0.0, 0
    for n, c, q, mean, width in b05:
        for a in case["b05"]["exponents"]:
            exact = quad.fractional_moment(mean, width, float(a))
            worst_moment = max(worst_moment, abs(closed[index][0] / exact - 1.0))
            index += 1
        for r in case["b05"]["threshold_ratios"]:
            for j in (0, 1, 2):
                worst_gate = max(worst_gate, abs(closed[index][0] - quad.gate_above(mean, width, r * mean, j)))
                index += 1
    report.add(cmp.Check("fractional moments against quadrature", f"rel {case['b05']['moment_tolerance']:g}",
                         worst_moment <= case["b05"]["moment_tolerance"], f"worst {worst_moment:.3g} over "
                         f"{len(b05) * len(case['b05']['exponents'])}", "", "eq:frac-moments, B05"))
    report.add(cmp.Check("gates against quadrature", f"abs {case['b05']['gate_tolerance']:g}",
                         worst_gate <= case["b05"]["gate_tolerance"], f"worst {worst_gate:.3g} over "
                         f"{len(b05) * len(case['b05']['threshold_ratios']) * 3}", "", "eq:gate, B05"))

    # --- the dual derivatives against fourth-order central differences
    dual_answers = take(len(duals))
    stencil = take(len(differences))
    worst, worst_at, index = 0.0, "", 0
    for request, answer in zip(duals, dual_answers):
        value = answer[0]
        offset = 2 if request[0] == "sinkd" else 1
        for i in range(3):
            fm2, fm1, fp1, fp2 = (stencil[index + k][0] for k in range(4))
            index += 4
            x = request[offset + i]
            step = h * x
            numeric = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * step)
            if value == 0.0:
                continue
            error = abs(x * (answer[1 + i] - numeric) / value)      # the error of d ln f / d ln x
            if error > worst:
                worst, worst_at = error, f"{request[0]} {request[1:5]} d/d{'ncq'[i]}"
    report.add(cmp.Check("dual derivatives against central differences", f"logarithmic error <= "
                         f"{case['derivatives']['tolerance']:g}", worst <= case["derivatives"]["tolerance"],
                         f"worst {worst:.3g} ({worst_at})", "", "eq:frac-moments, eq:gate, eq:sinkdensity, "
                         "eq:smooth-activation"))

    # --- V1: the pyramid's shape, the sinks of one pyramid and bipyramid, the smooth closure's edges
    shape, sink_sfp, sink_sfbp, smooth, clamped, half, low, high, number_edge = (a for a in take(len(extra)))
    v1_ = case["v1"]
    import math as _m
    cmp.v1_printed(report, "phi (degrees)", _m.degrees(_m.atan(shape[0])), v1_["phi_degrees"]["printed"],
                   v1_["phi_degrees"]["label"], f"c/a = {v1_['shape_axial_ratio']}")
    cmp.v1_printed(report, "s_tilde", shape[2], v1_["s_tilde"]["printed"], v1_["s_tilde"]["label"])
    cmp.v1_printed(report, "l_tilde", shape[3], v1_["l_tilde"]["printed"], v1_["l_tilde"]["label"])
    cmp.v1_printed(report, "4 pi C_sfp (sink of one pyramid per lambda sqrt(m))", sink_sfp[0],
                   v1_["sink_sfp"]["printed"], v1_["sink_sfp"]["label"])
    cmp.v1_printed(report, "4 pi C_sfbp (sink of one bipyramid per a sqrt(m))", sink_sfbp[0],
                   v1_["sink_sfbp"]["printed"], v1_["sink_sfbp"]["label"])
    report.add(cmp.Check("smooth width at Delta = 1 equals eps", "rel 1e-15", abs(smooth[3] / 0.05 - 1.0) <= 1e-15,
                         repr(smooth[3]), "0.05", "eq:smooth-width"))
    report.add(cmp.Check("clamp at Delta < 1 with eps = 0", "exact", clamped[1] == 1.0 and clamped[3] == 0.0,
                         f"Delta {clamped[1]!r}, s^2 {clamped[3]!r}", "1, 0", "eq:lognormal"))
    report.add(cmp.Check("activation: h(1/2) = 1/2, 0 at m_bar = 1, 1 at n >= n_on and m_bar >= 1 + delta",
                         "exact", half[0] == 0.5 and low[0] == 0.0 and high[0] == 1.0 and number_edge[0] == 1.0,
                         f"{half[0]!r}, {low[0]!r}, {high[0]!r}, {number_edge[0]!r}", "0.5, 0, 1, 1",
                         "eq:smooth-activation"))

    # --- identities on the compared lattice (eq:frac-moments, eq:gate)
    worst_c, worst_q, worst_sum, ordered = 0.0, 0.0, 0.0, True
    gates = {}
    for r, a in zip(compared, ours):
        if r[0] == "fmom" and r[1] > 0.0 and r[2] > 0.0:
            n, c, q = r[1:4]
            if r[4] == 1.0:
                worst_c = max(worst_c, abs(a[0] / (c / n) - 1.0))
            if r[4] == 2.0 and q * n > c * c * (1.0 + 1e-6):
                worst_q = max(worst_q, abs(a[0] / (q / n) - 1.0))
        if r[0] == "gate":
            gates[r[1:5] + r[6:8] + (r[5],)] = a[0]
    for key, above in gates.items():
        if key[4] == 1.0:
            below = gates[key[:4] + (0.0, key[5], key[6])]
            worst_sum = max(worst_sum, abs(above + below - 1.0))
            if key[6] == 2.0:
                lower = gates[key[:4] + (1.0, key[5], 1.0)]
                lowest = gates[key[:4] + (1.0, key[5], 0.0)]
                ordered &= above >= lower - 1e-15 and lower >= lowest - 1e-15
    report.add(cmp.Check("<n^1> = c / n", "rel 4e-16", worst_c <= 4e-16, f"worst {worst_c:.3g}", "",
                         "eq:frac-moments"))
    report.add(cmp.Check("<n^2> = q / n (Delta > 1)", "rel 1e-12", worst_q <= 1e-12, f"worst {worst_q:.3g}", "",
                         "eq:frac-moments"))
    report.add(cmp.Check("Theta above + Theta below = 1", "abs 4e-16", worst_sum <= 4e-16, f"worst {worst_sum:.3g}",
                         "", "eq:gate"))
    report.add(cmp.Check("Theta^(2) >= Theta^(1) >= Theta^(0)", "exact", ordered, "holds" if ordered else "fails",
                         "holds", "eq:gate"))

    # --- B07: the capacitances by the manuscript's boundary-element script
    c_over_a = inputs["lattice_c"] / inputs["lattice_a"]
    faces = {"cube": bem.cube_faces(), "tetrahedron": bem.tetra_faces(), "sfp": bem.pyramid_faces(c_over_a),
             "sfbp": bem.pyramid_faces(c_over_a, double=True)}
    record = values["capacitances_bem"]
    computed = {}
    for shape_name, ns in case["b07"]["refinements"].items():
        cs = [bem.capacitance(bem.mesh(faces[shape_name], n)) for n in ns]
        slope, extrapolated = np.polyfit(1.0 / np.array(ns[-3:], float), np.array(cs[-3:]), 1)
        computed[shape_name] = (cs, float(extrapolated))
        recorded = record["shapes"][shape_name]
        worst_record = max(abs(a / b - 1.0) for a, b in zip(recorded["capacitance"] + [recorded["extrapolated"]],
                                                              cs + [float(extrapolated)]))
        report.add(cmp.Check(f"B07 {shape_name} against AIMMS's record", f"rel {case['b07']['record_tolerance']:g}",
                             tuple(recorded["refinements"]) == tuple(ns)
                             and worst_record <= case["b07"]["record_tolerance"],
                             f"worst {worst_record:.3g}; extrapolated {float(extrapolated)!r}",
                             repr(recorded["extrapolated"]), "eq:Csfbp, B07"))
        report.add(cmp.Check(f"B07 {shape_name} increases with refinement", "exact",
                             all(b > a for a, b in zip(cs, cs[1:])) and extrapolated > cs[-1],
                             ", ".join(f"{x:.6f}" for x in cs), "increasing", "B07"))
    cmp.v1_printed(report, "C_sfp", computed["sfp"][1], v1_["c_sfp"]["printed"], v1_["c_sfp"]["label"],
                   f"computed at the parameter file's c/a = {c_over_a!r}")
    cmp.v1_printed(report, "C_sfbp", computed["sfbp"][1], v1_["c_sfbp"]["printed"], v1_["c_sfbp"]["label"],
                   f"computed at the parameter file's c/a = {c_over_a!r}")
    cmp.v1_relative(report, "cube (B07, three digits)", computed["cube"][1], float(case["b07"]["cube"]), 3, "B07")
    cube_read = computed["cube"][1] / v1_["cube_read_2004"] - 1.0
    report.add(cmp.Check("cube against Read (2004)", f"rel {v1_['read_tolerance']:g} (the manuscript's 0.1 %)",
                         abs(cube_read) <= v1_["read_tolerance"], f"{cube_read:.3g}", repr(v1_["cube_read_2004"]),
                         "eq:Csfbp", "Read's cube as the manuscript's script quotes it"))
    cmp.v1_relative(report, "tetrahedron (B07, three digits)", computed["tetrahedron"][1],
                    float(case["b07"]["tetrahedron"]), 3, "B07")
    cmp.not_evaluated(report, "tetrahedron against Read (2004)", "eq:Csfbp",
                      "the manuscript cites Read (2004) for the tetrahedron but prints no value, nor does its script")
    file_values = {}
    for raw in (ROOT / case["parameter_file"]).read_text(encoding="utf-8").splitlines():
        if "=" in raw and raw.strip().endswith(";"):
            key, value = raw.split("=", 1)
            file_values[key.strip()] = value.strip().rstrip(";")
    for key in ("c_sfp", "c_sfbp"):
        cmp.v1_printed(report, f"parameter file {key}", float(file_values[key]), v1_[key]["printed"],
                       v1_[key]["label"], "the parameter file carries the printed digits")

    # --- findings
    for finding in case["findings"]:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    report.manifest = manifest
    return report


#: The labels of the requests' functions, for the report.
OP_LABELS = {"params": "eq:lognormal, eq:smooth-width", "fmom": "eq:frac-moments", "fmomd": "eq:frac-moments",
             "wratio": "eq:S-LN-gen", "wpow": "eq:S-LN", "perim": "eq:Delta18", "dens": "eq:lognormal-shape",
             "densd": "eq:lognormal-shape", "gate": "eq:gate", "gated": "eq:gate", "step": "eq:smooth-activation",
             "act": "eq:smooth-activation", "actd": "eq:smooth-activation", "len": "eq:radius", "size": "eq:radius",
             "loopr": "eq:radius", "loopc": "eq:radius", "pyrc": "eq:Rsfp", "bipc": "eq:Rsfbp", "gb": "eq:gate-removal",
             "shape": "eq:sfp-shape", "fault": "eq:fbasal", "faultpd": "eq:fbasal", "edges": "eq:Esfp, eq:Lbasal",
             "total": "eq:Esfp, eq:Lbasal", "aniso": "eq:pm", "orient": "eq:Zsk", "charf": "eq:chi",
             "bias": "eq:Zsk", "cap": "eq:Zsk", "netsink": "eq:KL", "capedge": "eq:Csfbp",
             "sigma": "eq:emission, eq:S-Jmin", "sink": "eq:sinkdensity", "sinkd": "eq:sinkdensity"}


def read_parameter_file(path: Path) -> dict:
    """The ``name=value;`` entries of a parameter file, as numbers where they are numbers."""
    values = {}
    for raw in path.read_text(encoding="utf-8").splitlines():
        if "=" in raw and raw.strip().endswith(";") and not raw.lstrip().startswith("#"):
            key, value = raw.split("=", 1)
            value = value.strip().rstrip(";")
            try:
                values[key.strip()] = float(value)
            except ValueError:
                values[key.strip()] = value
    return values


def independent_emission_rate(f: dict, state: str, n: float, kappa: float, z: float, d: float, kt: float) -> float:
    """alpha_k(n) of eq:emission with E^b of eq:S-Eb and eq:eps-sfp (the bipyramid by the same steps from eq:Lbasal),
    written here again from the manuscript, for B10's quadrature (not the C++ under test)."""
    a, k_bar, s_t, l_t = f["lattice_a"], f["line_energy_prefactor"], f["s_tilde"], f["l_tilde"]
    lam = f[f"lambda_{state}"]
    length = lam * math.sqrt(n)
    if state == "sfp":
        fault = a * a * (math.sqrt(3.0) / 2.0 * f["fault_energy_cf"] + 3.0 * s_t * f["gamma_pi"])
        parts = ((f["b_b"], 1.0), (f["b_pi"], l_t))
        capacitance = f["c_sfp"]
    else:
        fault = 3.0 * s_t * a * a * f["gamma_pi"]
        parts = ((f["b_e"], 1.0), (f["b_pi"], 2.0 * l_t))
        capacitance = f["c_sfbp"]
    line = kappa * 3.0 * lam / (8.0 * math.pi * math.sqrt(n)) * sum(
        w * k_bar * b * b * (1.0 + math.log(length / b)) for b, w in parts)
    binding = f["e_f_v"] - (fault + line) / 1.602176634e-19
    return 4.0 * math.pi * capacitance * length / f["omega"] * z * d * math.exp(-binding / kt)


def validate_pr04(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    import subprocess
    import basal_requests as br

    report = cmp.Report(pr=4)
    manifest, A, values = load_bundle(references / case["bundle"])
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    compared = br.requests(values["family_zd"], values["file_kappa_p"])
    report.add(cmp.Check("requests equal to the bundle's", "exact (SHA-256 of the request lines)",
                         br.digest([br.line(r) for r in compared]) == values["requests_sha256"]
                         and len(compared) == values["requests"], f"{len(compared)} requests", f"{values['requests']}",
                         "", ""))
    report.add(cmp.Check("the file's kappa_p is the record's", "exact", f["kappa_p"] == values["file_kappa_p"],
                         repr(f["kappa_p"]), repr(values["file_kappa_p"]), "tab:S-params-fid"))

    kappa0 = case["reference_kappa_p"]
    v1, novc = case["v1"], case["novc"]
    T = novc["temperature"]
    z1, d1 = novc["capture_efficiency"], novc["vacancy_diffusivity"]
    zd573 = values["family_zd"][repr(573.0)]
    # --- the requests beyond V2
    extra = [("gates", kappa0, 1e6), ("kappafor", 1000.0, 0.2, 0.9), ("kappafor", 200.0, 0.2, 0.9),
             ("gates", float(v1["kappa_for_m_col_1000"]["printed"]), 1e6), ("kappaflip", "bcol", 0.55, 0.60),
             ("energy", "sfp", 10.0, kappa0), ("crossing", "sfp", v1["surface_energy"], 10.0, 1e5, kappa0),
             ("crossing", "sfbp", v1["surface_energy"], 10.0, 1e5, kappa0)]
    extra += [("nugate", t, e) for t in (450.0, 573.0, 750.0) for e in v1["kink_pair_energies"]]
    for row in novc["rows"]:
        m = float(row["m"])
        extra += [("energy", "sfp", m, kappa0), ("emitk", "sfp", m, T, z1, d1, kappa0),
                  ("cavity", m, v1["surface_energy"], T, z1, d1)]
    for row in novc["critical"]:
        extra += [("critical", "cav", row["cv"], T, kappa0, v1["surface_energy"]),
                  ("critical", "sfp", row["cv"], T, kappa0, v1["surface_energy"])]
    rules = [("rule", n) for n in case["b10"]["nodes"]]
    b10 = []
    for state in ("sfp", "sfbp"):
        z, d = zd573[state]
        for width in case["b10"]["widths"] + case["b10"]["recorded_widths"]:
            for mean in case["b10"]["mean_sizes"]:
                n = 1e-9
                c = n * mean
                b10 += [("family", state, n, c, width * c * c / n, z, d, 573.0, nodes) for nodes in case["b10"]["nodes"]]
    der, h = case["derivatives"], case["derivatives"]["relative_step"]
    duals, stencil = [], []
    for state in ("sfp", "sfbp", "cf", "cp"):
        for m in der["sizes"]:
            duals.append(("energyd", state, float(m), -1.0))
            stencil += [("energy", state, float(m) * (1.0 + k * h), -1.0) for k in (-2, -1, 1, 2)]
    for state in ("sfp", "sfbp"):
        z, d = zd573[state]
        for mean in der["mean_sizes"]:
            for width in der["widths"]:
                n = 1e-9
                c = n * mean
                q = width * c * c / n
                duals.append(("familyd", state, n, c, q, z, d, 573.0, 16))
                for i in range(3):
                    for k in (-2, -1, 1, 2):
                        moved = [n, c, q]
                        moved[i] *= 1.0 + k * h
                        stencil.append(("family", state, *moved, z, d, 573.0, 16))
    identities = [("split", 1e-3, 0.0), ("split", 1e-3, 0.05), ("split", 1e-3, 1.0)]
    identities += [("omegac", r) for r in (0.0, 1e-10, f["lattice_c"] / 2.0, 1e-9, 1e-8)]
    identities += [("coal", 1e-6, 1e-4, 1.5e-2, 3.0, 1.0 / 6.0), ("coal", 0.0, 0.0, 0.0, 3.0, 1.0 / 6.0)]
    every = compared + extra + rules + b10 + duals + stencil + identities
    out.mkdir(parents=True, exist_ok=True)
    request_file, answer_file = out / "requests.txt", out / "answers.txt"
    request_file.write_text("\n".join(br.line(r) for r in every) + "\n", encoding="utf-8", newline="\n")
    run_case([build / case["executable"], parameter_file, request_file, answer_file], out / "run",
             {"requests": request_file, "parameter_file": parameter_file,
              "bundle_manifest": references / case["bundle"] / "manifest.json"})
    lines = answer_file.read_text(encoding="utf-8").splitlines()
    if len(lines) != len(every):
        raise RuntimeError(f"{len(lines)} answers to {len(every)} requests")
    answers = [[float(x) for x in line.split()] for line in lines]
    position = 0

    def take(count: int) -> list[list[float]]:
        nonlocal position
        position += count
        return answers[position - count:position]

    # --- V2: every compared request against AIMMS's module
    ours = take(len(compared))
    for request, answer in zip(compared, ours):
        if len(answer) != br.outputs(request):
            raise RuntimeError(f"{request[0]} answered {len(answer)} numbers")
    flat = np.array([x for a in ours for x in a])
    aimms, change = A["results"], A["one_ulp_change"]
    ops = np.array([r[0] for r in compared for _ in range(br.outputs(r))])
    exact = np.zeros(flat.size, dtype=bool)             # the critical sizes and everything discrete: exactly
    index = 0
    for r in compared:
        count = br.outputs(r)
        if r[0] == "diag":
            exact[index:index + 24] = True              # gates, evaluations, flags, m_min, m_dis
        if r[0] == "gates":
            exact[index:index + count] = True
        index += count
    cmp.v2_exact(report, "critical sizes, their evaluation counts and flags, m_min, m_dis vs AIMMS", flat[exact],
                 aimms[exact], "eq:mstar, eq:mdis")
    for op in dict.fromkeys(r[0] for r in compared):
        mask = (ops == op) & ~exact
        if mask.any():
            cmp.v2_pointwise(report, f"{op} vs AIMMS", flat[mask], aimms[mask], change[mask], PR04_LABELS.get(op, ""))
    report.add(cmp.Check("values equal to AIMMS's bit for bit", "record", True,
                         f"{int(np.sum(flat == aimms))} of {flat.size}", "", ""))
    # PR 1's pending check: AIMMS's derived_by_the_kernels (the record) against MoDELib's at 573 K
    derived = json.loads((references / "pr01_derived_quantities" / "values.json").read_text(encoding="utf-8"))
    derived = derived["derived_by_the_kernels"]
    diag = next(a for r, a in zip(compared, ours) if r == ("diag", 573.0))
    families = br.FAMILIES
    mine = {"m_col_star": diag[0], "m_bcol_star": diag[4], "m_coal_star": diag[8],
            **{f"m_min {k}": diag[12 + i] for i, k in enumerate(families)},
            "m_dis sfp": diag[22], "m_dis sfbp": diag[23]}
    theirs = {"m_col_star": derived["m_col_star"], "m_bcol_star": derived["m_bcol_star"],
              "m_coal_star": derived["m_coal_star"], **{f"m_min {k}": derived["m_min"][k] for k in families},
              "m_dis sfp": derived["m_dis"]["sfp"], "m_dis sfbp": derived["m_dis"]["sfbp"]}
    differ = [k for k in mine if mine[k] != theirs[k]]
    report.add(cmp.Check("the run record's derived_by_the_kernels (PR 1, pending until PR 4)", "exact", not differ,
                         f"{len(differ)} of {len(mine)} differ; m*_col {mine['m_col_star']!r}", "0 differ",
                         "eq:mstar, eq:bin-def, eq:mdis", ", ".join(differ)))

    # --- V1
    (gates0, kappa_1000, kappa_200, gates_low, kappa_flip, energy10, crossing_sfp, crossing_sfbp) = take(8)
    nus = take(3 * len(v1["kink_pair_energies"]))
    rows = [take(3) for _ in novc["rows"]]
    critical = [take(2) for _ in novc["critical"]]
    expected = case.get("expected_failures", {})

    def printed(key: str, value: float, name: str, note: str = "", tag: str | None = None) -> None:
        check = cmp.v1_printed(report, name, value, v1[key]["printed"], v1[key]["label"], note)
        tag = tag or key
        if tag in expected:
            cmp.expect_failure(check, expected[tag])

    at = f"kappa_p = {kappa0}"
    printed("m_col_star", gates0[0], "m*_col at the reference kappa_p", at)
    printed("m_bcol_star", gates0[4], "m*_bcol at the reference kappa_p", at)
    report.add(cmp.Check("Delta E_coal < 0 at every size (gamma_b = 0.147 J/m^2): m*_coal at the floor", "exact",
                         gates0[11] == 1.0 and gates0[8] == f["m_min_vacancy"], f"{gates0[8]!r}, at_floor {gates0[11]!r}",
                         "the floor", "eq:mstar"))
    printed("m_dis_sfp", diag[22], "m_dis,sfp")
    printed("m_dis_sfbp", diag[23], "m_dis,sfbp")
    printed("f_sfp_mev", diag[24], "f_sfp (meV)")
    printed("f_sfbp_mev", diag[25], "f_sfbp (meV)")
    printed("f_cf_mev", diag[26], "f_cf (meV)")
    report.add(cmp.Check("f_cp", "exact", diag[27] == 0.0, repr(diag[27]), "0", "eq:Ebasal"))
    printed("barrier_reduction_ev", diag[31], "largest reduction of the collapse barrier (eV)")
    printed("rate_prefactor", diag[30], "rate prefactor nu_D 3h/(s~ b_pi) (1/s)")
    printed("kappa_for_m_col_1000", kappa_1000[0], "kappa_p giving m*_col = 1000")
    printed("kappa_for_m_col_200", kappa_200[0], "kappa_p giving m*_col = 200")
    printed("m_bcol_at_kappa_low", gates_low[4], f"m*_bcol at kappa_p = {v1['kappa_for_m_col_1000']['printed']}")
    printed("m_bcol_at_kappa_low_about", gates_low[4],
            f"m*_bcol at kappa_p = {v1['kappa_for_m_col_1000']['printed']}, 'about 2700' (2 figures)",
            "a reading chosen after the run")
    printed("kappa_bcol_drop", kappa_flip[0], "kappa_p at which m*_bcol drops to the floor")
    printed("large_size_deficit_sfp", diag[24] * 1e-3, "E^f_v - E^b_sfp at large sizes, f_sfp (eV)")
    printed("large_size_deficit_sfbp", diag[25] * 1e-3, "E^f_v - E^b_sfbp at large sizes, f_sfbp (eV)")
    printed("binding_sfp_10", energy10[3], "E^b_sfp at m = 10 (eV)", at)
    printed("binding_cavity_10", rows[0][2][1], "E^b_cav at m = 10 (eV)")
    printed("cavity_crossover", crossing_sfp[0], "size below which the cavity lies above the pyramid", at)
    printed("cavity_crossover_about", crossing_sfp[0],
            "size below which the cavity lies above the pyramid, 'about 1570' (3 figures)",
            f"{at}; a reading chosen after the run")
    floor = float(v1["nu_floor"])
    i = 0
    for t in (450.0, 573.0, 750.0):
        for e in v1["kink_pair_energies"]:
            rate = nus[i][0]
            i += 1
            tag = f"nu_above_floor_{t:.0f}K_{e}eV"
            statement = "fig:collapse-573K" if t == 573.0 else "sec:S-basal"
            check = report.add(cmp.Check(f"nu_t at the gate above 1e8 1/s at {t:.0f} K, 2H_k = {e} eV", "exceeds",
                                         rate > floor, f"{rate:.3g}", f"> {floor:.0e}", f"eq:nu-col, {statement}"))
            if tag in expected:
                cmp.expect_failure(check, expected[tag])
    for row, (energy, alpha, cavity) in zip(novc["rows"], rows):
        m = row["m"]
        for name, value, key in ((f"tab:S-novc E^b_cav, m = {m}", cavity[1], "binding_cavity"),
                                 (f"tab:S-novc alpha_cav, m = {m}", cavity[2], "alpha_cavity"),
                                 (f"tab:S-novc E^b_sfp, m = {m}", energy[3], "binding_sfp"),
                                 (f"tab:S-novc alpha_sfp, m = {m}", alpha[0], "alpha_sfp")):
            check = cmp.v1_printed(report, name, value, row[key], "tab:S-novc", at)
            tag = f"novc_{key}_{m}"
            if tag in expected:
                cmp.expect_failure(check, expected[tag])
    for row, (cav, sfp) in zip(novc["critical"], critical):
        for kind, value in (("cavity", cav[0]), ("sfp", sfp[0])):
            computed = "stable" if value < 0.0 else f"{value:.0f}"
            report.add(cmp.Check(f"tab:S-novc critical size, {kind}, c^v = {row['cv']:.0e}", "exact (nearest integer)",
                                 computed == str(row[kind]), computed, str(row[kind]), "tab:S-novc",
                                 f"{value!r}" if value >= 0.0 else "no sign change in [1.5, 1e6]"))

    # --- B08 (AIMMS's benchmark at its criteria)
    b08 = case["b08"]
    for t, position_ in (("col", 0), ("bcol", 4)):
        report.add(cmp.Check(f"B08 m*_{t} at kappa_p = {kappa0}", f"abs {b08['gate_tolerance']}",
                             abs(gates0[position_] - b08["gates"][t]) <= b08["gate_tolerance"], repr(gates0[position_]),
                             repr(b08["gates"][t]), "eq:mstar, B08"))
    for target, answer in ((1000, kappa_1000), (200, kappa_200)):
        report.add(cmp.Check(f"B08 kappa_p giving m*_col = {target}", f"abs {b08['kappa_tolerance']}",
                             abs(answer[0] - b08["kappa"][target]) <= b08["kappa_tolerance"], repr(answer[0]),
                             repr(b08["kappa"][target]), "eq:mstar, B08"))
    for i, state in enumerate(br.STATES):
        report.add(cmp.Check(f"B08 f_{state} (meV)", f"abs {b08['fault_tolerance']}",
                             abs(diag[24 + i] - b08["fault_mev"][state]) <= b08["fault_tolerance"], repr(diag[24 + i]),
                             repr(b08["fault_mev"][state]), "eq:Ebasal, B08"))
    # --- B09: the script's digits
    b09 = case["b09"]
    for row, (energy, alpha, cavity) in zip(novc["rows"], rows):
        m = row["m"]
        for kind, (eb, rate) in (("pyramid", (energy[3], alpha[0])), ("cavity", (cavity[1], cavity[2]))):
            e_ref, a_ref = b09[kind][m]
            ok = abs(eb - e_ref) <= b09["energy_tolerance"] and float(f"{rate:.{b09['rate_digits'] - 1}e}") == a_ref
            report.add(cmp.Check(f"B09 {kind} m = {m}: E^b (eV), alpha (1/s)", "3 decimals, 3 figures", ok,
                                 f"{eb:.4f}, {rate:.4g}", f"{e_ref}, {a_ref}", "eq:emission, tab:S-novc, B09"))

    # --- B10: the rule against numpy's, the convergence by 16 nodes, 64 nodes against quadrature
    from numpy.polynomial.hermite import hermgauss
    rule_answers = take(len(rules))
    worst_x, worst_w = 0.0, 0.0
    for (_, n), answer in zip(rules, rule_answers):
        x, w = np.array(answer[:n]), np.array(answer[n:])
        xr, wr = hermgauss(n)
        worst_x = max(worst_x, float(np.abs(x - xr).max()))
        worst_w = max(worst_w, float(np.abs(w / wr - 1.0).max()))
    b10s = case["b10"]
    report.add(cmp.Check("B10 Gauss-Hermite rules against numpy's hermgauss (nodes abs, weights rel)",
                         f"{b10s['rule_node_tolerance']:g}, {b10s['rule_weight_tolerance']:g}",
                         worst_x <= b10s["rule_node_tolerance"] and worst_w <= b10s["rule_weight_tolerance"],
                         f"{worst_x:.3g}, {worst_w:.3g}", "", "eq:S-em-moments, B10"))
    family_answers = take(len(b10))
    from scipy.integrate import quad
    kt = 8.617333262e-5 * 573.0
    worst16, worst_quad, recorded, index, worst16_at = 0.0, 0.0, [], 0, ""
    nodes = b10s["nodes"]
    for state in ("sfp", "sfbp"):
        z, d = zd573[state]
        for width in b10s["widths"] + b10s["recorded_widths"]:
            for mean in b10s["mean_sizes"]:
                runs = {k: family_answers[index + i] for i, k in enumerate(nodes)}
                index += len(nodes)
                ref = runs[64]
                error16 = max(abs(runs[16][0] / ref[0] - 1.0), abs(runs[16][1] / ref[1] - 1.0))
                s2 = math.log(width)
                mu = math.log(mean) - 0.5 * s2
                s = math.sqrt(s2)
                weight = lambda y: math.exp(-(y - mu) ** 2 / (2.0 * s2)) / math.sqrt(2.0 * math.pi * s2)   # noqa: E731
                alpha = lambda n_: independent_emission_rate(f, state, n_, f["kappa_p"], z, d, kt)   # noqa: E731
                mean_q = quad(lambda y: alpha(math.exp(y)) * weight(y), mu - 12 * s, mu + 12 * s, limit=400,
                              epsabs=0, epsrel=1e-12)[0]
                weighted_q = quad(lambda y: math.exp(y) * alpha(math.exp(y)) * weight(y), mu - 12 * s, mu + 12 * s,
                                  limit=400, epsabs=0, epsrel=1e-12)[0]
                error_q = max(abs(ref[0] / mean_q - 1.0), abs(ref[1] / weighted_q - 1.0))
                in_domain = width in b10s["widths"] and (width <= 1.3 or mean >= 50.0)
                if in_domain:
                    if error16 > worst16:
                        worst16, worst16_at = error16, f"{state} Delta={width} m_bar={mean:g}"
                    worst_quad = max(worst_quad, error_q)
                else:
                    recorded.append(f"{state} Delta={width} m={mean:g}: {error16:.1e}")
    b10_check = report.add(cmp.Check("B10 averages, 16 against 64 nodes (Delta <= 1.3 at 10-2000, 1.5 at 50-2000)",
                         f"rel {b10s['tolerance']:g}", worst16 <= b10s["tolerance"], f"worst {worst16:.3g} ({worst16_at})", "",
                         "eq:S-em-moments, B10"))
    cmp.expect_failure(b10_check, expected["b10_16_nodes"])
    report.add(cmp.Check("B10 64 nodes against adaptive quadrature of eq:emission written anew", f"rel "
                         f"{b10s['tolerance']:g}", worst_quad <= b10s["tolerance"], f"worst {worst_quad:.3g}", "",
                         "eq:emission, eq:S-em-moments, B10"))
    cmp.not_evaluated(report, "B10 16-node error outside the stated domain (recorded)", "B10",
                      "; ".join(recorded[:6]) + ("; ..." if len(recorded) > 6 else ""))

    # --- the dual derivatives against fourth-order central differences
    dual_answers = take(len(duals))
    stencil_answers = take(len(stencil))
    worst, worst_at, index = 0.0, "", 0
    for request, answer in zip(duals, dual_answers):
        if request[0] == "energyd":
            fm2, fm1, fp1, fp2 = (stencil_answers[index + k][2] for k in range(4))
            index += 4
            x = request[2]
            numeric = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h * x)
            error = abs(x * (answer[1] - numeric) / answer[0])
            if error > worst:
                worst, worst_at = error, f"{request[1]} m={x:g}"
            continue
        for i in range(3):
            x = request[2 + i]
            for j, column in ((0, 0), (1, 1), (2, 4)):         # <alpha>, <n alpha>, c^{v,eq} among family's outputs
                fm2, fm1, fp1, fp2 = (stencil_answers[index + k][column] for k in range(4))
                numeric = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h * x)
                value = answer[4 * j]
                error = abs(x * (answer[4 * j + 1 + i] - numeric) / value)
                if error > worst:
                    worst, worst_at = error, f"familyd {request[1]} m_bar={request[3] / request[2]:g} output {j} d/d{'ncq'[i]}"
            index += 4
    report.add(cmp.Check("dual derivatives against central differences", f"logarithmic error <= {der['tolerance']:g}",
                         worst <= der["tolerance"], f"worst {worst:.3g} ({worst_at})", "",
                         "eq:eps-sfp, eq:eps-loop, eq:S-em-moments"))

    # --- identities: the split at nucleation, omega_c, the coalescence's moments
    split_answers = take(3)
    omega_answers = take(5)
    coal_answers = take(2)
    ok_split = all(a[0] + a[1] == 1e-3 or abs(a[0] + a[1] - 1e-3) <= 2e-19 for a in split_answers)
    ok_split &= split_answers[0][1] == 0.0 and split_answers[2][0] == 0.0
    report.add(cmp.Check("nucleation split (1 - zeta) eps_c + zeta eps_c = eps_c", "round-off", ok_split,
                         str(split_answers), "", "eq:nuc, eq:basal-chain"))
    radii = (0.0, 1e-10, f["lattice_c"] / 2.0, 1e-9, 1e-8)
    ok_omega = all(a[0] == min(1.0, f["lattice_c"] / (2.0 * r)) if r > 0.0 else a[0] == 1.0
                   for r, a in zip(radii, omega_answers)) and all(a[1] == a[0] / 6.0 for a in omega_answers)
    report.add(cmp.Check("omega_c = min(1, c/2R_LL)/6", "exact", ok_omega,
                         ", ".join(f"{a[1]:.4g}" for a in omega_answers), "", "eq:omega-c"))
    n, c, q, rate, om = 1e-6, 1e-4, 1.5e-2, 3.0, 1.0 / 6.0
    r = om * rate
    a = coal_answers[0]
    ok_coal = (a[0] == -2.0 * r * n and a[1] == -2.0 * r * c and a[2] == -2.0 * r * q and a[3] == r * n
               and a[4] == r * 2.0 * c and a[5] == r * (2.0 * q + 2.0 * c * c / n) and a[1] + a[4] == 0.0
               and all(x == 0.0 for x in coal_answers[1]))
    report.add(cmp.Check("eq:coal-cp's increments; vacancy content conserved", "exact", ok_coal, str(a), "",
                         "eq:coal-cp, eq:GG"))

    # --- the redrawn figures: the author's scripts, run here
    figures = out / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    try:
        import matplotlib  # noqa: F401
        import scipy  # noqa: F401
        printed_lines = []
        for script in case["figures"]["scripts"]:
            arguments = [sys.executable, str(ROOT / script)] + (["--outdir", str(figures)]
                                                                 if script.endswith("basal_energies.py") else [])
            result = subprocess.run(arguments, cwd=figures, capture_output=True, text=True)
            if result.returncode != 0:
                raise RuntimeError(f"{script} failed: {result.stderr[-400:]}")
            if script.endswith("basal_energies.py"):
                printed_lines = result.stdout.splitlines()
        manuscript = (ROOT / case["figures"]["output"]).read_text(encoding="utf-8").splitlines()
        differ = [i for i, (a_, b_) in enumerate(zip(printed_lines, manuscript)) if a_.rstrip() != b_.rstrip()]
        differ += list(range(min(len(printed_lines), len(manuscript)), max(len(printed_lines), len(manuscript))))
        report.add(cmp.Check("basal_energies.py prints the manuscript's basal_energies_output.txt", "exact (each line)",
                             not differ, f"{len(differ)} of {len(manuscript)} lines differ", "0",
                             "sec:S-basal-data, tab:S-novc", "; ".join(printed_lines[i] for i in differ[:3])))
        drawn = [name for name in case["figures"]["drawn"] if (figures / name).is_file()]
        report.add(cmp.Check("figures redrawn", "each file written", len(drawn) == len(case["figures"]["drawn"]),
                             ", ".join(drawn), ", ".join(case["figures"]["drawn"]),
                             "fig:basal-energies, fig:basal-binding, fig:collapse-573K", f"in {figures}"))
    except ImportError as error:
        cmp.not_evaluated(report, "figures redrawn", "fig:basal-energies, fig:basal-binding, fig:collapse-573K",
                          f"the interpreter lacks {error.name}, which the author's scripts need")

    # --- deferred and findings
    for name, reason in case["deferred"].items():
        cmp.not_evaluated(report, f"{name} (deferred to PR 5)", name, " ".join(reason.split()))
    for finding in case["findings"]:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key, label in expected.items():
        if not any(c.expected_failure and c.expected_failure == " ".join(label.split()) for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


#: The labels of PR 4's requests, for the report.
PR04_LABELS = {"diag": "eq:Ebasal, eq:nu-col", "gates": "eq:mstar", "energy": "eq:Ebasal, eq:Lbasal, eq:S-Eb",
               "trans": "eq:dEbasal", "rate": "eq:dg, eq:nu-col", "emit": "eq:emission", "cavity": "eq:Evc",
               "rule": "eq:S-em-moments", "family": "eq:S-em-moments", "zd": "eq:Zsk, eq:Deff"}

def ledger_weights() -> np.ndarray:
    """The vacancy and interstitial ledgers' weights over the 43 entries (SRCDState.h, written by the generator)."""
    import re
    text = (ROOT / "include" / "SRCD" / "SRCDState.h").read_text(encoding="utf-8")
    rows = []
    for name in ("vacancyLedger", "interstitialLedger"):
        body = re.search(name + r"=\{([^}]*)\}", text).group(1)
        rows.append([int(x) for x in body.replace("\n", " ").split(",") if x.strip()])
    return np.array(rows, dtype=float)


def driver_edge_labels() -> list[str]:
    """The edges of the generated reaction graph in the driver's order (SRCDReactionGraph.h)."""
    import re
    text = (ROOT / "include" / "SRCD" / "SRCDReactionGraph.h").read_text(encoding="utf-8")
    return re.findall(r'\{"((?:P|Jmin)[0-9A-Za-z_]*)",', text.split("edges={{", 1)[1])


def one_figure_below(x: float) -> float:
    """x rounded down to one significant figure."""
    scale = 10.0 ** math.floor(math.log10(x))
    return math.floor(x / scale) * scale


def run_lines(executable: Path, parameter_file: Path, lines: list[str], out: Path, inputs: dict) -> list[str]:
    """Write ``lines`` as a driver's request file in ``out``, run it there, and return its answer lines."""
    out.mkdir(parents=True, exist_ok=True)
    request_file, answer_file = out / "requests.txt", out / "answers.txt"
    request_file.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, parameter_file, request_file, answer_file], out,
             {"requests": request_file, "parameter_file": parameter_file, **inputs})
    answers = answer_file.read_text(encoding="utf-8").splitlines()
    if len(answers) != len(lines):
        raise RuntimeError(f"{executable.name}: {len(answers)} answers to {len(lines)} requests")
    return answers


#: The process classes in the driver's order (SRCDRightHandSide's processContribution); P16 has no edge in MoDELib.
PR05_PROCESSES = [f"P{k}" for k in range(1, 16)] + ["Jmin"]
PR05_STATE, PR05_UNKNOWNS = 43, 35


def validate_pr05(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    import subprocess
    import basal_requests as br
    import kinetics_reference as ref
    import kinetics_requests as kr

    report = cmp.Report(pr=5)
    manifest, A, values = load_bundle(references / case["bundle"])
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    tolerance, conservation = case["process_tolerance"], case["conservation"]
    N, U = PR05_STATE, PR05_UNKNOWNS
    KB = 8.617333262e-5
    weights = ledger_weights()

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    # --- the generated header and the request set
    generator = subprocess.run([sys.executable, str(ROOT / "python" / "srcd" / "network" / "write_reaction_graph.py"),
                                "--check"], capture_output=True, text=True)
    report.add(cmp.Check("SRCDReactionGraph.h is what the declaration writes", "exact (write_reaction_graph.py --check)",
                         generator.returncode == 0, f"exit {generator.returncode}", "0", "tab:rag-processes",
                         (generator.stdout + generator.stderr).strip()[-200:]))
    m_min = ref.lower_bounds(f)
    gate_bcol = ref.collapse_gate_by_brent(f, "bcol")
    requests = kr.make(f, m_min, gate_bcol, {"states": A["run_states"], "boundary_distance_m": A["run_boundary_distance_m"],
                                             "labels": A["run_labels"]})
    same = all(np.array_equal(requests[k], A[k]) for k in ("words", "conditions", "states", "groups", "jacobian", "process"))
    report.add(cmp.Check("requests equal to the bundle's (made from the file and the bundle's run states)",
                         "exact (the arrays and the SHA-256)", same and kr.digest(requests) == values["requests_sha256"],
                         f"{len(requests['words'])} requests", f"{values['requests']}", ""))
    words, conditions, states, groups = A["words"], A["conditions"], A["states"], A["groups"]
    n_requests = len(words)

    def line(op: str, word: str, cond, state) -> str:
        return kr.line(op, str(word), cond, state)

    def plain(T, G=1e-7, d=0.0, k2=0.0):
        return kr.conditions_row(T, G, d, k2, 1.0, False, [0.0] * 4, -1.0, -1.0, -1.0)

    # --- the requests of the main run
    lines: list[str] = []
    sections: dict[str, tuple[int, int]] = {}

    def section(name: str, new: list[str]) -> None:
        sections[name] = (len(lines), len(lines) + len(new))
        lines.extend(new)

    section("info", ["info"])
    section("rhs", [line("rhs", w, c, s) for w, c, s in zip(words, conditions, states)])
    section("jacobian", [line("jacobian", words[i], conditions[i], states[i]) for i in A["jacobian"]])
    section("process", [line("process", words[i], conditions[i], states[i]) for i in A["process"]])
    # V1: the processes at every request the reference is written for (clamped closure, s = 1, no layer)
    eligible = [i for i in range(n_requests)
                if str(words[i])[5] == "0" and conditions[i][4] == 1.0 and conditions[i][5] == 0.0]
    section("v1", [line("process", words[i], conditions[i], states[i]) for i in eligible])
    # B06: AIMMS's 1000 states, and its 300 near m_dis and 300 near m_rem
    b06 = case["b06"]
    rng = np.random.default_rng(b06["seed"])
    b06_requests = []
    for n in range(b06["states"]):
        state = ref.admissible_state(rng, f)
        T = float(rng.choice([473.0, 573.0, 673.0]))
        if n % 2 == 0:
            b06_requests.append(("010110", plain(T, k2=10 ** rng.uniform(11.0, 13.0)), state, "surrogate"))
        else:
            b06_requests.append(("001110", plain(T, d=10 ** rng.uniform(-8.5, -7.0)), state, "slow step"))
    for group, make_state, seed in (("near m_dis", ref.dissolving_compact_state, 20261105),
                                    ("near m_rem", ref.small_vacancy_loop_state, 202611052)):
        rng = np.random.default_rng(seed)
        for _ in range(300):
            state = make_state(rng, f)
            T = float(rng.choice([573.0, 668.0, 723.0]))
            b06_requests.append(("011110", plain(T, d=1e-8, k2=1e12), state, group))
    section("b06", [line("b06", w, c, s) for w, c, s, _ in b06_requests])
    # B12: the basal-active states (rhs and processes) and the dissolving states
    b12 = case["b12"]
    rng = np.random.default_rng(b12["seed"])
    b12_states = []
    for _ in range(b12["states"]):
        state = kr.basal_active_state(rng, f, m_min, gate_bcol)
        b12_states.append((state, float(rng.choice(b12["temperatures"]))))
    section("b12_rhs", [line("rhs", "000110", plain(T), s) for s, T in b12_states])
    section("b12_process", [line("process", "000110", plain(T), s) for s, T in b12_states])
    rng = np.random.default_rng(b12["dissolution_seed"])
    dissolving = []
    for _ in range(b12["dissolution_states"]):
        state = ref.dissolving_compact_state(rng, f)
        dissolving.append((state, float(rng.choice(b12["dissolution_temperatures"]))))
    section("b12_dissolution_rhs", [line("rhs", "011110", plain(T, d=1e-8, k2=1e12), s) for s, T in dissolving])
    section("b12_dissolution_process", [line("process", "011110", plain(T, d=1e-8, k2=1e12), s) for s, T in dissolving])
    # the march seeds: B04's (the bundle's), the collapse's and the dissolution's, whose steps follow from their Jacobians
    seed_index = int(np.flatnonzero(groups == "seed")[0])
    b04_seed = (str(words[seed_index]), conditions[seed_index], states[seed_index])
    dis = b12["dissolution"]
    m_dis = {k: ref.minimum_stable_size(f, k) for k in ("sfp", "sfbp")}
    seed_dis = np.zeros(N)
    seed_dis[ref.idx("c_v")], seed_dis[ref.idx("c_i")], seed_dis[ref.idx("rho_N")] = 1e-14, 1e-20, 1e13
    kr.set_family(seed_dis, "sfp", 1e-9, 0.8 * m_dis["sfp"], 1.02)
    dis_run = ("000110", plain(dis["temperature"], G=0.0), seed_dis)
    col = b12["collapse"]
    rng = np.random.default_rng(col["seed"])
    collapse_run = ("000110", plain(573.0), kr.basal_active_state(rng, f, m_min, gate_bcol))
    section("seeds", [line("jacobian", *b04_seed), line("jacobian", *dis_run), line("jacobian", *collapse_run)])
    # B11: the shrinkage rate now, isotropic (Delta E^v = 0) and with the file's Delta E^v
    b11 = case["b11"]

    def b11_state(T: float) -> np.ndarray:
        state = np.zeros(N)
        state[ref.idx("c_v")] = math.exp(-f["e_f_v"] / (KB * T))
        kr.set_family(state, "sfp", b11["number"], b11["mean_size"], b11["width"])
        state[ref.idx("rho_N")] = ref.grown_in_density(f, T)     # stationary: the case file's b11
        return state

    b11_lines = []
    for split in (0.0, f["migration_split_v"]):
        b11_lines.append(f"set migration_split_v {split!r}")
        b11_lines += [line("rhs", "100110", plain(T, G=0.0), b11_state(T)) for T in b11["temperatures"]]
    b11_lines += ["set migration_split_v 0.0", line("rhs", "100110", plain(573.0, G=0.0), b11_state(573.0)),
                  f"set migration_split_v {f['migration_split_v']!r}"]
    section("b11_now", b11_lines)
    section("b11_jacobian", [line("jacobian", "100110", plain(T, G=0.0), b11_state(T)) for T in b11["temperatures"]])
    answers = run_lines(build / case["executable"], parameter_file, lines, out / "run",
                        {"bundle_manifest": references / case["bundle"] / "manifest.json"})

    def taken(name: str) -> list[np.ndarray]:
        a, b = sections[name]
        return [np.array(x.split(), dtype=float) for x in answers[a:b] if x != "ok"]

    # --- V2: the right-hand side, every edge, the ledgers and the inventory, at every request
    ours = np.array(taken("rhs"))
    aimms, change = A["results"], A["one_ulp_change"].astype(float)
    labels = driver_edge_labels()
    if len(labels) != 142 or ours.shape != (n_requests, N + 142 + 7):
        raise RuntimeError(f"the driver's rhs has {ours.shape}, the header {len(labels)} edges")
    aimms_labels = list(values["edge_labels"])
    position = np.array([aimms_labels.index(x) for x in labels])
    cmp.v2_pointwise(report, f"right-hand side vs AIMMS ({n_requests} requests x 43)", ours[:, :N], aimms[:, :N],
                     change[:, :N], "eq:rag-rhs, tab:rag-processes")
    edges, aimms_edges = ours[:, N:N + 142], aimms[:, N + position]
    cmp.v2_exact(report, "active edges (rate not zero) vs AIMMS, by label", edges != 0.0, aimms_edges != 0.0,
                 "tab:rag-processes, sec:A-gated")
    cmp.v2_pointwise(report, "edge firing rates vs AIMMS, by label", edges, aimms_edges, change[:, N + position],
                     "tab:rag-processes")
    others = np.array([i for i, x in enumerate(aimms_labels) if x not in labels])
    report.add(cmp.Check(f"AIMMS's {len(others)} edges MoDELib's graph does not carry fire at no request", "exact",
                         not np.any(aimms[:, N + others]), f"largest |rate| {np.abs(aimms[:, N + others]).max():.3g}",
                         "0", "tab:rag-processes", ", ".join(aimms_labels[i] for i in others[:6]) + ", ..."))
    tail = N + len(aimms_labels)
    cmp.v2_pointwise(report, "ledger rates and scales, inventory rate, open part and scale vs AIMMS", ours[:, N + 142:],
                     aimms[:, tail:tail + 7], change[:, tail:tail + 7], "eq:inventories")
    report.add(cmp.Check("right-hand side equal to AIMMS's bit for bit", "record", True,
                         f"{int(np.sum(ours[:, :N] == aimms[:, :N]))} of {ours[:, :N].size}", "", ""))
    jac = np.array(taken("jacobian"))
    cmp.v2_pointwise(report, f"Jacobian (43 x 35, dual numbers) vs AIMMS at {len(jac)} requests", jac[:, N:],
                     A["jacobian_results"], A["jacobian_one_ulp_change"].astype(float), "sec:slow, eq:Neq")
    proc = np.array(taken("process")).reshape(-1, len(PR05_PROCESSES), N)
    process_labels = list(values["process_labels"])
    aimms_proc = A["process_results"].reshape(len(proc), len(process_labels), N)
    aimms_proc_change = A["processes_one_ulp_change"].astype(float).reshape(aimms_proc.shape)
    rows = [process_labels.index(x) for x in PR05_PROCESSES]
    cmp.v2_pointwise(report, f"process contributions (16 x 43) vs AIMMS at {len(proc)} requests", proc,
                     aimms_proc[:, rows], aimms_proc_change[:, rows], "tab:rag-processes")
    p16 = process_labels.index("P16")
    report.add(cmp.Check("AIMMS's P16 contributes nothing at the requests (MoDELib carries no P16 edge)", "exact",
                         not np.any(aimms_proc[:, p16]), f"largest {np.abs(aimms_proc[:, p16]).max():.3g}", "0",
                         "tab:rag-processes"))

    # --- B03 at run time: the ledgers and the inventory at every request
    def residuals(block: np.ndarray) -> tuple[float, float, float]:
        rates, scales = block[:, N + 142:N + 144], block[:, N + 144:N + 146]
        ledger = (np.abs(rates) / np.where(scales > 0.0, scales, 1.0)).max(axis=0)
        inventory = np.abs(block[:, N + 146] - block[:, N + 147]) / np.where(block[:, N + 148] > 0.0, block[:, N + 148], 1.0)
        return float(ledger[0]), float(ledger[1]), float(inventory.max())

    lv, li, inv = residuals(ours)
    report.add(cmp.Check(f"B03 at run time: vacancy and interstitial ledger rates, inventory residual ({n_requests} "
                         "requests)", f"<= {conservation:g} of the absolute terms", max(lv, li, inv) <= conservation,
                         f"{lv:.3g}, {li:.3g}, {inv:.3g}", "", "eq:inventories, B03"))

    # --- V1: each process against its equation (kinetics_reference.py)
    info = taken("info")[0]
    families = list(ref.FAMILIES)
    worst_bounds = max(abs(info[i] / m_min[k] - 1.0) for i, k in enumerate(families))
    worst_dis = max(abs(info[10 + families.index(k)] / m_dis[k] - 1.0) for k in ("sfp", "sfbp"))
    report.add(cmp.Check("m^min_k and m_dis,k against the reference (Brent's method on eq:mstar; eq:mdis)", "rel 1e-12",
                         max(worst_bounds, worst_dis) <= 1e-12, f"{worst_bounds:.3g}, {worst_dis:.3g}", "",
                         "eq:bin-def, eq:mstar, eq:mdis"))
    v1_answers = np.array(taken("v1")).reshape(-1, len(PR05_PROCESSES), N)
    worst = {p: 0.0 for p in PR05_PROCESSES}
    worst_p16 = 0.0
    for i, computed in zip(eligible, v1_answers):
        e = ref.reference_contributions(states[i], f, kr.aimms_conditions(conditions[i]),
                                        kr.aimms_options(str(words[i]), values["closure"]))
        worst_p16 = max(worst_p16, float(np.abs(e["P16"]).max()))
        for p, label in enumerate(PR05_PROCESSES):
            scale = float(np.abs(e[label]).max())
            error = float(np.abs(computed[p] - e[label]).max())
            worst[label] = max(worst[label], error / scale if scale > 0.0 else (math.inf if error > 0.0 else 0.0))
    for label in PR05_PROCESSES:
        declared(report.add(cmp.Check(f"V1 {label} against its equation in Python ({len(eligible)} requests)",
                                      f"<= {tolerance:g} of the class's largest entry", worst[label] <= tolerance,
                                      f"{worst[label]:.3g}", "", f"tab:rag-processes ({label})")), f"v1_{label}")
    report.add(cmp.Check("the reference's P16 vanishes at the requests", "exact", worst_p16 == 0.0, f"{worst_p16:.3g}",
                         "0", "tab:rag-processes"))

    # --- B06: the Jacobian against central differences (Richardson-extrapolated, AIMMS's measure)
    b06_answers = np.array(taken("b06"))
    for group in ("surrogate", "slow step", "near m_dis", "near m_rem"):
        mask = np.array([r[3] == group for r in b06_requests])
        block = b06_answers[mask]
        row, entry = float(block[:, 0].max()), float(block[:, 3].max())
        k = int(np.argmax(block[:, 3]))
        at = f"worst entry at row {int(block[k, 4])}, column {int(block[k, 5])}"
        report.add(cmp.Check(f"B06 {group}: row-relative and entry-relative errors ({int(mask.sum())} states)",
                             f"<= {b06['tolerance']:g}", max(row, entry) <= b06["tolerance"],
                             f"{row:.3g}, {entry:.3g} ({at}; {int(block[:, 6].sum())} entries above the floor)", "",
                             "sec:slow, B06"))
        if group in ("surrogate", "slow step"):
            declared(report.add(cmp.Check(f"B06 {group} at the manuscript's 1e-10", "<= 1e-10",
                                          max(row, entry) <= b06["manuscript_tolerance"], f"{row:.3g}, {entry:.3g}", "",
                                          "sec:S-numfull")), f"b06_manuscript_{group.replace(' ', '_')}")

    # --- B12: every basal process firing at once
    b12_rhs, b12_proc = np.array(taken("b12_rhs")), np.array(taken("b12_process")).reshape(-1, len(PR05_PROCESSES), N)
    lv, li, inv = residuals(b12_rhs)
    report.add(cmp.Check(f"B12 vacancy ledger rate and inventory residual, {len(b12_rhs)} basal-active states",
                         f"<= {conservation:g}", max(lv, inv) <= conservation, f"{lv:.3g}, {inv:.3g}", "",
                         "eq:basal-chain, eq:inventories, B12"))
    fired = {p: int(np.sum(np.any(b12_proc[:, k] != 0.0, axis=1))) for k, p in enumerate(PR05_PROCESSES)}
    required = ("P5", "P7", "P8", "P9", "P10", "P12", "P15", "Jmin")
    declared(report.add(cmp.Check("B12 the processes fire at every basal-active state", "each at every state",
                                  all(fired[p] == len(b12_proc) for p in required),
                                  ", ".join(f"{p} {fired[p]}" for p in required), f"{len(b12_proc)} each", "B12")),
             "b12_fired")
    p12 = b12_proc[:, PR05_PROCESSES.index("P12")]
    moved = [p12[:, ref.idx(f"c_{k}")] for k in ("sfp", "sfbp", "cf", "cp")]
    balance = float((np.abs(sum(moved)) / sum(np.abs(m) for m in moved)).max())
    signs = bool(np.all(moved[0] < 0.0) and np.all(moved[1] < 0.0) and np.all(moved[2] > 0.0) and np.all(moved[3] > 0.0))
    report.add(cmp.Check("B12 the collapses and the coalescence conserve vacancies by themselves (P12)",
                         f"<= {conservation:g}, the signs", balance <= conservation and signs,
                         f"{balance:.3g}, signs {signs}", "", "eq:basal-chain, eq:coal-cp, B12"))
    theta = [-p[ref.idx("c_sfp")] / (ref.collapse_rate_at_gate(f, T) * s[ref.idx("c_sfp")])
             for p, (s, T) in zip(p12, b12_states)]
    declared(report.add(cmp.Check("B12 the pyramid's gated fraction moved by the collapse, Theta^(1) in (1e-3, 1]",
                                  "every state", all(1e-3 < t <= 1.0 for t in theta),
                                  f"{min(theta):.3g} to {max(theta):.3g}", "", "eq:basal-chain")), "b12_theta")
    dis_rhs = np.array(taken("b12_dissolution_rhs"))
    dis_proc = np.array(taken("b12_dissolution_process")).reshape(-1, len(PR05_PROCESSES), N)
    p15 = dis_proc[:, PR05_PROCESSES.index("P15")]
    worst_process, worst_transfer, leaving = 0.0, 0.0, True
    for computed, (state, T) in zip(p15, dissolving):
        e = ref.reference_contributions(state, f, kr.aimms_conditions(plain(T, d=1e-8, k2=1e12)),
                                        kr.aimms_options("011110", values["closure"]))["P15"]
        worst_process = max(worst_process, float(np.abs(computed - e).max() / np.abs(e).max()))
        left = -sum(computed[ref.idx(f"c_{k}")] for k in ("sfp", "sfbp"))
        leaving &= bool(left > 0.0)
        loops = sum(computed[ref.idx(f"c_{k}")] for k in ("a1v", "a2v", "a3v", "cf", "cp"))
        worst_transfer = max(worst_transfer, abs(computed[ref.idx("c_v")] + loops - left) / left if left > 0 else math.inf)
    lv, li, inv = residuals(dis_rhs)
    report.add(cmp.Check(f"B12 dissolution: P15 against the reference, content leaving sfp and sfbp against what v_1 "
                         f"receives, ledger and inventory ({len(dis_rhs)} states)", f"<= {conservation:g}",
                         max(worst_process, worst_transfer, lv, inv) <= conservation and leaving,
                         f"{worst_process:.3g}, {worst_transfer:.3g}, {lv:.3g}, {inv:.3g}; dissolving {leaving}", "",
                         "eq:gate-dissolution-basal, eq:mdis, B12"))

    # --- the marches: B04, B12 through the collapse and through the dissolution, B11
    def stable_step(answer: np.ndarray) -> tuple[float, float]:
        J = answer[N:].reshape(N, U)[:U, :U]
        largest = float(np.abs(np.linalg.eigvals(J)).max())
        return one_figure_below(1.0 / largest), largest

    seeds = taken("seeds")
    b04 = case["b04"]
    dt04, lambda04 = stable_step(seeds[0])
    dt_dis, lambda_dis = stable_step(seeds[1])
    _, lambda_collapse = stable_step(seeds[2])
    rates_now = np.array(taken("b11_now"))
    now_573 = -rates_now[-1, ref.idx("c_sfp")] / b11["number"]
    now = -rates_now[:-1, ref.idx("c_sfp")] / b11["number"]
    n_t = len(b11["temperatures"])
    durations = b11["content_loss"] * b11["mean_size"] / now
    # AIMMS's 100 Heun steps, or more where a step would exceed 1 / |lambda|max (the network's relaxation, 1.4e-5 1/s)
    b11_lambda = [stable_step(a)[1] for a in taken("b11_jacobian")]
    b11_steps = [max(int(b11["steps"]), math.ceil(durations[k] * b11_lambda[k % n_t])) for k in range(2 * n_t)]

    def march(scheme: str, dt: float, steps: int, every: int, word: str, cond, state) -> str:
        return line("rhs", word, cond, state).replace("rhs ", f"march {scheme} {float(dt)!r} {int(steps)} {int(every)} ", 1)

    march_lines = [march("euler", dt04, b04["steps"], b04["record_every"], *b04_seed),
                   march("euler", col["dt"], col["steps"], col["record_every"], *collapse_run),
                   march("euler", dt_dis, dis["steps"], dis["record_every"], *dis_run)]
    for k, split in enumerate((0.0, f["migration_split_v"])):
        march_lines.append(f"set migration_split_v {split!r}")
        for j, T in enumerate(b11["temperatures"]):
            steps = b11_steps[k * n_t + j]
            march_lines.append(march("heun", durations[k * n_t + j] / steps, steps, steps, "100110", plain(T, G=0.0),
                                     b11_state(T)))
    marches = [np.array(x.split(), dtype=float) for x in
               run_lines(build / case["executable"], parameter_file, march_lines, out / "run_marches", {}) if x != "ok"]

    def unpack(answer: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return answer[:-4].reshape(-1, N), answer[-4:]

    def ledger_drift(run_states: np.ndarray) -> np.ndarray:
        totals, scales = run_states @ weights.T, np.abs(run_states[:, None, :] * weights[None]).sum(axis=2)
        return (np.abs(totals - totals[0]) / scales).max(axis=0)

    s04, t04 = unpack(marches[0])
    drift = ledger_drift(s04)
    report.add(cmp.Check(f"B04 ledgers over {b04['steps']:.0e} forward-Euler steps at dt = {dt04:.0e} s "
                         f"(1 / |lambda|max = {1.0 / lambda04:.3g} s at the seed): running and per-step ledgers, inventory",
                         f"<= {conservation:g}", t04[3] == 1.0 and max(*drift, *t04[:3]) <= conservation,
                         f"running {drift[0]:.3g}, {drift[1]:.3g}; per step {t04[0]:.3g}, {t04[1]:.3g}; inventory "
                         f"{t04[2]:.3g}; finite {bool(t04[3])}", "", "eq:inventories, B04",
                         "AIMMS's dt = 1e-4 s is unstable on this file (the case file's b04)"))
    s12, t12 = unpack(marches[1])
    drift = ledger_drift(s12)
    first, last = s12[0], s12[-1]
    lost = {k: first[ref.idx(f"c_{k}")] - last[ref.idx(f"c_{k}")] for k in ("sfp", "sfbp")}
    gained = {k: last[ref.idx(f"c_{k}")] - first[ref.idx(f"c_{k}")] for k in ("cf", "cp")}
    ok = (t12[3] == 1.0 and max(drift[0], t12[0], t12[1], t12[2]) <= conservation
          and lost["sfp"] > 0.3 * first[ref.idx("c_sfp")] and lost["sfbp"] > 0.3 * first[ref.idx("c_sfbp")])
    declared(report.add(cmp.Check(f"B12 through an integrated collapse ({col['steps']} Euler steps of {col['dt']:g} s; "
                                  f"dt |lambda|max = {col['dt'] * lambda_collapse:.3g})",
                                  f"ledger <= {conservation:g}; sfp and sfbp lose > 30 % of their content", ok,
                                  f"ledger {drift[0]:.3g}, per step {t12[0]:.3g}, {t12[1]:.3g}, {t12[2]:.3g}; lost "
                                  f"{lost['sfp'] / first[ref.idx('c_sfp')]:.3g}, {lost['sfbp'] / first[ref.idx('c_sfbp')]:.3g}",
                                  "", "eq:basal-chain, B12")), "b12_collapse")
    moved = (gained["cf"] + gained["cp"]) / (lost["sfp"] + lost["sfbp"]) - 1.0
    declared(report.add(cmp.Check("B12 what sfp and sfbp lost, cf and cp gained (nothing but the collapses moves)",
                                  "rel 1e-6", abs(moved) <= 1e-6, f"{moved:.3g} (c_i fell by "
                                  f"{first[ref.idx('c_i')] - last[ref.idx('c_i')]:.3g})", "", "eq:basal-chain, B12")),
             "b12_transfer")
    sd, td = unpack(marches[2])
    drift = ledger_drift(sd)
    fallen = 1.0 - sd[-1][ref.idx("n_sfp")] / sd[0][ref.idx("n_sfp")]
    ok = (td[3] == 1.0 and max(drift[0], td[0], td[1], td[2]) <= conservation and fallen > 1e-3
          and sd[-1][ref.idx("c_v")] > sd[0][ref.idx("c_v")])
    declared(report.add(cmp.Check(f"B12 through an integrated dissolution at {dis['temperature']:.0f} K "
                                  f"({dis['steps']} Euler steps of {dt_dis:.0e} s, 1 / |lambda|max = {1 / lambda_dis:.3g} s)",
                                  f"ledger <= {conservation:g}; the pyramids dissolve (> 1e-3), c_v rises", ok,
                                  f"ledger {drift[0]:.3g}, per step {td[0]:.3g}, {td[1]:.3g}, {td[2]:.3g}; n_sfp fell by "
                                  f"{fallen:.3g}", "", "eq:gate-dissolution-basal, B12",
                                  "the pyramid alone: the bipyramid collapses at its floor gate on this file")),
             "b12_dissolution")
    b11_runs = [unpack(m) for m in marches[3:]]
    rates, finite, kept = [], True, True
    for k, (run_states, tail_) in enumerate(b11_runs):
        finite &= bool(tail_[3] == 1.0)
        kept &= bool(run_states[-1][ref.idx("n_sfp")] == b11["number"])
        rates.append(-(run_states[-1][ref.idx("c_sfp")] - run_states[0][ref.idx("c_sfp")]) / durations[k] / b11["number"])
    rates = np.array(rates)
    x = -1.0 / (KB * np.array(b11["temperatures"]))
    basal = run_lines(build / case["basal_executable"], parameter_file,
                      [br.line(("energy", "sfp", float(b11["mean_size"]), -1.0)),
                       br.line(("emit", "sfp", float(b11["mean_size"]), 573.0, f["z0_v"] * math.sqrt(f["chi"]),
                                f["d0"] * math.exp(-f["migration_energy_v"] / (KB * 573.0))))],
                      out / "run_basal", {})
    binding = float(basal[0].split()[3])
    alpha = float(basal[1].split()[0])
    for k, (name, extra) in enumerate((("Delta E^v = 0", 0.0), ("the file's Delta E^v", f["migration_split_v"] / 6.0))):
        r = rates[k * n_t:(k + 1) * n_t]
        slope, intercept = np.polyfit(x, np.log(r), 1)
        linear = float(np.abs(np.polyval([slope, intercept], x) - np.log(r)).max())
        target = f["migration_energy_v"] + binding + extra
        moved_rate = float(np.abs(r / now[k * n_t:(k + 1) * n_t] - 1.0).max())
        ok = (abs(slope - target) <= b11["tolerance"] and linear < 1e-3 and moved_rate < b11["content_loss"] and finite
              and kept and bool(np.all(np.diff(r) > 0.0)))
        declared(report.add(cmp.Check(f"B11 Arrhenius slope of the pyramid's shrinkage, m_bar = {b11['mean_size']:g}, "
                                      f"{name} (eV)", f"abs {b11['tolerance']}", ok,
                                      f"{slope:.5f} (fit residual {linear:.2g}, rate moved {moved_rate:.2g}; Heun steps "
                                      f"{', '.join(str(x) for x in b11_steps[k * n_t:(k + 1) * n_t])})",
                                      f"{target:.5f} = E^m_v + E^b{' + Delta E^v / 6' if extra else ''}",
                                      "eq:emission, sec:S-basal, B11")), f"b11_{'isotropic' if k == 0 else 'file'}")
    slope_file = np.polyfit(x, np.log(rates[n_t:]), 1)[0]
    report.add(cmp.Check("B11 without the capture efficiency's Delta E^v / 6 the file's slope would miss", "> 0.01 eV",
                         abs(slope_file - (f["migration_energy_v"] + binding)) > b11["tolerance"],
                         f"{abs(slope_file - (f['migration_energy_v'] + binding)):.4f}", "", "eq:Zsk, B11"))
    kt = KB * 573.0
    expected_now = alpha * (1.0 - math.exp(-f["e_f_v"] / kt) / math.exp(-binding / kt))
    report.add(cmp.Check("B11 the shrinkage rate at 573 K against alpha(m_bar) [1 - e^{-(E^f_v - E^b)/kT}]",
                         f"rel {b11['rate_tolerance']:g}", math.isclose(now_573, expected_now, rel_tol=b11["rate_tolerance"]),
                         f"{now_573:.10g}", f"{expected_now:.10g}", "eq:emission, B11"))

    # --- the stated deviation and the findings
    cmp.not_evaluated(report, "V2 at 520 requests, not 10^3 (a deviation)", "", case["v2_note"])
    for finding in case["findings"]:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key, label in expected.items():
        if not any(c.expected_failure and c.expected_failure == " ".join(label.split()) for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


def mean_field_block(name: str, word: str, conditions, schedule, settings, initial, outputs, cut_nm: float) -> list[str]:
    """One run of the mean-field driver's case file (SRCDMeanField): ``conditions`` is (T, k2gb, s, cp, qcp, mnuc),
    ``schedule`` [(G, end time)], ``settings`` (rtol, atol, max steps, max order), ``initial`` "pristine" or 43 entries."""
    init = initial if isinstance(initial, str) else " ".join(repr(float(x)) for x in initial)
    return [f"run {name}", f"options {word}", "conditions " + " ".join(repr(float(x)) for x in conditions),
            "schedule " + " ".join(f"{float(G)!r} {float(end)!r}" for G, end in schedule),
            f"settings {float(settings[0])!r} {float(settings[1])!r} {int(settings[2])} {int(settings[3])}",
            f"initial {init}", "outputs " + " ".join(repr(float(t)) for t in outputs), f"cut {float(cut_nm)!r}", "end"]


def parse_mean_field(path: Path) -> dict:
    """The driver's output: per run its times, doses, states (rows of 43), habits (N_pris, d_pris, N_bas, d_bas),
    family densities, diameters and widths (rows of 10), statistics, and the failure message if any."""
    runs, run = {}, None
    for raw in path.read_text(encoding="utf-8").splitlines():
        word, _, rest = raw.partition(" ")
        if word == "run":
            run = runs[rest] = {"t": [], "dose": [], "state": [], "habits": [], "density": [], "diameter": [],
                                "width": [], "statistics": {}, "failed": ""}
        elif word == "state":
            x = [float(v) for v in rest.split()]
            run["t"].append(x[0])
            run["dose"].append(x[1])
            run["state"].append(x[2:])
        elif word == "habits":
            run["habits"].append([float(v) for v in rest.split()[1:]])
        elif word == "families":
            x = [float(v) for v in rest.split()[1:]]
            run["density"].append(x[:10])
            run["diameter"].append(x[10:20])
            run["width"].append(x[20:30])
        elif word == "statistics":
            tokens = rest.split()
            run["statistics"] = {tokens[k]: float(tokens[k + 1]) for k in range(0, len(tokens), 2)}
        elif word == "failed":
            run["failed"] = rest
    for run in runs.values():
        for key in ("t", "dose", "state", "habits", "density", "diameter", "width"):
            run[key] = np.array(run[key], dtype=float)
    return runs


def write_variant_file(source: Path, target: Path, overrides: dict) -> None:
    """A copy of a parameter file with the named entries replaced (every name must be an entry of the file)."""
    lines, seen = [], set()
    for raw in source.read_text(encoding="utf-8").splitlines():
        key = raw.split("=", 1)[0].strip() if "=" in raw and not raw.lstrip().startswith("#") else None
        if key in overrides:
            raw = f"{key}={float(overrides[key])!r};"
            seen.add(key)
        lines.append(raw)
    missing = set(overrides) - seen
    if missing:
        raise KeyError(f"{source.name} has no entries {sorted(missing)}")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def ledger_residual(states: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """|W_s(t) - W_s(0)| / sum |terms| per snapshot and polarity (the running ledger identity of sec:ledger)."""
    total = states @ weights.T
    scale = np.abs(states[:, :, None] * weights.T[None, :, :]).sum(axis=1)
    return np.abs(total - total[0]) / np.where(scale > 0.0, scale, 1.0)


def validate_pr06(case: dict, build: Path, references: Path, out: Path) -> cmp.Report:
    import kinetics_requests as kr

    report = cmp.Report(pr=6)
    manifest, A, values = load_bundle(references / case["bundle"])
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    word, factor = case["options"], float(case["tight_factor"])
    weights = ledger_weights()
    KB = 8.617333262e-5

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    # --- the run's conditions, from the file and the bundle
    specimen, options = values["specimen"], values["options"]
    T, G, k2 = values["temperature_k"], values["dose_rate_dpa_s"], values["grain_boundary_sink_strength_m2"]
    same = (f["network_density_multiplier"] == specimen["network_density_multiplier"]
            and f["prismatic_cascade_partition"] == specimen["prismatic_cascade_partition"]
            and f["m_nuc_a"] == specimen["prismatic_nucleus_size"] and options["mobile_block"] == "integrated"
            and options["grain_boundary_sink"] == "on" and options["boundary_loop_removal"] == "off"
            and options["thermal_emission"] == "on" and options["basal_chain"] == "on"
            and options["closure"] == "smooth" and word == "010111")
    report.add(cmp.Check("the run's specimen and options are the file's and the case's", "exact", same,
                         f"s = {specimen['network_density_multiplier']!r}, cp = {specimen['prismatic_cascade_partition']!r}, "
                         f"m_nuc = {specimen['prismatic_nucleus_size']!r}", "the file's", "sec:surrogate"))
    conditions = (T, k2, f["network_density_multiplier"], f["prismatic_cascade_partition"], -1.0,
                  specimen["prismatic_nucleus_size"])
    times = A["time_s"][1:]
    schedule = [(G, values["final_dose_dpa"] / G)]
    rtol, atol = values["settings"]["rerun"]["rtol"], values["settings"]["rerun"]["atol"]
    max_steps = int(values["settings"]["rerun"]["max_steps"])
    b16 = case["b16"]
    final16 = float(b16["final_dose"])
    count16 = int(round(b16["per_decade"] * math.log10(final16 / b16["first_snapshot"])))
    doses16 = [10.0 ** (math.log10(b16["first_snapshot"]) + k / b16["per_decade"]) for k in range(count16 + 1)]
    doses16 = [d for d in doses16 if d < final16 * (1.0 - 1e-12)] + [final16]
    times16 = [d / G for d in doses16]

    lines = (mean_field_block("default", word, conditions, schedule, (rtol, atol, max_steps, 0), "pristine", times, 2.0)
             + mean_field_block("tight", word, conditions, schedule, (rtol / factor, atol / factor, max_steps, 0),
                                "pristine", times, 2.0)
             + mean_field_block("b16_manuscript", word, conditions, [(G, final16 / G)],
                                (*b16["manuscript"], max_steps, 0), "pristine", times16, 0.0)
             + mean_field_block("b16_halved", word, conditions, [(G, final16 / G)], (*b16["halved"], max_steps, 0),
                                "pristine", times16, 0.0))
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    case_file, answer_file = run_dir / "case.txt", run_dir / "mean_field.txt"
    case_file.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, parameter_file, case_file, answer_file], run_dir,
             {"case": case_file, "parameter_file": parameter_file})
    runs = parse_mean_field(answer_file)
    for name, run in runs.items():
        report.add(cmp.Check(f"{name}: CVODE reaches every output time", "the run completes", not run["failed"],
                             run["failed"] or f"{len(run['t'])} states, {int(run['statistics'].get('steps', 0))} steps",
                             "completed", "sec:slow"))
    M, Mt = runs["default"], runs["tight"]

    # --- the pristine state and the output times
    report.add(cmp.Check("the pristine state equals the run's initial state (rho_N = s rho_N^0(T))", "exact",
                         np.array_equal(M["state"][0], A["recorded_state"][0]),
                         f"rho_N = {float(M['state'][0][34])!r}", f"{float(A['recorded_state'][0][34])!r}",
                         "eq:rhoN0-group"))
    report.add(cmp.Check("output times and doses equal the run's", "exact",
                         np.array_equal(M["t"], A["time_s"]) and np.array_equal(M["dose"], A["dose_dpa"]),
                         f"{len(M['t'])} times", f"{len(A['time_s'])} times", "sec:surrogate"))

    # --- V1: tab:zry2-crystal-size, "Mean field"
    v1 = case["v1"]
    for dose in v1["doses"]:
        k = int(np.flatnonzero(np.isclose(M["dose"], dose, rtol=0.0, atol=1e-12))[0])
        Na, da, Nc, dc = M["habits"][k]
        cmp.v1_printed(report, f"N_a at {dose:g} dpa (1e22 m^-3)", Na / 1e22, v1["prismatic"][0], "tab:zry2-crystal-size")
        cmp.v1_printed(report, f"d_a at {dose:g} dpa (nm)", da * 1e9, v1["prismatic"][1], "tab:zry2-crystal-size")
        cmp.v1_printed(report, f"N_c at {dose:g} dpa (1e20 m^-3)", Nc / 1e20, v1["basal"][0], "tab:zry2-crystal-size")
        cmp.v1_printed(report, f"d_c at {dose:g} dpa (nm)", dc * 1e9, v1["basal"][1], "tab:zry2-crystal-size")

    # --- the ledger and the resets along the trajectory
    for name in ("default", "tight"):
        residual = ledger_residual(runs[name]["state"], weights)
        report.add(cmp.Check(f"{name}: the per-polarity ledger at every snapshot", f"<= {case['ledger']:g}",
                             float(residual.max()) <= case["ledger"], f"{float(residual.max()):.3g}",
                             f"<= {case['ledger']:g}", "sec:ledger, eq:inventories"))
    s = M["statistics"]
    report.add(cmp.Check("the empty-family rule along the run", "recorded", True,
                         f"{int(s['family_resets'])} resets (content {s['reset_content']:.3g}), "
                         f"{int(s['inadmissible_families'])} inadmissible evaluations, "
                         f"{int(s['rejected_calls'])} rejected right-hand sides, "
                         f"{int((M['state'] < 0.0).sum())} negative entries",
                         "AIMMS: " + ", ".join(f"{int(values['statistics']['rerun'][k])} {k}" for k in
                                               ("family_resets", "inadmissible_families", "rejected_calls")),
                         "sec:surrogate"))

    # --- V2 (the plan's decision:platform-tolerance, Overleaf e53e6dc, the author's decision of 9 December 2026):
    # against AIMMS's rerun on the platform of the comparison (manifest: Windows AMD64), |q_M - q_A| <= s_A + s_M, s_A
    # from the bundle and s_M measured here; against the recorded trajectory (macOS arm64), made on another platform,
    # |q_M - q_A| <= d_P + s_A + s_M, d_P = |q_A(record) - q_A'(rerun)| per quantity the measured difference between the
    # platforms (Overleaf e53e6dc, 915565e)
    def v2_solve(name: str, tag: str, m, m_tight, a, a_rerun, a_tight, label: str, note: str,
                 platform_difference=None) -> cmp.Check:
        m, m_tight, a, a_rerun, a_tight = (np.asarray(x, dtype=float) for x in (m, m_tight, a, a_rerun, a_tight))
        if platform_difference is None:
            bound = np.abs(a_rerun - a_tight) + np.abs(m - m_tight)
            rule, symbol = "V2: |q_M - q_A| <= s_A + s_M", "(s_A + s_M)"
        else:
            bound = (np.abs(np.asarray(platform_difference, dtype=float))
                     + np.abs(a_rerun - a_tight) + np.abs(m - m_tight))
            rule, symbol = "V2: |q_M - q_A| <= d_P + s_A + s_M (decision:platform-tolerance)", "(d_P + s_A + s_M)"
        difference = np.abs(m - a)
        passed = bool(np.all(difference <= bound))
        ratio = np.where(bound > 0.0, difference / np.where(bound > 0.0, bound, 1.0),
                         np.where(difference > 0.0, np.inf, 0.0))
        worst = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
        relative = float(np.max(difference / np.maximum(np.abs(a), 1e-300)))
        return report.add(declared(cmp.Check(
            name, rule, passed,
            f"max |M-A| / {symbol} = {float(ratio.max()):.3g} at {tuple(int(i) for i in worst)}, "
            f"{int(np.sum(difference > bound))} of {difference.size} values above; max |M-A| / |A| = {relative:.3g}",
            "<= 1", label, note), tag))

    quantities = (("the 43 entries at the 19 states", "states", "state", "state", "sec:surrogate"),
                  ("the visible loops by habit (N, d at 2 nm)", "habits", "habits", "habits", "eq:visible-observables"),
                  ("the families' number densities", "density", "density", "family_density", "eq:lognormal"),
                  ("the families' mean diameters", "diameter", "diameter", "family_diameter", "eq:radius"))
    for title, tag, mine, theirs, label in quantities:
        v2_solve(f"V2: {title}, against the recorded trajectory", f"v2_recorded_{tag}", M[mine], Mt[mine],
                 A[f"recorded_{theirs}"], A[f"rerun_{theirs}"], A[f"tight_{theirs}"], label,
                 "q_A the run's trajectory.npz (macOS arm64); d_P = |q_A - q_A'| with q_A' AIMMS's rerun on the "
                 "bundle's machine (Windows AMD64)",
                 platform_difference=np.asarray(A[f"recorded_{theirs}"], dtype=float)
                 - np.asarray(A[f"rerun_{theirs}"], dtype=float))
        v2_solve(f"V2: {title}, against AIMMS's rerun", f"v2_rerun_{tag}", M[mine], Mt[mine],
                 A[f"rerun_{theirs}"], A[f"rerun_{theirs}"], A[f"tight_{theirs}"], label,
                 "q_A AIMMS's rerun at the run's tolerances on the bundle's machine"
                 + ("; MoDELib equal to it bit for bit" if np.array_equal(M[mine], A[f"rerun_{theirs}"]) else ""))
    a_stats = values["statistics"]["rerun"]
    keys = ("steps", "rhs_evaluations", "jacobian_evaluations", "error_test_failures")
    report.add(cmp.Check("CVODE's statistics against AIMMS's rerun", "recorded", True,
                         ", ".join(f"{k} {int(s[k])}" for k in keys), ", ".join(f"{k} {int(a_stats[k])}" for k in keys),
                         "sec:slow"))

    # --- B15: the point-defect limit
    b15 = case["b15"]
    variant = out / "b15" / "point_defect_limit.txt"
    write_variant_file(parameter_file, variant, b15["overrides"])
    v = read_parameter_file(variant)
    kt = KB * b15["temperature"]
    d_v = v["d0"] * math.exp(-v["migration_energy_v"] / kt)
    d_i = v["d0"] * math.exp(-v["migration_energy_i"] / kt)
    r = (3.0 * v["omega"] / (4.0 * math.pi)) ** (1.0 / 3.0)
    beta = 4.0 * math.pi * v["a_v_i"] / v["omega"] * (d_v + d_i) * (2.0 * r)
    production = b15["displacement_rate"] * v["epsilon"]
    qa, qb = beta * d_v / d_i, d_v * b15["sink_strength"]
    c_v = (-qb + math.sqrt(qb * qb + 4.0 * qa * production)) / (2.0 * qa)
    c_i = d_v * c_v / d_i
    steady = np.zeros(PR05_STATE)
    steady[0], steady[1] = c_v, c_i
    row = kr.conditions_row(b15["temperature"], b15["displacement_rate"], 0.0, b15["sink_strength"], 1.0, False,
                            [0.0] * 4, -1.0, -1.0, -1.0)
    answer = run_lines(build / case["kinetics_executable"], variant, [kr.line("rhs", b15["options"], row, steady)],
                       out / "b15" / "rhs", {})
    derivative = np.array([float(x) for x in answer[0].split()[:PR05_STATE]])
    identity = max(abs(derivative[0]), abs(derivative[1])) / production
    report.add(cmp.Check("B15 (1): |dc_v/dt|, |dc_i/dt| at the analytic steady state, relative to G epsilon",
                         f"< {b15['identity']:g}", identity < b15["identity"], f"{identity:.3g}",
                         f"< {b15['identity']:g}", "B15, sec:surrogate"))
    others = np.delete(derivative, [0, 1, *range(35, PR05_STATE)])
    report.add(cmp.Check("B15 (1): no family, cluster or network term fires in the limit", "exact zeros",
                         bool(np.all(others == 0.0)), f"{int(np.sum(others != 0.0))} nonzero", "0", "B15"))
    outputs15 = np.logspace(0.0, math.log10(b15["end_time"]), b15["outputs"])
    lines15 = mean_field_block("b15", b15["options"], (b15["temperature"], b15["sink_strength"], 1.0, -1.0, -1.0, -1.0),
                               [(b15["displacement_rate"], b15["end_time"])], (b15["rtol"], b15["atol"], max_steps, 0),
                               [0.0] * PR05_STATE, outputs15, 0.0)
    case15, answer15 = out / "b15" / "case.txt", out / "b15" / "mean_field.txt"
    case15.write_text("\n".join(lines15) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, variant, case15, answer15], out / "b15" / "run", {"case": case15, "parameter_file": variant})
    run15 = parse_mean_field(answer15)["b15"]
    if run15["failed"]:
        report.add(cmp.Check("B15 (2): the integration completes", "completed", False, run15["failed"], "completed",
                             "B15"))
    else:
        final = run15["state"][-1]
        error = max(abs(final[0] / c_v - 1.0), abs(final[1] / c_i - 1.0))
        report.add(cmp.Check("B15 (2): the steady c_v, c_i against the analytic recombination-sink solution",
                             f"< {b15['tolerance']:g}", error < b15["tolerance"], f"{error:.3g}",
                             f"< {b15['tolerance']:g} (c_v = {c_v:.6e}, c_i = {c_i:.6e})", "B15"))
        report.add(cmp.Check("B15 (2): the clusters, families and network stay empty", "exact zeros",
                             bool(np.all(run15["state"][:, 2:35] == 0.0)),
                             f"{int(np.sum(run15['state'][:, 2:35] != 0.0))} nonzero", "0", "B15"))
        worst = 0.0
        for species, (p, rec, sink) in ((0, (35, 36, 37)), (1, (38, 39, 40))):
            worst = max(worst, abs(final[species] + final[rec] + final[sink] - final[p]) / final[p])
        report.add(cmp.Check("B15 (2): production = content + recombination + sink, per polarity", "< 1e-12",
                             worst < 1e-12, f"{worst:.3g}", "< 1e-12", "B15, sec:ledger"))
        from scipy.integrate import solve_ivp

        def two_species(t, y):
            recombination = beta * y[0] * y[1]
            return [production - recombination - qb * y[0],
                    production - recombination - d_i * b15["sink_strength"] * y[1]]

        radau = solve_ivp(two_species, (0.0, b15["end_time"]), [0.0, 0.0], method="Radau", t_eval=outputs15,
                          rtol=1e-12, atol=1e-40)
        transient = float(np.max(np.abs(run15["state"][1:, :2] / radau.y.T - 1.0))) if radau.success else math.inf
        report.add(cmp.Check("B15 (3): the transient c_v(t), c_i(t) against Radau at rtol 1e-12 (41 times)",
                             f"< {b15['transient']:g}", transient < b15["transient"], f"{transient:.3g}",
                             f"< {b15['transient']:g}", "B15",
                             f"CVODE: {int(run15['statistics']['steps'])} steps, "
                             f"{int(run15['statistics']['jacobian_evaluations'])} Jacobians"))

    # --- B16: halving the tolerances
    a16, h16 = runs["b16_manuscript"], runs["b16_halved"]
    if not (a16["failed"] or h16["failed"]):
        floor, tol = b16["density_floor"], b16["tolerance"]
        compared = (a16["density"] >= floor) & (h16["density"] >= floor)
        density_change = np.abs(h16["density"][compared] / a16["density"][compared] - 1.0)
        diameter_change = np.abs(h16["diameter"][compared] / a16["diameter"][compared] - 1.0)
        total_change = 0.0
        for families in ([0, 1, 2, 3, 4, 5], [8, 9]):
            Na, Nh = a16["density"][:, families].sum(axis=1), h16["density"][:, families].sum(axis=1)
            da = (a16["density"][:, families] * a16["diameter"][:, families]).sum(axis=1) / np.where(Na > 0.0, Na, 1.0)
            dh = (h16["density"][:, families] * h16["diameter"][:, families]).sum(axis=1) / np.where(Nh > 0.0, Nh, 1.0)
            if (Na >= floor).any():
                total_change = max(total_change, float(np.abs(Nh[Na >= floor] / Na[Na >= floor] - 1.0).max()))
            keep = (Na >= floor) & (Nh >= floor)
            if keep.any():
                total_change = max(total_change, float(np.abs(dh[keep] / da[keep] - 1.0).max()))
        report.add(cmp.Check(f"B16: a family's number density over {int(compared.sum())} (snapshot, family) pairs",
                             f"<= {tol:g}", density_change.max() <= tol, f"{density_change.max():.3g}", f"<= {tol:g}",
                             "B16"))
        report.add(cmp.Check("B16: a family's mean diameter or base edge", f"<= {tol:g}", diameter_change.max() <= tol,
                             f"{diameter_change.max():.3g}", f"<= {tol:g}", "B16"))
        report.add(cmp.Check("B16: the prismatic and basal totals", f"<= {tol:g}", total_change <= tol,
                             f"{total_change:.3g}", f"<= {tol:g}", "B16"))
        mobile = float(np.abs(h16["state"][1:, :4] / a16["state"][1:, :4] - 1.0).max())
        network = float(np.abs(h16["state"][:, 34] / a16["state"][:, 34] - 1.0).max())
        steps = (int(a16["statistics"]["steps"]), int(h16["statistics"]["steps"]))
        report.add(cmp.Check("B16: the halved tolerances take at least the manuscript's steps", "halved >= manuscript",
                             steps[1] >= steps[0], f"{steps}", "halved >= manuscript", "B16",
                             f"recorded: mobile {mobile:.3g}, network {network:.3g}"))
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key, label in expected.items():
        if not any(c.expected_failure and c.expected_failure == " ".join(label.split()) for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


# ── PR 7: the meshes ──────────────────────────────────────────────────────────────────────────────────────────────
def read_gmsh_ascii(path: Path) -> dict:
    """A Gmsh 2.2 ASCII file: node ids and coordinates, tetrahedra and triangles by their first tag (node ids)."""
    text = path.read_text(encoding="utf-8").split("\n")
    i = text.index("$Nodes")
    n = int(text[i + 1])
    table = np.array([line.split() for line in text[i + 2:i + 2 + n]], dtype=object)
    ids = table[:, 0].astype(np.int64)
    coordinates = np.array([[float(x) for x in row] for row in table[:, 1:4].tolist()])
    j = text.index("$Elements")
    m = int(text[j + 1])
    tetrahedra, regions, triangles = [], [], {}
    for line in text[j + 2:j + 2 + m]:
        w = line.split()
        kind, ntags = int(w[1]), int(w[2])
        nodes = [int(x) for x in w[3 + ntags:]]
        if kind == 4:
            tetrahedra.append(nodes)
            regions.append(int(w[3]))
        elif kind == 2:
            triangles.setdefault(int(w[3]), []).append(tuple(sorted(nodes)))
    return {"ids": ids, "coordinates": coordinates, "tetrahedra": np.array(tetrahedra, dtype=np.int64),
            "regions": np.array(regions, dtype=np.int64), "triangles": triangles}


def mesh_face_sets(mesh: dict) -> dict:
    """The face sets SRCDMeshes reports, from the file alone: triangles shared by two regions (grain boundaries), and
    the triangles of one tetrahedron on a plane of the bounding box (by the box's axis and side) or elsewhere (outer)."""
    from collections import Counter
    tets, regions = mesh["tetrahedra"], mesh["regions"]
    owners = {}
    for t, r in zip(tets.tolist(), regions.tolist()):
        for face in ((t[0], t[1], t[2]), (t[0], t[1], t[3]), (t[0], t[2], t[3]), (t[1], t[2], t[3])):
            owners.setdefault(tuple(sorted(face)), []).append(r)
    position = dict(zip(mesh["ids"].tolist(), mesh["coordinates"]))
    low, high = mesh["coordinates"].min(axis=0), mesh["coordinates"].max(axis=0)
    tolerance = 1e-9 * float((high - low).max())
    sets = {name: set() for name in ("grain_boundary", "outer", "x_min", "x_max", "y_min", "y_max", "z_min", "z_max")}
    counts = Counter(len(r) for r in owners.values())
    if set(counts) - {1, 2}:
        raise RuntimeError("a triangle of the file belongs to more than two tetrahedra")
    for face, r in owners.items():
        if len(r) == 2:
            if r[0] != r[1]:
                sets["grain_boundary"].add(face)
            continue
        name = "outer"
        for axis in range(3):
            for side, value in (("_min", low[axis]), ("_max", high[axis])):
                if name == "outer" and all(abs(position[v][axis] - value) <= tolerance for v in face):
                    name = "xyz"[axis] + side
        sets[name].add(face)
    return sets


def absorbing_count(triangles) -> int:
    """The nodes of the quadratic space on the absorbing triangles: their vertices and their unique edges."""
    vertices, edges = set(), set()
    for a, b, c in triangles:
        vertices.update((a, b, c))
        edges.update(((min(a, b), max(a, b)), (min(a, c), max(a, c)), (min(b, c), max(b, c))))
    return len(vertices) + len(edges)


def parse_srcd_meshes(stdout: str) -> dict:
    out = {"faces": {}}
    for line in stdout.splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "failed":
            raise RuntimeError("SRCDMeshes: " + line)
        if w[0] == "faces":
            out["faces"][w[1]] = int(w[2])
        elif len(w) == 2 and w[0] != "end":
            out[w[0]] = int(w[1])
    return out


def validate_pr07(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import os
    import platform
    import time
    sys.path.insert(0, str(HERE.parent / "meshes"))
    import crystal_meshes as cm
    import polycrystal_meshes as pm

    report = cmp.Report(pr=7)
    manifest, A, values = load_bundle(references / case["bundle"])
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    names = case["levels"][level]
    here = {"system": platform.system(), "machine": platform.machine()}
    same_platform = here == values["platform"]
    folders = [ROOT / case["committed_meshes"]]
    if os.environ.get(case["meshes_environment"]):
        folders.insert(0, Path(os.environ[case["meshes_environment"]]))
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    records, started = [], time.perf_counter()

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    def reported_file(entry: dict, suffix: str) -> Path | None:
        for folder in folders:
            for path in (folder / f"{entry['stem']}{suffix}", folder / entry["stem"] / f"{entry['stem']}{suffix}"):
                if path.is_file():
                    return path
        return None

    def read_with_modelib(name: str, msh: Path) -> dict:
        folder = run_dir / name
        record = run_case([executable, msh, "absorbing", folder / "mesh"], folder, {"mesh": msh})
        records.append(record)
        result = parse_srcd_meshes((folder / "stdout.txt").read_text(encoding="utf-8"))
        vertices = np.fromfile(folder / "mesh.vertices", dtype=np.dtype([("id", "<u8"), ("x", "<f8", 3)]))
        faces = {}
        for line in (folder / "mesh.faces").read_text(encoding="utf-8").splitlines():
            w = line.split()
            faces.setdefault(w[0], set()).add(tuple(sorted(int(x) for x in w[1:4])))
        return {"counts": result, "vertices": vertices, "faces": faces}

    for name in names:
        entry = values["meshes"][name]
        kind, rerun, reported = entry["kind"], entry["rerun"], entry["reported"]
        label = "sec:S-mesh"

        # --- V1/V2 on the meshes MoDELib's scripts make here
        made = out / "meshes" / name
        made.mkdir(parents=True, exist_ok=True)
        if kind == "graded":
            s = entry["spec"]
            recipe = cm.GradedCube(s["size_nm"], s["face_size_nm"], s["layer_elements"], s["far_size_nm"],
                                   s["boundary_layer_nm"], s["lambda_multiple"], s["mesh_seed"])
            result = cm.graded_cube_mesh(recipe)
            msh = cm.write_mesh(result, recipe, made)
            delivered = result["face_delivered_nm"]
            ok = abs(delivered / s["face_size_nm"] - 1.0) <= case["face_size_tolerance"]
            report.add(declared(cmp.Check(f"{name}: MoDELib's mesh delivers h_f within 3 %", "relative <= 0.03", ok,
                                          f"{delivered:.4f} nm after {len(result['attempts'])} meshes",
                                          f"{s['face_size_nm']} nm", "eq:mesh-size"), f"{name}_face_size"))
        elif kind == "tensor":
            s = entry["spec"]
            recipe = cm.TensorCube(s["size_nm"], s["face_size_nm"], s["layer_elements"], s["growth_factor"],
                                   s["far_size_nm"])
            result = cm.tensor_cube_mesh(recipe)
            msh = cm.write_mesh(result, recipe, made)
            axis = A[f"{name}_axis"]
            report.add(cmp.Check(f"{name}: the tensor axis equals AIMMS's", "exact",
                                 axis.shape == result["axis"].shape and bool(np.array_equal(axis, result["axis"])),
                                 f"{len(result['axis'])} nodes", f"{len(axis)} nodes", label))
        else:
            record_path = reported_file(entry, ".json")
            if record_path is None:
                cmp.not_evaluated(report, f"{name}: MoDELib's polycrystal mesh", label,
                                  f"the reported record {entry['stem']}.json is not in {[str(f) for f in folders]}")
                msh = None
            else:
                record = json.loads(record_path.read_text(encoding="utf-8"))
                result = pm.polycrystal_mesh(record)
                msh = pm.write_polycrystal_gmsh(made / f"{entry['stem']}.msh", result)
        if msh is not None:
            counts = {"vertices": int(len(result["vertices"])), "tetrahedra": int(len(result["tetrahedra"])),
                      "nodes_quadratic": cm.ten_node_count(result["tetrahedra"])}
            digest = sha256(msh)
            if kind == "graded" and not same_platform:
                cmp.not_evaluated(report, f"{name}: MoDELib's mesh against AIMMS's generator", label,
                                  f"Gmsh's graded meshes differ between platforms; the bundle's rerun was made on "
                                  f"{values['platform']}, this run on {here}")
            else:
                report.add(cmp.Check(f"{name}: MoDELib's mesh file against AIMMS's generator run again", "exact (SHA-256)",
                                     digest == rerun["file_sha256"], digest[:16], rerun["file_sha256"][:16], label))
                for key in ("vertices", "tetrahedra", "nodes_quadratic"):
                    report.add(cmp.Check(f"{name}: {key} of MoDELib's mesh against AIMMS's", "exact",
                                         counts[key] == rerun[key], str(counts[key]), str(rerun[key]), label))
            if kind != "graded":
                report.add(cmp.Check(f"{name}: MoDELib's mesh file against the reported file", "exact (SHA-256)",
                                     digest == entry["file_sha256"], digest[:16], entry["file_sha256"][:16], label))

        # --- the reported mesh read into MoDELib's quadratic space
        msh = reported_file(entry, ".msh")
        if msh is None or sha256(msh) != entry["file_sha256"]:
            cmp.not_evaluated(report, f"{name}: the reported mesh read by MoDELib", label,
                              f"{entry['stem']}.msh with SHA-256 {entry['file_sha256'][:16]} is not in "
                              f"{[str(f) for f in folders]} (set {case['meshes_environment']})")
            continue
        m = read_with_modelib(name, msh)
        counts = m["counts"]
        report.add(cmp.Check(f"{name}: the ten-node count of the reported mesh (V1)", "exact",
                             counts["nodes_quadratic"] == case["v1"]["nodes_quadratic"][name],
                             str(counts["nodes_quadratic"]), str(case["v1"]["nodes_quadratic"][name]),
                             "tab:zry2-crystal-size" if kind != "polycrystal" else "sec:results-polycrystal"))
        if kind == "polycrystal":
            report.add(cmp.Check(f"{name}: the tetrahedra of the reported mesh (V1)", "exact",
                                 counts["tetrahedra"] == case["v1"]["polycrystal_tetrahedra"], str(counts["tetrahedra"]),
                                 str(case["v1"]["polycrystal_tetrahedra"]), "sec:results-polycrystal"))
        for key in ("vertices", "tetrahedra", "nodes_quadratic", "free_nodes"):
            report.add(cmp.Check(f"{name}: {key} read by MoDELib against the reported run", "exact",
                                 counts[key] == reported[key], str(counts[key]), str(reported[key]), label))
        mesh = read_gmsh_ascii(msh)
        position = dict(zip(mesh["ids"].tolist(), mesh["coordinates"]))
        read = m["vertices"]
        same = (len(read) == len(position)
                and all(int(i) in position and np.array_equal(position[int(i)], x) for i, x in zip(read["id"], read["x"])))
        report.add(cmp.Check(f"{name}: every vertex read by MoDELib equals the file's", "exact (bit for bit)", same,
                             f"{len(read)} vertices", f"{len(position)} vertices", label))
        sets = mesh_face_sets(mesh)
        for set_name, triangles in sets.items():
            got = m["faces"].get(set_name, set())
            report.add(cmp.Check(f"{name}: the face set {set_name} read by MoDELib equals the file's", "exact (as sets)",
                                 got == triangles, f"{len(got)} triangles", f"{len(triangles)} triangles", label))
        if kind == "polycrystal":
            tagged = {"grain_boundary": set(mesh["triangles"].get(pm.GRAIN_BOUNDARY_TAG, [])),
                      "outer": set(mesh["triangles"].get(pm.OUTER_GRAIN_BOUNDARY_TAG, [])).union(
                          *(mesh["triangles"].get(t, []) for t in pm.OUTER_FACE_TAGS.values()))}
            for set_name, triangles in tagged.items():
                report.add(cmp.Check(f"{name}: the face set {set_name} equals the file's physical tags", "exact (as sets)",
                                     sets[set_name] == triangles, f"{len(sets[set_name])} triangles",
                                     f"{len(triangles)} triangles", label))
            report.add(cmp.Check(f"{name}: the grain-boundary faces against the mesh's record", "exact",
                                 len(sets["grain_boundary"]) == reported["grain_boundary_faces"],
                                 str(len(sets["grain_boundary"])), str(reported["grain_boundary_faces"]), label))
        absorbing = absorbing_count(set().union(*sets.values()))
        report.add(cmp.Check(f"{name}: the absorbing nodes (every face absorbing) against the file's triangles", "exact",
                             counts["absorbing_nodes"] == absorbing, str(counts["absorbing_nodes"]), str(absorbing),
                             "eq:bc"))

    from run_srcd import machine, modelib_state
    record = {"modelib": modelib_state(), "machine": machine(), "level": level, "meshes": names,
              "runs": [r["command"] for r in records], "wall_time_s": time.perf_counter() - started}
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:
        if not any(c.expected_failure for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


def parse_fast_step(path: Path) -> dict:
    """SRCDFastStep's output: per run its lines `name values...` (numbers where they parse) or `failed MESSAGE`."""
    runs, current = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "run":
            current = runs.setdefault(w[1], {"failed": ""})
        elif w[0] == "end":
            current = None
        elif w[0] == "failed":
            current["failed"] = line[len("failed "):]
        elif w[0] == "nodes":
            current.update({w[k]: int(w[k + 1]) for k in range(0, len(w), 2)})
        else:
            current[w[0]] = [float(x) for x in w[1:]]
    return runs


def read_field(path: Path, n_species: int) -> tuple[np.ndarray, np.ndarray]:
    """A field SRCDFastStep writes: per node its topology (two vertex IDs) and the species' values."""
    record = np.fromfile(path, dtype=np.dtype([("key", "<u8", 2), ("value", "<f8", n_species)]))
    return record["key"].astype(np.int64), record["value"]


def fast_step_block(name: str, kind: str, mesh: Path, scale: float, settings: list, extra: list[str] = ()) -> list[str]:
    words = ["none" if s is None or s == "none" else (s if isinstance(s, str) else repr(s)) for s in settings]
    return ([f"run {name}", f"kind {kind}", f"mesh {mesh.as_posix()} {scale!r} absorbing"] + list(extra)
            + ["settings " + " ".join(words), "end"])


def fast_step_settings(s: dict) -> list:
    """The march's fast settings (the bundle's) as SRCDFastStep's settings line."""
    if s["linear_solver"] != "two_level_gmres" or s["coarse_solver"] is not None:
        raise ValueError("the fast step's linear solver is two_level_gmres with the default coarse solver")
    return [s["tolerance"], int(s["max_iterations"]), s["floor"], s["gmres_tolerance"], int(s["gmres_restart"]),
            int(s["gmres_max_restarts"]), s["damping"], int(s["smoothing_steps"]), s["gmres_tolerance_rule"],
            s["forcing_first"], s["forcing_factor"], s["forcing_floor"], s["coarse_reuse"]]


def validate_pr08(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import platform
    sys.path.insert(0, str(HERE.parent / "meshes"))
    import crystal_meshes as cm

    report = cmp.Report(pr=8)
    manifest, A, values = load_bundle(references / case["bundle"])
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    mesh_path = ROOT / case["mesh"]
    scale = float(case["mesh_scale_m"])
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    # --- the run's conditions, from the file and the bundle
    specimen, conditions, options = values["specimen"], values["conditions"], values["options"]
    T, G = values["temperature_k"], values["dose_rate_dpa_s"]
    same = (sha256(mesh_path) == values["mesh_sha256"]
            and f["network_density_multiplier"] == specimen["network_density_multiplier"]
            and f["prismatic_cascade_partition"] == specimen["prismatic_cascade_partition"]
            and f["m_nuc_a"] == specimen["prismatic_nucleus_size"]
            and specimen["prismatic_cascade_activation_energy_ev"] is None and specimen["trap_site_density_m3"] == 0.0
            and options["grain_boundary_sink"] == "off" and options["boundary_loop_removal"] == "on"
            and options["closure"] == "smooth" and conditions["grain_boundary_sink_strength_m2"] == 0.0)
    report.add(cmp.Check("the run's mesh, specimen and options are the case's", "exact", same,
                         f"mesh {values['mesh']}, s = {specimen['network_density_multiplier']!r}, "
                         f"cp = {specimen['prismatic_cascade_partition']!r}", "the file's and the bundle's", "sec:split"))
    srcd = [f"conditions {T!r} {G!r} {f['network_density_multiplier']!r} {f['prismatic_cascade_partition']!r} "
            f"{specimen['prismatic_nucleus_size']!r}",
            f"switches {int(options['thermal_emission'] == 'on')} {int(options['basal_chain'] == 'on')}",
            "state pristine"]
    rerun_settings = fast_step_settings(values["settings"]["rerun"])
    tight_settings = fast_step_settings(values["settings"]["tight"])
    lines = (fast_step_block("seed", "srcd", mesh_path, scale, rerun_settings, srcd)
             + fast_step_block("seed_tight", "srcd", mesh_path, scale, tight_settings, srcd)
             + fast_step_block("balance", "srcd", mesh_path, scale, case["b23"]["settings"], srcd))

    # B22's unit cubes (Kuhn's six tetrahedra a box, region 1) and the 600 nm tensor cube of PR 7
    meshes = out / "meshes"
    meshes.mkdir(parents=True, exist_ok=True)
    b22 = case["b22"]
    for n in b22["divisions"]:
        axis = np.linspace(0.0, 1.0, n + 1)
        x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
        vertices = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
        index = np.arange((n + 1) ** 3).reshape(n + 1, n + 1, n + 1)
        i, j, k = (a.ravel() for a in np.meshgrid(*(np.arange(n),) * 3, indexing="ij"))
        corners = np.stack([index[i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1)] for c in range(8)], axis=1)
        tets = np.concatenate([corners[:, list(t)] for t in cm.KUHN])
        a, b, c, d = (vertices[tets[:, m]] for m in range(4))
        flip = np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a)) < 0.0
        tets[flip] = tets[flip][:, [0, 2, 1, 3]]
        cube = cm.write_gmsh(meshes / f"unit_cube_{n}.msh", vertices, tets)
        lines += fast_step_block(f"b22_{n}", "manufactured", cube, 1.0, rerun_settings[:2] + ["none"] + rerun_settings[3:])
    it = case["iterations"]
    spec = json.loads((references / "pr07_meshes" / "values.json").read_text(encoding="utf-8"))["meshes"][it["mesh"]]["spec"]
    recipe = cm.TensorCube(spec["size_nm"], spec["face_size_nm"], spec["layer_elements"], spec["growth_factor"],
                           spec["far_size_nm"])
    tensor_mesh = cm.write_mesh(cm.tensor_cube_mesh(recipe), recipe, meshes / it["mesh"])
    lines += fast_step_block("iterations", "srcd", tensor_mesh, scale, rerun_settings, srcd)

    case_file = run_dir / "case.txt"
    case_file.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    prefix = run_dir / "fast_step"
    run_case([executable, parameter_file, case_file, prefix], run_dir,
             {"case": case_file, "parameter_file": parameter_file, "mesh": mesh_path})
    runs = parse_fast_step(run_dir / "fast_step.txt")
    for name, r in runs.items():
        report.add(cmp.Check(f"{name}: the solve completes and converges", "converged",
                             not r["failed"] and r.get("converged", [0])[0] == 1.0,
                             r["failed"] or f"{int(r['newton_iterations'][0])} Newton iterations", "converged", "sec:fem"))
    M, Mt, Mb = runs["seed"], runs["seed_tight"], runs["balance"]

    # --- the cascade production and the fixed values (eq:bc) against AIMMS's march
    cmp.v2_exact(report, "the cascade production G epsilon f_m (per s), the four mobile species",
                 np.array(M["production_per_s"]), np.array(values["production_per_s"]), "sec:fem")
    cmp.v2_exact(report, "the Dirichlet values (c_v^th, 0, 0, 0)", np.array(M["dirichlet_values"]),
                 np.array(values["dirichlet_values"]), "eq:bc")
    report.add(cmp.Check("the mesh's nodes against AIMMS's (vertices and unique edges)", "exact",
                         M["nodes"] == len(A["node_weights_m3"]) and M["vertex_nodes"] == int(A["vertex_count"]),
                         f"{M['nodes']} nodes, {M['vertex_nodes']} vertices, {M['free_nodes']} free",
                         f"{len(A['node_weights_m3'])} nodes, {int(A['vertex_count'])} vertices", "sec:S-mesh"))

    # --- V1: B22
    h = np.array([runs[f"b22_{n}"]["mean_edge"][0] for n in b22["divisions"]])
    errors = np.array([runs[f"b22_{n}"]["l2_error"] for n in b22["divisions"]])
    finest = int(b22["finest"])
    for s in range(errors.shape[1]):
        order = float(np.polyfit(np.log(h[-finest:]), np.log(errors[-finest:, s]), 1)[0])
        report.add(declared(cmp.Check(
            f"B22: the relative L2 order of species {s} over the {finest} finest cubes",
            f"{b22['order']} +- {b22['order_tolerance']}", abs(order - b22["order"]) <= b22["order_tolerance"],
            f"{order:.3f} (errors {', '.join(f'{e:.3g}' for e in errors[:, s])} at h = "
            f"{', '.join(f'{x:.3g}' for x in h)})", f"{b22['order']}", "B22"), f"b22_order_{s}"))

    # --- V1: B23 (eq:balance-space)
    for r, title in ((M, "the seed"), (Mb, "the tight steady state")):
        identity = np.abs(np.array(r["all_rows"]) - np.array(r["reaction_integral"])) / np.array(r["reaction_magnitude"])
        report.add(declared(cmp.Check(
            f"B23: the row sums equal the reaction integral at {title} (sum_A N_A = 1)", f"<= {case['b23']['row_sum']:g}",
            bool(np.all(identity <= case["b23"]["row_sum"])), f"max {identity.max():.3g} of int (|r| + |g|)",
            f"{case['b23']['row_sum']:g}", "eq:balance-space"), "b23_identity"))
    flux = np.abs(np.array(Mb["boundary_reaction"]) - np.array(Mb["reaction_integral"])) / np.abs(np.array(Mb["reaction_integral"]))
    report.add(declared(cmp.Check(
        "B23: the boundary flux (the fixed rows) against the reaction integral at a tight steady state",
        f"<= {case['b23']['boundary']:g}", bool(np.all(flux <= case["b23"]["boundary"])),
        f"max {flux.max():.3g} relative", f"{case['b23']['boundary']:g}", "eq:balance-space"), "b23_boundary"))

    # --- V1: the iterations on 5e4 to 9e4 nodes
    R = runs["iterations"]
    newton, gmres = int(R["newton_iterations"][0]), [int(x) for x in R["gmres_iterations"]]
    low, high = it["gmres"]
    report.add(declared(cmp.Check(
        f"Newton's iterations on the {it['mesh']} ({R['nodes']} nodes)", f"<= {it['newton_at_most']} (about five)",
        newton <= it["newton_at_most"], str(newton), f"AIMMS's record: {it['aimms_newton']}", "sec:S-numfull"),
        "newton_iterations"))
    report.add(declared(cmp.Check(
        f"GMRES's iterations per solve on the {it['mesh']}", f"within {low} to {high}",
        all(low <= g <= high for g in gmres), ", ".join(map(str, gmres)),
        "AIMMS's record: " + ", ".join(map(str, it["aimms_gmres"])), "sec:S-numfull"), "gmres_iterations"))

    # --- V2: the seed's fields and means
    n = 4
    mesh = read_gmsh_ascii(mesh_path)
    ids = mesh["ids"]
    vcount = int(A["vertex_count"])
    keys_a = np.concatenate([np.column_stack([ids, ids]), np.sort(ids[A["edges"]], axis=1)])
    keys_m, field_m = read_field(run_dir / "fast_step_seed.field", n)
    _, field_mt = read_field(run_dir / "fast_step_seed_tight.field", n)
    order = {tuple(k): i for i, k in enumerate(keys_m.tolist())}
    try:
        position = np.array([order[tuple(k)] for k in keys_a.tolist()])
        matched = len(set(position.tolist())) == len(position) == len(keys_m)
    except KeyError:
        matched, position = False, None
    report.add(cmp.Check("every node of AIMMS's (by its vertices) is one of MoDELib's", "exact (a bijection)", matched,
                         f"{len(keys_m)} MoDELib nodes", f"{len(keys_a)} AIMMS nodes ({vcount} vertices)", "sec:S-mesh"))
    if matched:
        fm, fmt = field_m[position], field_mt[position]
        a, at = A["rerun_field"], A["tight_field"]

        def v2(name: str, tag: str, m, mt, q_a, q_rerun, q_tight, label: str, note: str, d_p=None) -> None:
            m, mt, q_a, q_rerun, q_tight = (np.asarray(x, dtype=float) for x in (m, mt, q_a, q_rerun, q_tight))
            bound = np.abs(q_rerun - q_tight) + np.abs(m - mt)
            rule, symbol = "V2: |q_M - q_A| <= s_A + s_M", "(s_A + s_M)"
            if d_p is not None:
                bound = bound + np.abs(np.asarray(d_p, dtype=float))
                rule, symbol = "V2: |q_M - q_A| <= d_P + s_A + s_M (decision:platform-tolerance)", "(d_P + s_A + s_M)"
            difference = np.abs(m - q_a)
            ratio = np.where(bound > 0.0, difference / np.where(bound > 0.0, bound, 1.0),
                             np.where(difference > 0.0, np.inf, 0.0))
            worst = np.unravel_index(int(np.argmax(ratio)), ratio.shape)
            relative = float(np.max(difference / np.maximum(np.abs(q_a), 1e-300)))
            report.add(declared(cmp.Check(
                name, rule, bool(np.all(difference <= bound)),
                f"max |M-A| / {symbol} = {float(ratio.max()):.3g} at {tuple(int(i) for i in worst)}, "
                f"{int(np.sum(difference > bound))} of {difference.size} values above; max |M-A| / |A| = {relative:.3g}",
                "<= 1", label, note), tag))

        # A field is compared as a whole, each species in the max norm over the nodes: the sensitivity of a field is
        # its largest change. A value's own change under tightening is a sample of the solves' last error, zero where
        # a code's tightened run is equal to the last bit, so value by value it is no bound between two codes that sum
        # in other orders; the count of values above it is reported in the note.
        difference = np.abs(fm - a).max(axis=0)
        bound = np.abs(a - at).max(axis=0) + np.abs(fm - fmt).max(axis=0)
        above = np.abs(fm - a) > np.abs(a - at) + np.abs(fm - fmt)
        unmeasured = (a == at) & (fm == fmt)
        report.add(declared(cmp.Check(
            "V2: the seed's nodal fields c_v, c_i, c_2i, c_3i, each species' largest difference over the nodes, against "
            "AIMMS's rerun", "V2: max |q_M - q_A| <= max s_A + max s_M, per species", bool(np.all(difference <= bound)),
            "max |M-A| / (s_A + s_M) = " + ", ".join(f"{x:.3g}" for x in difference / bound)
            + f"; max |M-A| / |A| = {float(np.max(np.abs(fm - a) / np.maximum(np.abs(a), 1e-300))):.3g}", "<= 1",
            "sec:fem",
            "q_A AIMMS's rerun of the seed's fast step on the bundle's machine, nodes matched by topology. Value by "
            f"value, {int(above.sum())} of {fm.size} values lie above their own s_A + s_M, {int((above & unmeasured).sum())} "
            f"of them where both codes' tightened runs are equal to the last bit (s = 0; {int(unmeasured.sum())} values, "
            "the fixed nodes among them), where a value's sensitivity cannot be measured"), "v2_field"))
        weights = A["node_weights_m3"]
        means = lambda field: (weights @ field) / weights.sum()  # noqa: E731
        v2("V2: the seed's volume means, against AIMMS's rerun", "v2_means_rerun", means(fm), means(fmt),
           A["rerun_means"], A["rerun_means"], A["tight_means"], "sec:fem",
           "the means by AIMMS's node weights (march_driver.volume_means)")
        v2("V2: the seed's volume means, against the run's record", "v2_means_recorded", means(fm), means(fmt),
           A["recorded_means"], A["rerun_means"], A["tight_means"], "sec:fem",
           "q_A the run's trajectory.npz, state 0 (macOS arm64); d_P = |q_A - q_A'| with q_A' AIMMS's rerun",
           d_p=A["recorded_means"] - A["rerun_means"])
    else:
        for name in ("V2: the seed's nodal fields", "V2: the seed's volume means"):
            cmp.not_evaluated(report, name, "sec:fem", "the nodes could not be matched")

    # --- the iteration counts, reported (decision:platform-tolerance: counts are reported, not required equal)
    for title, mine, theirs in (("the seed", M, values["rerun_seed"]), ("the seed, tolerances / 10", Mt, values["tight_seed"])):
        report.add(cmp.Check(
            f"{title}: Newton and GMRES iterations (reported)", "reported", True,
            f"MoDELib: {int(mine['newton_iterations'][0])} Newton, GMRES {[int(x) for x in mine['gmres_iterations']]} "
            f"({[int(x) for x in mine['gmres_calls']]} calls of Eigen's GMRES), errors "
            f"{[float(f'{e:.3g}') for e in mine['errors']]}",
            f"AIMMS: {theirs['newton_iterations']} Newton, GMRES {theirs['gmres_iterations']}, errors "
            f"{[float(f'{e:.3g}') for e in theirs['errors']]}", "sec:S-numfull"))

    from run_srcd import machine, modelib_state
    record = json.loads((run_dir / "record.json").read_text(encoding="utf-8"))
    record.update({"modelib": modelib_state(), "machine": machine(), "level": level,
                   "platform": {"system": platform.system(), "machine": platform.machine()}})
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:
        if not any(c.expected_failure for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


def parse_march(path: Path) -> dict:
    """SRCDMarch's output: per run its counts, its snapshots (dose, time, the 43 volume means, the habit totals of the
    means, the visible entries of the nodal mixture), the substeps of every interval, its records, or `failed`."""
    runs, current = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "run":
            current = runs.setdefault(w[1], {"failed": "", "snapshots": [], "substeps": []})
        elif w[0] == "end":
            current = None
        elif w[0] == "failed":
            current["failed"] = line[len("failed "):]
        elif w[0] == "nodes":
            current.update({w[k]: int(w[k + 1]) for k in range(0, len(w), 2)})
        elif w[0] == "snapshot":
            current["snapshots"].append({"index": int(w[1]), "dose": float(w[2]), "time": float(w[3])})
        elif w[0] in ("means", "mean_magnitudes", "habits", "visible"):
            current["snapshots"][-1][w[0]] = np.array([float(x) for x in w[1:]])
        elif w[0] == "substeps":
            current["substeps"].append([(int(x[:-1]), x[-1] == "f") for x in w[1:]])
        elif w[0] == "resumed_from":
            current["resumed_from"] = {"path": w[1], "snapshot": int(w[2]), "counter": int(w[4])}
        else:
            current[w[0]] = [float(x) for x in w[1:]]
    return runs


def read_march_state(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """A nodal state SRCDMarch writes: per node its topology (two vertex IDs) and its 43 entries."""
    record = np.fromfile(path, dtype=np.dtype([("key", "<u8", 2), ("value", "<f8", 43)]))
    return record["key"].astype(np.int64), record["value"]


def march_block(name: str, mesh: Path, scale: float, outer: str, conditions: list, march: list, slow: list, fast: list,
                snapshots: list, kind: str = "march", checkpoints: bool = False, resume: Path | None = None,
                states: list | None = None) -> list[str]:
    words = lambda values: " ".join(v if isinstance(v, str) else repr(v) for v in values)  # noqa: E731
    lines = [f"run {name}", f"kind {kind}", f"mesh {mesh.as_posix()} {scale!r} {outer}", "conditions " + words(conditions),
             "switches 1 1", "march " + words(march), "slow " + words(slow), "fast " + words(fast),
             "snapshots " + words(snapshots), f"checkpoints {'yes' if checkpoints else 'no'}"]
    if resume is not None:
        lines.append(f"resume {resume.as_posix()}")
    if states:
        lines.append("states " + words(states))
    return lines + ["end"]


def kuhn_cube(path: Path, n: int) -> Path:
    """The unit cube of n^3 boxes, each Kuhn's six tetrahedra (region 1), as B22's (python/srcd/meshes)."""
    import crystal_meshes as cm
    axis = np.linspace(0.0, 1.0, n + 1)
    x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
    vertices = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    index = np.arange((n + 1) ** 3).reshape(n + 1, n + 1, n + 1)
    i, j, k = (a.ravel() for a in np.meshgrid(*(np.arange(n),) * 3, indexing="ij"))
    corners = np.stack([index[i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1)] for c in range(8)], axis=1)
    tets = np.concatenate([corners[:, list(t)] for t in cm.KUHN])
    a, b, c, d = (vertices[tets[:, m]] for m in range(4))
    flip = np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a)) < 0.0
    tets[flip] = tets[flip][:, [0, 2, 1, 3]]
    return cm.write_gmsh(path, vertices, tets)


def relative_difference(a, b, above: float) -> float:
    """max |a - b| / |b| over the entries where |b| > ``above`` (AIMMS's march_cases.relative_difference)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    keep = np.abs(b) > above
    return float(np.max(np.abs(a[keep] - b[keep]) / np.abs(b[keep]))) if keep.any() else 0.0


def validate_pr09(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import platform
    sys.path.insert(0, str(HERE.parent / "meshes"))

    report = cmp.Report(pr=9)
    manifest, A, values = load_bundle(references / case["bundle"])
    seed = json.loads((references / "pr08_fast_step" / "values.json").read_text(encoding="utf-8"))
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    mesh_path, refined_path = ROOT / case["mesh"], ROOT / case["refined_mesh"]
    scale = float(case["mesh_scale_m"])
    threads = int(case.get("threads", 0))
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    meshes = out / "meshes"
    meshes.mkdir(parents=True, exist_ok=True)

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    # --- the run's conditions: the 100 nm run of PR 8's bundle (its seed), the specimen of the parameter file
    specimen = seed["specimen"]
    T, G = float(seed["temperature_k"]), float(seed["dose_rate_dpa_s"])
    same = (seed["run"] == values["run"] and sha256(mesh_path) == values["mesh_sha256"]
            and f["network_density_multiplier"] == specimen["network_density_multiplier"]
            and f["prismatic_cascade_partition"] == specimen["prismatic_cascade_partition"]
            and f["m_nuc_a"] == specimen["prismatic_nucleus_size"]
            and values["n_sub"] == 2 and values["n_fast"] == 1 and values["neighbor_averaging"] == 0.1)
    report.add(cmp.Check("the run's mesh, specimen and controls are the case's", "exact", same,
                         f"run {values['run']}, n_sub {values['n_sub']}, n_fast {values['n_fast']}, theta "
                         f"{values['neighbor_averaging']}", "the file's and the bundles'", "sec:split"))
    conditions = [T, G, f["network_density_multiplier"], f["prismatic_cascade_partition"], specimen["prismatic_nucleus_size"], 0.0]
    snapshot_doses = [float(d) for d in A["doses_dpa"][1:]]

    def slow_of(s: dict) -> list:
        return [s["rtol"], s["atol"], int(s["max_steps"])]

    def fast_of(s: dict) -> list:
        return [s["tolerance"], s["forcing_first"], s["forcing_factor"], s["forcing_floor"]]

    rerun, tight = values["rerun"]["settings"], values["tight"]["settings"]
    march100 = [int(values["n_sub"]), int(values["n_fast"]), values["neighbor_averaging"], 1e-8, threads, "warm"]
    lines = march_block("cube_100nm", mesh_path, scale, "absorbing", conditions, march100, slow_of(rerun["slow"]),
                        fast_of(rerun["fast"]), snapshot_doses)
    if level == "full":
        lines += march_block("cube_100nm_tight", mesh_path, scale, "absorbing", conditions, march100, slow_of(tight["slow"]),
                             fast_of(tight["fast"]), snapshot_doses)
        refined = case["refined"]
        lines += march_block("cube_100nm_refined", refined_path, scale, "absorbing", conditions,
                             [int(refined["n_sub"])] + march100[1:], slow_of(rerun["slow"]), fast_of(rerun["fast"]),
                             snapshot_doses)

    # --- AIMMS's gates on the unit cubes (200 nm), the Harte parameter file
    unit = case["unit_cube"]
    edge = float(unit["edge_m"])
    cubes = {n: kuhn_cube(meshes / f"unit_cube_{n}.msh", n) for n in sorted({int(unit["divisions"]), *case["b28"]["divisions"]})}
    cube = cubes[int(unit["divisions"])]
    slow_default, fast_default = slow_of(rerun["slow"]), fast_of(rerun["fast"])
    closed = conditions[:-1]
    b24, b25, b26, b27, b28 = (case[k] for k in ("b24", "b25", "b26", "b27", "b28"))
    lines += march_block("b24_whole", cube, edge, "absorbing", conditions, [b24["n_sub"], b24["n_fast"], 0.1, 1e-8, threads, "warm"],
                         slow_default, fast_default, b24["doses"], checkpoints=True, states=b24["doses"])
    b25_slow = [b25["rtol"], slow_default[1], slow_default[2]]
    lines += march_block("b25_march", cube, edge, "reflecting", closed + [b25["sink_m2"]], [b25["n_sub"], 1, 0.1, 1e-8, threads, "warm"],
                         b25_slow, fast_default, b25["doses"], states=b25["doses"])
    lines += march_block("b25_point", cube, edge, "reflecting", closed + [b25["sink_m2"]], [b25["n_sub"], 1, 0.1, 1e-8, threads, "warm"],
                         b25_slow, fast_default, b25["doses"], kind="construction", states=b25["doses"])
    for start in ("warm", "cold"):
        lines += march_block(f"b26_absorbing_{start}", cube, edge, "absorbing", conditions,
                             [b26["n_sub"], b26["n_fast"], 0.1, 1e-8, threads, start], slow_default, fast_default, b26["doses"])
    lines += march_block("b26_closed_warm", cube, edge, "reflecting", closed + [b25["sink_m2"]],
                         [b26["n_sub"], b26["n_fast"], 0.1, 1e-8, threads, "warm"], slow_default, fast_default, b26["doses"])
    b27_slow = [b27["rtol"], slow_default[1], slow_default[2]]
    b27_runs = [(b27["n_sub"], n) for n in b27["n_fast"]] + [(n, 1) for n in b27["substeps"] if n != b27["n_sub"]]
    for outer, extra in (("reflecting", [b25["sink_m2"]]), ("absorbing", [0.0])):
        for n_sub, n_fast in b27_runs:
            lines += march_block(f"b27_{outer}_{n_sub}_{n_fast}", cube, edge, outer, closed + extra,
                                 [n_sub, n_fast, 0.1, 1e-8, threads, "warm"], b27_slow, fast_default, b27["doses"],
                                 states=b27["doses"])
    for n in b28["divisions"]:
        lines += march_block(f"b28_{n}", cubes[n], edge, "absorbing", conditions,
                             [b28["n_sub"], b28["n_fast"], 0.1, 1e-8, threads, "warm"], slow_default, fast_default, b28["doses"])

    case_file = run_dir / "case.txt"
    case_file.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    prefix = run_dir / "march"
    run_case([executable, parameter_file, case_file, prefix], run_dir,
             {"case": case_file, "parameter_file": parameter_file, "mesh": mesh_path, "refined_mesh": refined_path})
    runs = parse_march(run_dir / "march.txt")

    # B24's restarts, a second and third execution: from the first snapshot's checkpoint (bit for bit), with another
    # parameter set and at a time that is no snapshot (both refused)
    checkpoint = run_dir / "march_b24_whole_checkpoint_1.bin"
    resume_dir = run_dir / "resume"
    b24_march = [b24["n_sub"], b24["n_fast"], 0.1, 1e-8, threads, "warm"]
    resume_lines = (march_block("b24_resumed", cube, edge, "absorbing", conditions, b24_march, slow_default, fast_default,
                                b24["doses"], resume=checkpoint, states=b24["doses"])
                    + march_block("b24_not_a_snapshot", cube, edge, "absorbing", conditions, b24_march, slow_default,
                                  fast_default, [0.5 * (b24["doses"][0] + b24["doses"][1]), b24["doses"][-1]], resume=checkpoint))
    resume_dir.mkdir(parents=True, exist_ok=True)
    (resume_dir / "case.txt").write_text("\n".join(resume_lines) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, parameter_file, resume_dir / "case.txt", resume_dir / "march"], resume_dir,
             {"case": resume_dir / "case.txt", "parameter_file": parameter_file, "checkpoint": checkpoint})
    variant_file = resume_dir / "variant_parameters.txt"
    write_variant_file(parameter_file, variant_file, b24["variant"])
    other_lines = march_block("b24_other_parameters", cube, edge, "absorbing", conditions, b24_march, slow_default,
                              fast_default, b24["doses"], resume=checkpoint)
    (resume_dir / "case_other.txt").write_text("\n".join(other_lines) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, variant_file, resume_dir / "case_other.txt", resume_dir / "other"], resume_dir / "other_run",
             {"case": resume_dir / "case_other.txt", "parameter_file": variant_file, "checkpoint": checkpoint})
    runs.update(parse_march(resume_dir / "march.txt"))
    runs.update(parse_march(resume_dir / "other.txt"))

    refusals = ("b24_not_a_snapshot", "b24_other_parameters")
    for name, r in runs.items():
        if name in refusals:
            continue
        report.add(cmp.Check(f"{name}: the march completes", "completes, no node failed", not r["failed"]
                             and not any(r.get("slow_failed", [0])), r["failed"] or
                             f"{len(r['snapshots'])} snapshots, {r.get('nodes')} nodes", "completes", "sec:S-robust"))

    # --- the face-distance index (P14's d(x), copied from AIMMS) against the loop over every absorbing triangle
    checked = {name: r["distance_check"] for name, r in runs.items() if "distance_check" in r}
    report.add(cmp.Check(
        "the face-distance index equals the loop over every absorbing face at every node", "exact",
        bool(checked) and all(c[0] == 0.0 for c in checked.values()),
        f"largest difference {max(c[0] for c in checked.values()) if checked else float('nan'):.3g} m over {len(checked)} "
        f"absorbing runs (largest distance {max(c[1] for c in checked.values()) if checked else float('nan'):.3g} m)",
        "0", "eq:gate-removal", "SRCDFaceDistance.h, copied from AIMMS's face_distance_index.hpp"))

    # --- V1: the 100 nm column of tab:zry2-crystal-size
    M = runs["cube_100nm"]
    def at_dose(snapshots: list, dose: float):
        """The snapshot at a dose, matched to 1e-9 relative (a dose printed as 15.8 is written 15.800000000000001)."""
        found = [s for s in snapshots if abs(s["dose"] - dose) <= 1e-9 * abs(dose)]
        return found[0] if found else None

    by_dose = {float(d): at_dose(M["snapshots"], float(d)) for d in list(case["table"]) + list(case["refined"]["doses"])}
    for dose_text, ((na, da), (nc, dc)) in case["table"].items():
        s = by_dose.get(float(dose_text))
        if s is None:
            cmp.not_evaluated(report, f"tab:zry2-crystal-size at {dose_text} dpa", "tab:zry2-crystal-size", "no snapshot")
            continue
        v = s["visible"]
        for name, value, printed in (("N_a (1e22 m^-3)", v[0] / 1e22, na), ("d_a (nm)", v[1] * 1e9, da),
                                     ("N_c (1e20 m^-3)", v[2] / 1e20, nc), ("d_c (nm)", v[3] * 1e9, dc)):
            check = cmp.v1_printed(report, f"the 100 nm cube at {dose_text} dpa: {name}", value, printed,
                                   "tab:zry2-crystal-size",
                                   "visible counts at the 2 nm cut of the nodal mixture (eq:mixture) over the whole crystal")
            declared(check, f"table_{dose_text}_{name.split()[0]}")

    # the march's record against AIMMS's rerun (counts reported; the deduplication's groups)
    report.add(cmp.Check(
        "the 100 nm march: fast and slow steps, nodes integrated per slow step (reported)", "reported", True,
        f"MoDELib: {int(M['counters'][1])} fast, {int(M['counters'][2])} slow steps; integrated "
        f"{int(M['slow_integrated'][0])} then {int(M['slow_integrated'][1])}; Newton {[int(x) for x in M['fast_newton']]}; "
        f"wall {M['wall_s'][0]:.0f} s on {int(M['threads'][0])} threads",
        f"AIMMS's rerun: {values['rerun']['fast_steps']} fast, {values['rerun']['slow_steps']} slow; integrated "
        f"{values['rerun']['integrated'][0]} then {values['rerun']['integrated'][1]}; Newton {values['rerun']['newton']}; "
        f"the record {values['recorded']['wall_s']:.0f} s (macOS arm64, 1 thread)", "sec:S-split"))

    if level == "full":
        R = runs["cube_100nm_refined"]
        rd = {float(d): at_dose(R["snapshots"], float(d)) for d in case["refined"]["doses"]}
        worst = 0.0
        for dose in case["refined"]["doses"]:
            a, b = by_dose[float(dose)]["visible"], rd[float(dose)]["visible"]
            worst = max(worst, float(np.max(np.abs(b - a) / np.abs(a))))
        report.add(declared(cmp.Check(
            f"the refined 100 nm calculation ({R['nodes']} nodes, {case['refined']['n_sub']} substeps) against the 100 nm one",
            f"< {case['refined']['bound']:g} relative, N and d of both habits at {case['refined']['doses']} dpa",
            worst < case["refined"]["bound"], f"max {worst:.3g}", "less than 1 %", "tab:zry2-crystal-size",
            "the text of sec:results-single-crystal; AIMMS's own refined record is reported in the V2 notes"), "refined"))
    else:
        cmp.not_evaluated(report, "the refined 100 nm calculation (12,549 nodes, four substeps)", "tab:zry2-crystal-size",
                          "full level")

    # --- V1: B24, restart
    W, Rs = runs["b24_whole"], runs["b24_resumed"]
    keys_w, state_w = read_march_state(run_dir / f"march_b24_whole_{len(b24['doses'])}.state")
    keys_r, state_r = read_march_state(resume_dir / f"march_b24_resumed_{len(b24['doses'])}.state")
    report.add(declared(cmp.Check(
        "B24: the march resumed from its first snapshot's checkpoint reproduces the whole march", "bit for bit",
        state_w.tobytes() == state_r.tobytes() and np.array_equal(keys_w, keys_r)
        and [s["means"].tobytes() for s in W["snapshots"][1:]] == [s["means"].tobytes() for s in Rs["snapshots"]],
        f"final nodal states {'equal' if state_w.tobytes() == state_r.tobytes() else 'differ'}; resumed at snapshot "
        f"{Rs.get('resumed_from', {}).get('snapshot')}, counter {Rs.get('resumed_from', {}).get('counter')}",
        "equal to the last bit", "B24"), "b24_restart"))
    cadence = [f for interval in W["substeps"] for _, f in interval]
    report.add(declared(cmp.Check(
        "B24: the cadence over the restart (n_sub 2, n_fast 2: a fast step every other substep, the counter carried)",
        "exact", cadence == [True, False] * len(b24["doses"]) and W["substeps"][1:] == Rs["substeps"]
        and W["counters"] == Rs["counters"], f"whole {W['substeps']}, resumed {Rs['substeps']}",
        "the resumed substeps the whole march's last two intervals", "B24"), "b24_cadence"))
    for name, needle in (("b24_other_parameters", "identity"), ("b24_not_a_snapshot", "not a snapshot")):
        r = runs[name]
        report.add(declared(cmp.Check(f"B24: a restart {'with another parameter set' if 'other' in name else 'at a time that is no snapshot'} is refused",
                                      "refused", bool(r["failed"]) and needle in r["failed"], r["failed"] or "not refused",
                                      "refused", "B24"), name))

    # --- V1: B25, the closed crystal against the point
    P, Q = runs["b25_march"], runs["b25_point"]
    differences = []
    for k in range(1, len(b25["doses"]) + 1):
        _, march_state = read_march_state(run_dir / f"march_b25_march_{k}.state")
        _, point_state = read_march_state(run_dir / f"march_b25_point_{k}.state")
        differences.append(relative_difference(march_state[0], point_state[0], b25["compared_above"]))
        spread = float(np.max(np.abs(march_state - march_state[0])))
    report.add(declared(cmp.Check(
        "B25: the uniform closed crystal with k^2_gb reproduces the material point (node 0 at each snapshot)",
        f"<= {b25['gate']:g} relative, entries above {b25['compared_above']:g}", max(differences) <= b25["gate"],
        ", ".join(f"{d:.3g}" for d in differences), f"{b25['gate']:g}", "B25",
        f"CVODE at rtol {b25['rtol']:g}; the nodes' largest spread {spread:.3g}; one case per slow step: "
        f"{all(int(x) == 1 for x in P['slow_integrated'])}"), "b25"))
    report.add(declared(cmp.Check("B25: the closed crystal stays uniform (one case per slow step)", "exact",
                                  all(int(x) == 1 for x in P["slow_integrated"]),
                                  str([int(x) for x in P["slow_integrated"]]), "1 each", "B25"), "b25_uniform"))

    # --- V1: B26, the warm start
    warm, cold, closed_warm = runs["b26_absorbing_warm"], runs["b26_absorbing_cold"], runs["b26_closed_warm"]
    for title, r, compare in (("absorbing", warm, cold), ("closed", closed_warm, None)):
        newton = np.array(r["fast_newton"])
        ok = newton.mean() <= b26["mean_newton"]
        if compare is not None:
            ok = ok and newton.mean() < np.mean(compare["fast_newton"]) and newton[1:].mean() < np.mean(compare["fast_newton"][1:])
        report.add(declared(cmp.Check(
            f"B26 ({title}): the warm start's mean Newton iterations per fast solve",
            f"<= {b26['mean_newton']}" + (" and fewer than cold" if compare is not None else ""), ok,
            f"warm {newton.mean():.3g} ({[int(x) for x in newton]})"
            + (f"; cold {np.mean(compare['fast_newton']):.3g} ({[int(x) for x in compare['fast_newton']]})" if compare else ""),
            f"<= {b26['mean_newton']}", "B26", "a closed crystal has no pure-diffusion start, so no cold baseline"
            if compare is None else ""), f"b26_{title}"))

    # --- V1: B27, the splitting order in n_fast at n_sub fixed
    band = (2.0 ** (1 - b27["order_band"]), 2.0 ** (1 + b27["order_band"]))
    for outer in ("reflecting", "absorbing"):
        def states(n_sub: int, n_fast: int) -> np.ndarray:
            return np.array([read_march_state(run_dir / f"march_b27_{outer}_{n_sub}_{n_fast}_{k}.state")[1]
                             for k in range(1, len(b27["doses"]) + 1)])
        u = {n: states(b27["n_sub"], n) for n in b27["n_fast"]}
        coarse, middle, fine = (u[n] for n in b27["n_fast"])
        ratios = [relative_difference(coarse[k], middle[k], b27["compared_above"])
                  / relative_difference(middle[k], fine[k], b27["compared_above"]) for k in range(len(b27["doses"]))]
        s = {n: (states(n, 1) if n != b27["n_sub"] else u[1]) for n in b27["substeps"]}
        sa, sb, sc = (s[n] for n in b27["substeps"])
        against = [relative_difference(sa[k], sc[k], b27["compared_above"])
                   / relative_difference(sb[k], sc[k], b27["compared_above"]) for k in range(len(b27["doses"]))]
        gated = outer == "reflecting"
        check = cmp.Check(
            f"B27 ({'closed' if gated else 'absorbing, recorded'} crystal): the splitting error's ratio between the "
            f"cadences n_fast = {b27['n_fast']} at n_sub = {b27['n_sub']}, per snapshot",
            f"2^p within [{band[0]:.2f}, {band[1]:.2f}] (order 1 +- {b27['order_band']})" if gated else "reported",
            all(band[0] <= r <= band[1] for r in ratios) if gated else True,
            "ratios " + ", ".join(f"{r:.3f}" for r in ratios) + "; orders " + ", ".join(f"{np.log2(r):.3f}" for r in ratios),
            "2", "B27", f"CVODE at rtol {b27['rtol']:g}, entries above {b27['compared_above']:g}; in the substep count "
            f"(n_sub {b27['substeps']} at n_fast 1) |u(2) - u(8)| / |u(4) - u(8)| = " + ", ".join(f"{r:.3f}" for r in against))
        report.add(declared(check, f"b27_{outer}"))

    # --- V1: B28, mesh convergence
    finest = [runs[f"b28_{n}"]["snapshots"][-1]["habits"] for n in b28["divisions"][-2:]]
    change = np.abs(finest[1] - finest[0]) / np.abs(finest[1])
    report.add(declared(cmp.Check(
        f"B28: the a-loop and c-loop densities and diameters of the two finest cubes ({b28['divisions'][-2:]} boxes an "
        f"edge) at {b28['doses'][-1]:g} dpa", f"within {b28['bound']:g} relative", bool(np.all(change <= b28["bound"])),
        "N_a, d_a, N_c, d_c: " + ", ".join(f"{c:.3g}" for c in change), f"{b28['bound']:g}", "B28",
        "the volume means' families (AIMMS's habit_totals), every loop; nodes " +
        ", ".join(str(runs[f'b28_{n}']['nodes']) for n in b28["divisions"])), "b28"))

    # --- V2: the 100 nm trajectory against AIMMS's rerun and the run's record
    if level == "full":
        Mt = runs["cube_100nm_tight"]
        m = np.array([s["means"] for s in M["snapshots"]])
        mt = np.array([s["means"] for s in Mt["snapshots"]])
        vis = np.array([s["visible"] for s in M["snapshots"][1:]])
        vist = np.array([s["visible"] for s in Mt["snapshots"][1:]])

        n_nodes = int(M["nodes"])
        rounding = 2.0 * (n_nodes - 1) * 2.0 ** -53      # two codes' sums over the nodes, each within (n - 1) u sum |terms|
        magnitudes = np.array([s["mean_magnitudes"] for s in M["snapshots"]])

        def v2(name: str, tag: str, q_m, q_mt, q_a, q_rerun, q_tight, floor, note: str, d_p=None) -> None:
            """Per quantity, its largest difference over the doses against its largest sensitivities (PR 8's rule for a
            field, decision of 2026-12-09: the largest difference), with the rounding of the sums over the nodes."""
            q_m, q_mt, q_a, q_rerun, q_tight = (np.asarray(x, dtype=float) for x in (q_m, q_mt, q_a, q_rerun, q_tight))
            difference = np.abs(q_m - q_a).max(axis=0)
            bound = np.abs(q_rerun - q_tight).max(axis=0) + np.abs(q_m - q_mt).max(axis=0) + np.asarray(floor).max(axis=0)
            rule, symbol = "V2: max |q_M - q_A| <= max s_A + max s_M + r, per quantity", "(s_A + s_M + r)"
            if d_p is not None:
                bound = bound + np.abs(np.asarray(d_p, dtype=float)).max(axis=0)
                rule = "V2: max |q_M - q_A| <= max d_P + max s_A + max s_M + r, per quantity (decision:platform-tolerance)"
                symbol = "(d_P + s_A + s_M + r)"
            ratio = np.where(bound > 0.0, difference / np.where(bound > 0.0, bound, 1.0),
                             np.where(difference > 0.0, np.inf, 0.0))
            worst = int(np.argmax(ratio))
            full = np.abs(q_m - q_a)
            relative = float(np.max(np.where(np.abs(q_a) > 0.0, full / np.where(np.abs(q_a) > 0.0, np.abs(q_a), 1.0), 0.0)))
            report.add(declared(cmp.Check(
                name, rule, bool(np.all(difference <= bound)),
                f"max |M-A| / {symbol} = {float(ratio.max()):.3g} (quantity {worst}), {int(np.sum(difference > bound))} of "
                f"{difference.size} quantities above; max |M-A| / |A| over every value = {relative:.3g}",
                "<= 1", "sec:split", note + f"; r = 2 (n - 1) u times the sum's magnitude, n = {n_nodes} nodes, u = 2^-53"),
                tag))

        v2("V2: the visible entries N_a, d_a, N_c, d_c at the 18 doses, against AIMMS's rerun", "v2_visible_rerun",
           vis, vist, A["rerun_visible"][1:], A["rerun_visible"][1:], A["tight_visible"][1:], 2.0 * rounding * np.abs(vis),
           "q_A AIMMS's rerun of the reported run at 908940e on the bundle's machine")
        v2("V2: the visible entries at the 18 doses, against the run's record", "v2_visible_recorded", vis, vist,
           A["recorded_visible"], A["rerun_visible"][1:], A["tight_visible"][1:], 2.0 * rounding * np.abs(vis),
           "q_A the run's checkpoints (macOS arm64); d_P = |q_A - q_A'| with q_A' AIMMS's rerun; AIMMS's refined record "
           "at 14.5 dpa: " + ", ".join(f"{x:.4g}" for x in A["refined_recorded_visible"][13]),
           d_p=A["recorded_visible"] - A["rerun_visible"][1:])
        # the volume means: the entries a march carries, the accumulators (reset each interval) and the ledgers included
        v2("V2: the volume means (43 entries) at the 19 doses, against AIMMS's rerun", "v2_means_rerun", m, mt,
           A["rerun_means"], A["rerun_means"], A["tight_means"], rounding * magnitudes,
           "the means by the shape functions' exact integrals")
        v2("V2: the volume means at the 19 doses, against the run's record", "v2_means_recorded", m, mt,
           A["recorded_means"], A["rerun_means"], A["tight_means"], rounding * magnitudes,
           "d_P = |q_A - q_A'| with q_A' AIMMS's rerun",
           d_p=A["recorded_means"] - A["rerun_means"])
    else:
        cmp.not_evaluated(report, "V2: the 100 nm trajectory against AIMMS's rerun and record", "sec:split",
                          "full level (the tightened march, s_M, takes some ten minutes)")

    from run_srcd import machine, modelib_state
    record = json.loads((run_dir / "record.json").read_text(encoding="utf-8"))
    record.update({"modelib": modelib_state(), "machine": machine(), "level": level,
                   "platform": {"system": platform.system(), "machine": platform.machine()}})
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:
        if not any(c.expected_failure for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


def parse_measures(path: Path) -> dict:
    """SRCDMarch's kind `measures` output: per run, per snapshot its dose and the regions (`whole`, `interior`, the
    shells keyed (tag, low, high)), each [fraction, nodes, N_a, d_a, N_c, d_c], `interior_means` and eq:mixture's
    entries keyed (region, family)."""
    runs, current, mixture = {}, None, None
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "run":
            current = runs.setdefault(w[1], {"failed": "", "snapshots": []})
        elif w[0] == "end":
            current = None
        elif w[0] == "failed":
            current["failed"] = line[len("failed "):]
        elif w[0] == "snapshot":
            current["snapshots"].append({"dose": float(w[2]), "shells": {}, "mixtures": {}})
        elif w[0] in ("whole", "interior"):
            current["snapshots"][-1][w[0]] = np.array([float(x) for x in w[1:]])
        elif w[0] in ("shell", "prism_shell", "basal_shell"):
            current["snapshots"][-1]["shells"][(w[0], float(w[1]), float(w[2]))] = np.array([float(x) for x in w[3:]])
        elif w[0] == "interior_means":
            current["snapshots"][-1]["interior_means"] = np.array([float(x) for x in w[1:]])
        elif w[0] == "mixture":
            mixture = current["snapshots"][-1]["mixtures"][(w[1], w[2])] = {
                "total": float(w[3]), "nodes": int(w[4]), "populated": int(w[5])}
        elif w[0].startswith("mixture_"):
            mixture[w[0][len("mixture_"):]] = np.array([float(x) for x in w[1:]])
        elif w[0] == "nodes":
            current.update({w[k]: int(w[k + 1]) for k in range(0, len(w), 2)})
        elif w[0].startswith("profile"):
            continue
        else:
            current[w[0]] = [float(x) for x in w[1:]]
    return runs


def measures_block(name: str, mesh: Path, scale: float, conditions: list, march: list, slow: list, fast: list,
                   doses: list, states: list, layer: float, shells: list, mixtures: list) -> list[str]:
    words = lambda values: " ".join(v if isinstance(v, str) else repr(v) for v in values)  # noqa: E731
    return [f"run {name}", "kind measures", f"mesh {mesh.as_posix()} {scale!r} absorbing", "conditions " + words(conditions),
            "switches 1 1", "march " + words(march), "slow " + words(slow), "fast " + words(fast),
            "snapshots " + words(doses), "inputs " + " ".join(Path(s).as_posix() for s in states), f"layer {layer!r}",
            "shells " + words(shells), "mixtures " + words(mixtures), "end"]


def comparable(lines: list[str]) -> list[str]:
    """A march block's text without what does not change its march: the thread count (the fifth word of `march`; B24's
    note), the `layer` line (an output only) and the mesh's folder (the file is held to its SHA-256 separately)."""
    kept = []
    for line in lines:
        w = line.split()
        if w and w[0] == "layer":
            continue
        if w and w[0] == "march":
            line = " ".join(w[:5] + w[6:])
        elif w and w[0] == "mesh":
            line = " ".join([w[0], Path(w[1]).name] + w[2:])
        kept.append(line)
    return kept


def validate_pr10(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import os
    import platform
    import shutil

    report = cmp.Report(pr=10)
    manifest, A, values = load_bundle(references / case["bundle"])
    # the measured platform difference of the runs whose records were made on another platform (decision:platform-tolerance)
    _, P, platform_values = load_bundle(references / case["platform_bundle"])
    seed = json.loads((references / "pr08_fast_step" / "values.json").read_text(encoding="utf-8"))
    nine = np.load(references / "pr09_march" / "arrays.npz")
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    scale, threads = float(case["mesh_scale_m"]), int(case.get("threads", 0))
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    layer, shells = float(case["layer_nm"]), [float(x) for x in case["shells_nm"]]
    text = case["text"]

    used: set[str] = set()     # the expected failures that named a check (V2's run only at the full level)

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            used.add(tag)
            cmp.expect_failure(check, expected[tag])
        return check

    # --- the meshes: the 100 nm cube is committed; the others are the reported files (PR 7), held to the bundle's hashes
    folders = [Path(os.environ[case["meshes_environment"]])] if os.environ.get(case["meshes_environment"]) else []
    meshes = {}
    for tag, name in case["meshes"].items():
        # the repository's copy first, then the reported folders: a checkout that turns LF into CRLF changes the hash
        found = [c for c in [ROOT / name] + [d / Path(name).name for d in folders]
                 if c.exists() and sha256(c) == values["runs"][tag]["mesh_sha256"]]
        if found:
            meshes[tag] = found[0]
    wanted = ["100", "300", "1500", "600_tensor"] + (["600"] if level == "full" else [])
    missing = [t for t in wanted if t not in meshes]
    report.add(cmp.Check("the reported meshes are found and are the files AIMMS's runs read", "SHA-256 equal",
                         not missing, f"missing or different: {missing}" if missing else f"{len(meshes)} meshes",
                         "every mesh of the level", "sec:S-mesh",
                         f"set {case['meshes_environment']} to a folder holding them (PR 7)"))
    if missing:
        report.manifest = manifest
        return report

    # --- the conditions and controls: PR 9's (the runs' n_sub 2, n_fast 1, theta 0.1, warm start, the reruns' settings)
    specimen = seed["specimen"]
    nine_values = json.loads((references / "pr09_march" / "values.json").read_text(encoding="utf-8"))
    conditions = [float(seed["temperature_k"]), float(seed["dose_rate_dpa_s"]), f["network_density_multiplier"],
                  f["prismatic_cascade_partition"], specimen["prismatic_nucleus_size"], 0.0]
    for tag, r in values["runs"].items():
        m = r["configuration"]["MARCH"]
        same = (int(r["n_sub"]) == 2 and int(m.get("n_fast", 1)) == 1)
        report.add(cmp.Check(f"AIMMS's {tag} nm run: the controls of PR 9's march", "n_sub 2, n_fast 1", same,
                             f"n_sub {r['n_sub']}, MARCH {m}", "PR 9's", "sec:split"))
    rerun = nine_values["rerun"]["settings"]
    slow = [rerun["slow"]["rtol"], rerun["slow"]["atol"], int(rerun["slow"]["max_steps"])]
    fast = [rerun["fast"]["tolerance"], rerun["fast"]["forcing_first"], rerun["fast"]["forcing_factor"],
            rerun["fast"]["forcing_floor"]]
    march = [2, 1, 0.1, 1e-8, threads, "warm"]
    doses = [float(d) for d in nine["doses_dpa"][1:]]
    states = [d for d in doses if any(abs(d - s) <= 1e-9 * s for s in case["state_doses"])]

    # --- the marches: one execution each, reused from the environment's folder when its block's text is this one's
    reuse = Path(os.environ[case["reuse_environment"]]) if os.environ.get(case["reuse_environment"]) else None
    marched, reused = {}, {}
    full_runs = ["100"] + (["300", "600", "1500", "600_tensor"] if level == "full" else [])
    for tag in full_runs:
        name = f"cube_{tag}nm" if "_" not in tag else "cube_600nm_tensor"
        folder = run_dir / name
        lines = march_block(name, meshes[tag], scale, "absorbing", conditions, march, slow, fast, doses,
                            checkpoints=True, states=states)
        lines.insert(-1, f"layer {layer!r}")
        old = reuse / name if reuse is not None else None
        if old is not None and (old / "case.txt").exists() and comparable(
                (old / "case.txt").read_text(encoding="utf-8").splitlines()) == comparable(lines):
            folder = old
            reused[tag] = {"folder": str(old), "record": json.loads((old / "record.json").read_text(encoding="utf-8"))
                           if (old / "record.json").exists() else None}
        else:
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
            run_case([executable, parameter_file, folder / "case.txt", folder / "march"], folder,
                     {"case": folder / "case.txt", "parameter_file": parameter_file, "mesh": meshes[tag]})
        marched[tag] = (folder, parse_march(folder / "march.txt")[name], name)

    # the interior fraction of the meshes not marched at this level: a march to the first snapshot
    first = {}
    if level == "quick":
        lines = []
        for tag in ("300", "1500", "600_tensor"):
            block = march_block(f"first_{tag}", meshes[tag], scale, "absorbing", conditions, march, slow, fast, doses[:1])
            block.insert(-1, f"layer {layer!r}")
            lines += block
        folder = run_dir / "first_snapshot"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, folder / "case.txt", folder / "march"], folder, {"case": folder / "case.txt"})
        for line in (folder / "march.txt").read_text(encoding="utf-8").splitlines():
            w = line.split()
            if w and w[0] == "run":
                current = w[1].split("_", 1)[1]
            elif w and w[0] == "interior_means":
                first.setdefault(current, float(w[1]))

    # --- the measures of every marched run's states
    measured = {}
    for tag, (folder, M, name) in marched.items():
        files = [folder / f"march_{name}_{doses.index(d) + 1}.state" for d in states]
        mdir = run_dir / f"measures_{name}"
        mdir.mkdir(parents=True, exist_ok=True)
        lines = measures_block(name, meshes[tag], scale, conditions, march, slow, fast, states, files, layer, shells,
                               [states[-1]])
        (mdir / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, mdir / "case.txt", mdir / "measures"], mdir,
                 {"case": mdir / "case.txt", **{f"state_{k}": p for k, p in enumerate(files, 1)}})
        measured[tag] = parse_measures(mdir / "measures.txt")[name]

    for tag, (folder, M, name) in marched.items():
        report.add(cmp.Check(f"{name}: the march completes", "completes, no node failed",
                             not M["failed"] and not any(M.get("slow_failed", [0])),
                             M["failed"] or f"{len(M['snapshots'])} snapshots, {M.get('nodes')} nodes, wall "
                             f"{M.get('wall_s', [float('nan')])[0]:.0f} s on {int(M.get('threads', [0])[0])} threads"
                             + (f" (reused from {reused[tag]['folder']})" if tag in reused else ""),
                             "completes", "sec:S-robust"))
        Q = measured[tag]
        worst = 0.0
        for s in Q["snapshots"]:
            v = [x for x in M["snapshots"] if abs(x["dose"] - s["dose"]) <= 1e-9 * s["dose"]][0]["visible"]
            worst = max(worst, relative_difference(s["whole"][2:], v, 0.0))
        report.add(cmp.Check(f"{name}: the measures' whole crystal equals the march's visible entries at the states' doses",
                             "<= 1e-12 relative", worst <= 1e-12, f"max {worst:.3g}", "the same mixture",
                             "tab:zry2-crystal-size", "the state files read back into MoDELib's space"))
        mix = Q["snapshots"][-1]["mixtures"]
        sums = max(abs(e["density"].sum() - e["total"]) / abs(e["total"]) if e["total"] else abs(e["density"].sum())
                   for e in mix.values())
        report.add(declared(cmp.Check(
            f"{name}: eq:mixture at {states[-1]:g} dpa, the bins of each family and region sum to its total",
            "<= 1e-12 relative", sums <= 1e-12 and len(mix) == 16, f"max {sums:.3g} over {len(mix)} distributions",
            "an identity of the mixture", "eq:mixture"), f"mixture_{tag}"))

    def at(snapshots: list, dose: float) -> dict:
        return [s for s in snapshots if abs(s["dose"] - dose) <= 1e-9 * dose][0]

    # --- V1: tab:zry2-crystal-size, the 300, 600 and 1500 nm columns
    for tag, rows in case["table"].items():
        if tag not in measured:
            cmp.not_evaluated(report, f"tab:zry2-crystal-size, the {tag} nm column", "tab:zry2-crystal-size", "full level")
            continue
        for dose_text, ((na, da), (nc, dc)) in rows.items():
            v = at(measured[tag]["snapshots"], float(dose_text))["whole"][2:]
            for label, value, printed in (("N_a (1e22 m^-3)", v[0] / 1e22, na), ("d_a (nm)", v[1] * 1e9, da),
                                          ("N_c (1e20 m^-3)", v[2] / 1e20, nc), ("d_c (nm)", v[3] * 1e9, dc)):
                check = cmp.v1_printed(report, f"the {tag} nm cube at {dose_text} dpa: {label}", value, printed,
                                       "tab:zry2-crystal-size", "visible counts at the 2 nm cut of the nodal mixture "
                                       "(eq:mixture) over the whole crystal")
                declared(check, f"table_{tag}_{dose_text}_{label.split()[0]}")

    # --- V1: the text of sec:results-single-crystal
    label = "sec:results-single-crystal"
    if "600" in measured:
        r = text["prismatic_ratio_100_to_600"]
        ratio = at(measured["100"]["snapshots"], r["dose"])["whole"][2] / at(measured["600"]["snapshots"], r["dose"])["whole"][2]
        declared(cmp.v1_printed(report, f"N_a of the 100 nm cube over the 600 nm cube at {r['dose']} dpa", ratio,
                                r["printed"], label), "ratio")
    else:
        cmp.not_evaluated(report, "N_a of the 100 nm cube over the 600 nm cube at 14.5 dpa", label, "full level")
    inner100 = measured["100"]["snapshots"][0]["interior"][0]
    report.add(declared(cmp.Check("the 100 nm cube lies entirely within 50 nm of a face", "interior fraction 0",
                                  inner100 == 0.0, repr(inner100), "the entire cube", label), "within_100"))
    for tag, printed in text["within_layer_percent"].items():
        fraction = measured[tag]["snapshots"][0]["interior"][0] if tag in measured else first.get(tag)
        if fraction is None:
            cmp.not_evaluated(report, f"the {tag} nm cube's volume within 50 nm of a face", label, "full level")
            continue
        declared(cmp.v1_printed(report, f"the {tag} nm cube's volume within 50 nm of a face (%)", 100.0 * (1.0 - fraction),
                                printed, label, "1 - the volume fraction of the nodes with d_A > 50 nm"), f"within_{tag}")
    if "1500" in measured:
        e = text["interior_basal_1500"]
        for dose in e["doses"]:
            value = at(measured["1500"]["snapshots"], dose)["interior"][5] * 1e9
            declared(cmp.v1_printed(report, f"the 1500 nm cube's interior basal diameter at {dose:g} dpa (nm)", value,
                                    e["printed"], label), f"interior_1500_{dose:g}")
    else:
        cmp.not_evaluated(report, "the 1500 nm cube's interior measures", label, "full level")
    if "600" in measured:
        e, s = text["interior_600_at_30"], at(measured["600"]["snapshots"], states[-1])
        declared(cmp.v1_printed(report, "the 600 nm cube at 30 dpa: interior basal diameter (nm)", s["interior"][5] * 1e9,
                                e["basal_interior"], label), "interior_600")
        declared(cmp.v1_printed(report, "the 600 nm cube at 30 dpa: whole-crystal basal diameter (nm)", s["whole"][5] * 1e9,
                                e["basal_whole"], label), "whole_600")
        e = text["near_faces_600_at_30"]
        low, high = (float(x) for x in e["shell"])
        for kind, printed in (("prism_shell", e["prism"]), ("basal_shell", e["basal"])):
            row = s["shells"].get((kind, low, high))
            if row is None:
                report.add(declared(cmp.Check(f"the 600 nm cube at 30 dpa: N_a {low:g}-{high:g} nm from the "
                                              f"{kind.split('_')[0]} faces", "a shell with nodes", False, "no node",
                                              printed, label), f"near_{kind}"))
                continue
            declared(cmp.v1_printed(report, f"the 600 nm cube at 30 dpa: N_a {low:g}-{high:g} nm from the "
                                    f"{kind.split('_')[0]} faces (m^-3)", row[2], printed, label,
                                    "nodes farther than 50 nm from every other face"), f"near_{kind}")
        declared(cmp.v1_printed(report, "the 600 nm cube at 30 dpa: interior N_a (m^-3)", s["interior"][2], e["interior"],
                                label), "near_interior")
        worst, where = 0.0, ""
        for dose in (14.5, 15.8, 16.2, 24.5):
            a, b = at(measured["600_tensor"]["snapshots"], dose)["whole"][2:], at(measured["600"]["snapshots"], dose)["whole"][2:]
            d = float(np.max(np.abs(a - b) / np.abs(b)))
            if d > worst:
                worst, where = d, f"{dose:g} dpa"
        report.add(declared(cmp.Check(
            "the 600 nm tensor grid against the graded cube, N and d of both habits at the measurement doses",
            f"within {text['tensor_bound']:g} relative", worst <= text["tensor_bound"], f"max {worst:.3g} ({where})",
            "within 1.5 %", label), "tensor"))
    else:
        for name in ("the 600 nm cube's interior and near-face measures", "the tensor grid against the graded cube"):
            cmp.not_evaluated(report, name, label, "full level")

    # --- V2: the trajectories and the 30 dpa measures against AIMMS's records, to PR 9's measured tolerance
    tol_v = np.array(case["v2_relative_tolerance"]["visible"])
    tol_m = np.array(case["v2_relative_tolerance"]["means"])
    for tag, (folder, M, name) in marched.items():
        if tag == "100":
            continue        # PR 9's V2
        r = values["runs"][tag]
        m = np.array([s["means"] for s in M["snapshots"]])
        v = np.array([s["visible"] for s in M["snapshots"][1:]])
        # PR 9's rounding term of the sums over the nodes, for this run's node count: r = 2 (n - 1) u times the sum's
        # magnitude (the volume means' magnitudes the march prints; 2 r |q| for a visible entry, a quotient of two sums)
        rounding = 2.0 * (int(M["nodes"]) - 1) * 2.0 ** -53
        magnitudes = np.array([s["mean_magnitudes"] for s in M["snapshots"]])
        rerun_measured = tag in platform_values["runs"]
        if rerun_measured and not (np.array_equal(P[f"{tag}_recorded_means"], A[f"{tag}_means"])
                             and np.allclose(P[f"{tag}_recorded_visible"], A[f"{tag}_visible"], rtol=4 * 2.0 ** -52,
                                             atol=0.0)):
            # the means are the record's numbers; the visible entries are computed from it (the platform bundle from
            # the checkpoints, the size bundle from the run's summary), so they agree to round-off (measured 5.0e-16)
            raise RuntimeError(f"the platform bundle's record of the {tag} nm run is not the size study's")
        for kind, title, q_m, q_a, tol, floor in (
                ("means", "the volume means (43 entries) at the 19 doses", m, A[f"{tag}_means"], tol_m,
                 rounding * magnitudes),
                ("visible", "the visible entries at the 18 doses", v, A[f"{tag}_visible"], tol_v,
                 2.0 * rounding * np.abs(v))):
            keep = np.abs(q_a) > 0.0
            rel = np.where(keep, np.abs(q_m - q_a) / np.where(keep, np.abs(q_a), 1.0), np.where(q_m == 0, 0.0, np.inf))
            difference = np.abs(q_m - q_a).max(axis=0)
            bound = (tol * np.abs(q_a)).max(axis=0) + np.asarray(floor).max(axis=0)
            d_p = (np.abs(P[f"{tag}_recorded_{kind}"] - P[f"{tag}_rerun_{kind}"]).max(axis=0) if rerun_measured
                   else np.zeros_like(bound))
            bound = bound + d_p
            ratio = np.where(bound > 0.0, difference / np.where(bound > 0.0, bound, 1.0),
                             np.where(difference > 0.0, np.inf, 0.0))
            report.add(declared(cmp.Check(
                f"V2: the {tag} nm run, {title}, against AIMMS's record", "V2: max |q_M - q_A| <= max PR 9's measured "
                "tolerance x |q_A| + max r" + (" + max d_P (decision:platform-tolerance)" if rerun_measured else "")
                + ", per quantity", bool(np.all(ratio <= 1.0)) and q_m.shape == q_a.shape,
                f"max ratio {float(ratio.max()):.3g} (quantity {int(np.argmax(ratio))}), {int(np.sum(ratio > 1))} of "
                f"{ratio.size} above; max relative difference {float(rel.max()):.3g}", "<= 1", "sec:split",
                f"AIMMS's run {r['run']} ({r['made_on']['system']} {r['made_on']['machine']}, {r['threads']} threads); "
                f"r = 2 (n - 1) u times the sum's magnitude, n = {int(M['nodes'])} nodes, u = 2^-53"
                + (f"; d_P = |q_A - q_A'| with q_A' AIMMS's march rerun on {platform_values['platform']['system']} "
                   f"{platform_values['platform']['machine']} (bundle {case['platform_bundle']})" if rerun_measured else "")),
                f"v2_{tag}_{kind}"))
        Q = at(measured[tag]["snapshots"], states[-1])
        rows = [("interior", Q["interior"], A[f"{tag}_interior"][-1])]
        aimms_shells = A[f"{tag}_shells_30"]
        kinds = {0: "shell", 1: "prism_shell", 2: "basal_shell"}
        for row in aimms_shells:
            mine = Q["shells"].get((kinds[int(row[0])], float(row[1]), float(row[2])))
            rows.append((f"{kinds[int(row[0])]} {row[1]:g}-{row[2]:g}", mine, row[3:]))
        bound = float(tol_v.max())
        worst, where, absent = 0.0, "", [n for n, mine, _ in rows if mine is None]
        for n, mine, theirs in rows:
            if mine is None:
                continue
            if mine[1] != theirs[1]:
                absent.append(f"{n} (nodes {int(mine[1])} against {int(theirs[1])})")
            d = relative_difference(np.r_[mine[0], mine[2:]], np.r_[theirs[0], theirs[2:]], 0.0)
            if d > worst:
                worst, where = d, n
        report.add(declared(cmp.Check(
            f"V2: the {tag} nm run's 30 dpa interior and shells against AIMMS's from its checkpoint",
            f"the same nodes; <= {bound:.3g} relative (PR 9's largest visible tolerance)", not absent and worst <= bound,
            f"max {worst:.3g} ({where}); differing: {absent}", "<= 1", label), f"v2_{tag}_regions"))
        info = r["mixtures"]
        worst, where = 0.0, ""
        for (region, family), e in Q["mixtures"].items():
            theirs = info[f"{region}/{family}"]["total_number_density_m3"]
            d = abs(e["total"] - theirs) / abs(theirs) if theirs else abs(e["total"])
            bins = A[f"{tag}_mixture_{region}_{family}"]
            if bins.shape[1] != e["density"].size:
                d = math.inf
            else:     # the largest difference over the bins, on the distribution's largest bin (decision of 2026-12-09)
                d = max(d, float(np.abs(e["density"] - bins[2]).max() / np.abs(bins[2]).max()))
            if d > worst:
                worst, where = d, f"{region}/{family}"
        report.add(declared(cmp.Check(
            f"V2: the {tag} nm run's eq:mixture at 30 dpa against AIMMS's", f"the same bins; the total and the largest "
            f"difference over the bins (on the largest bin) within {float(tol_m.max()):.3g} (PR 9's largest volume-mean "
            "tolerance)", worst <= float(tol_m.max()),
            f"max {worst:.3g} ({where})", "<= 1", "eq:mixture"), f"v2_{tag}_mixture"))
    if level != "full":
        cmp.not_evaluated(report, "V2: the four runs' trajectories and measures against AIMMS's records", "sec:split",
                          "full level (hours: the 600 nm cube some five hours on 12 threads)")
    report.add(cmp.Check("the bundle's measures equal AIMMS's own study (comparison.json of the size study)",
                         "<= 1e-12 relative (checked by the exporter)",
                         values["study_check"]["largest_relative_difference"] <= 1e-12,
                         f"{values['study_check']['largest_relative_difference']:.3g}", "0", label))

    from run_srcd import machine, modelib_state
    record = {"modelib": modelib_state(), "machine": machine(), "level": level, "reused": reused,
              "platform": {"system": platform.system(), "machine": platform.machine()}, "wall_time_s": sum(
                  json.loads((p).read_text(encoding="utf-8"))["wall_time_s"] for p in run_dir.rglob("record.json")
                  if p.parent != run_dir)}
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:     # V2's checks exist only at the full level, so a quick run names none of them
        if level == "full" and key not in used:
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


FAMILY_NAMES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "cf", "cp")


def parse_realization(path: Path) -> dict:
    """SRCDMarch's kind `realize` output: per run its seed, per family its statistics, the loop counts and the read-back."""
    runs, current = {}, None
    keys = ("expected", "count", "clipped", "integral", "mean_content", "scale", "not_accepted", "mean_size", "stored",
            "mean_diameter", "node_mean")
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "run":
            current = runs.setdefault(w[1], {"failed": "", "families": {}})
        elif w[0] == "end":
            current = None
        elif w[0] == "failed":
            current["failed"] = line[len("failed "):]
        elif w[0] == "family":
            current["families"][w[1]] = dict(zip(keys, (float(x) for x in w[2:])))
        elif w[0] == "loops":
            current["loops"] = {"all": int(w[1]), "prismatic": int(w[3]), "frank": int(w[5])}
        elif w[0] == "read_back":
            current["read_back"] = {"prismatic": [int(x) for x in w[2:6]], "frank": [int(x) for x in w[7:12]],
                                    "centers_relative": float(w[13])}
        elif w[0] == "nodes":
            current.update({w[k]: int(w[k + 1]) for k in range(0, len(w), 2)})
        else:
            current[w[0]] = [float(x) for x in w[1:]]
    return runs


def realize_block(name: str, mesh: Path, scale: float, conditions: list, march: list, slow: list, fast: list, dose: float,
                  state: Path, seed: list) -> list[str]:
    words = lambda values: " ".join(v if isinstance(v, str) else repr(v) for v in values)  # noqa: E731
    return [f"run {name}", "kind realize", f"mesh {mesh.as_posix()} {scale!r} absorbing", "conditions " + words(conditions),
            "switches 1 1", "march " + words(march), "slow " + words(slow), "fast " + words(fast), f"snapshots {dose!r}",
            f"inputs {state.as_posix()}", f"seed {int(seed[0])} {int(seed[1])}", "end"]


def read_loop_table(path: Path) -> dict:
    """The loops SRCDMarch's kind `realize` writes (PREFIX_NAME_loops.csv)."""
    import csv
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    column = lambda *names: np.array([[float(r[n]) for n in names] for r in rows]).reshape(len(rows), len(names))  # noqa: E731
    return {"family": np.array([FAMILY_NAMES.index(r["family"]) for r in rows], dtype=np.int64),
            "center_m": column("x_m", "y_m", "z_m"), "radius_m": column("radius_m")[:, 0], "size": column("size")[:, 0],
            "node": np.array([int(r["node"]) for r in rows], dtype=np.int64)}


def validate_pr11(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import os
    import platform
    from scipy.spatial import cKDTree
    from scipy.stats import ks_2samp

    report = cmp.Report(pr=11)
    manifest, A, values = load_bundle(references / case["bundle"])
    seed_values = json.loads((references / "pr08_fast_step" / "values.json").read_text(encoding="utf-8"))
    nine = json.loads((references / "pr09_march" / "values.json").read_text(encoding="utf-8"))
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    scale = float(case["mesh_scale_m"])
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    tolerance = float(case["identity_tolerance"])
    label = "sec:loop-realization"

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    specimen = seed_values["specimen"]
    conditions = [float(seed_values["temperature_k"]), float(seed_values["dose_rate_dpa_s"]),
                  f["network_density_multiplier"], f["prismatic_cascade_partition"], specimen["prismatic_nucleus_size"], 0.0]
    rerun = nine["rerun"]["settings"]
    slow = [rerun["slow"]["rtol"], rerun["slow"]["atol"], int(rerun["slow"]["max_steps"])]
    fast = [rerun["fast"]["tolerance"], rerun["fast"]["forcing_first"], rerun["fast"]["forcing_factor"],
            rerun["fast"]["forcing_floor"]]
    march = [2, 1, 0.1, 1e-8, 0, "warm"]
    dose = float(values["dose"])
    folders = [Path(os.environ[case["meshes_environment"]])] if os.environ.get(case["meshes_environment"]) else []
    found600 = [d / case["mesh_600"] for d in folders if (d / case["mesh_600"]).exists()]
    mesh600 = found600[0] if found600 and sha256(found600[0]) == values_mesh_sha(manifest) else None
    reuse = Path(os.environ[case["reuse_environment"]]) if os.environ.get(case["reuse_environment"]) else None

    # --- MoDELib's own state at 30 dpa: the 100 nm cube (quick: marched here unless PR 10's run is given), the 600 nm
    # cube of PR 10 (full)
    own = {}
    mesh100 = ROOT / case["mesh_100"]
    candidate = reuse / "cube_100nm" / "march_cube_100nm_18.state" if reuse else None
    if candidate is not None and candidate.exists():
        own["100"] = (mesh100, candidate)
    else:
        folder = run_dir / "cube_100nm"
        folder.mkdir(parents=True, exist_ok=True)
        doses = [float(d) for d in np.load(references / "pr09_march" / "arrays.npz")["doses_dpa"][1:]]
        lines = march_block("cube_100nm", mesh100, scale, "absorbing", conditions, march, slow, fast, doses, states=[doses[-1]])
        (folder / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, folder / "case.txt", folder / "march"], folder,
                 {"case": folder / "case.txt", "parameter_file": parameter_file, "mesh": mesh100})
        own["100"] = (mesh100, folder / f"march_cube_100nm_{len(doses)}.state")
    if level == "full":
        candidate = reuse / "cube_600nm" / "march_cube_600nm_18.state" if reuse else None
        if candidate is not None and candidate.exists() and mesh600 is not None:
            own["600"] = (mesh600, candidate)
        else:
            cmp.not_evaluated(report, "V1 on the 600 nm cube's state at 30 dpa", label,
                              f"PR 10's 600 nm march (set {case['reuse_environment']}) and the reported mesh (set "
                              f"{case['meshes_environment']}) are needed")

    lines, inputs = [], {}
    for tag, (mesh, state) in own.items():
        lines += realize_block(f"own_{tag}nm", mesh, scale, conditions, march, slow, fast, dose, state, case["seed"])
        inputs[f"state_{tag}"] = state
    aimms_state = Path(os.environ[case["aimms_state_environment"]]) if os.environ.get(case["aimms_state_environment"]) else None
    state_ok = aimms_state is not None and aimms_state.exists() and sha256(aimms_state) == manifest_state_sha(manifest)
    if state_ok and mesh600 is not None:
        lines += [f"run nodes_600nm", "kind nodes", f"mesh {mesh600.as_posix()} {scale!r} absorbing",
                  "conditions " + " ".join(repr(x) for x in conditions), "switches 1 1",
                  "march " + " ".join(v if isinstance(v, str) else repr(v) for v in march),
                  "slow " + " ".join(repr(v) for v in slow), "fast " + " ".join(repr(v) for v in fast),
                  f"snapshots {dose!r}", "end"]
    (run_dir / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    run_case([executable, parameter_file, run_dir / "case.txt", run_dir / "realize"], run_dir,
             {"case": run_dir / "case.txt", "parameter_file": parameter_file, **inputs})
    runs = parse_realization(run_dir / "realize.txt")

    # --- V1 on MoDELib's own states
    for tag in own:
        name = f"own_{tag}nm"
        R = runs[name]
        report.add(cmp.Check(f"{name}: the realization completes", "completes", not R["failed"],
                             R["failed"] or f"{R['loops']['all']} loops", "completes", label))
        if R["failed"]:
            continue
        fam = R["families"]
        rounding = all(int(s["count"]) == int(round(s["expected"])) for s in fam.values())
        report.add(declared(cmp.Check(
            f"{name}: K = round(sum_e w_e) per family", "exact", rounding,
            ", ".join(f"{k} {int(s['count'])} ({s['expected']:.4g})" for k, s in fam.items()), "the rounded sum", label,
            "clipped negative element integrals: " + ", ".join(f"{k} {s['clipped']:.3g}" for k, s in fam.items())),
            f"v1_{tag}_counts"))
        worst = max((abs(s["scale"] * s["node_mean"] - s["mean_content"]) / s["mean_content"]
                     for s in fam.values() if s["count"] > 0 and s["mean_content"] > 0), default=0.0)
        report.add(declared(cmp.Check(
            f"{name}: the rescaling keeps each family's mean (scale x the chosen nodes' mean size = c_bar / n_bar)",
            f"<= {tolerance:g} relative", worst <= tolerance, f"max {worst:.3g}", "an identity", label),
            f"v1_{tag}_means"))
        loops = read_loop_table(run_dir / f"realize_{name}_loops.csv")
        lam = np.array([values["lambda"][FAMILY_NAMES[k]] for k in loops["family"]])
        radius = float(np.max(np.abs(loops["radius_m"] - lam * np.sqrt(loops["size"])) / loops["radius_m"])) if len(lam) else 0.0
        counted = [int(np.sum(loops["family"] == FAMILY_NAMES.index(k))) == int(s["count"]) for k, s in fam.items()]
        report.add(declared(cmp.Check(
            f"{name}: the table holds every loop with radius lambda sqrt(m)", f"counts equal; <= {tolerance:g} relative",
            all(counted) and radius <= tolerance, f"{len(lam)} loops, max {radius:.3g}", "an identity", label),
            f"v1_{tag}_table"))
        back = R["read_back"]
        n_p, n_f = R["loops"]["prismatic"], R["loops"]["frank"]
        report.add(declared(cmp.Check(
            f"{name}: MoDELib's PrismaticLoop and FrankLoops individual specifications read the written files back",
            "every array of the loops' count; centers to 1e-12 relative", back["prismatic"] == [n_p] * 4
            and back["frank"] == [n_f] * 5 and back["centers_relative"] <= 1e-12,
            f"prismatic {back['prismatic']} of {n_p}, frank {back['frank']} of {n_f}, centers "
            f"{back['centers_relative']:.3g}", "equal", label,
            "include/MicrostructureGeneration/PrismaticLoopIndividualSpecification, FrankLoopsIndividualSpecification"),
            f"v1_{tag}_read_back"))

    # --- V2 on AIMMS's state
    if not (state_ok and mesh600 is not None):
        cmp.not_evaluated(report, "V2: the realization on AIMMS's 600 nm state at 30 dpa", label,
                          f"AIMMS's state (set {case['aimms_state_environment']}, held to the bundle's SHA-256) and the "
                          f"reported 600 nm mesh (set {case['meshes_environment']}) are needed")
    else:
        dump = np.fromfile(run_dir / "realize_nodes_600nm.nodes", dtype=np.dtype([("key", "<u8", 2), ("x", "<f8", 3)]))
        with np.load(aimms_state) as z:
            nodes_a, values_a = np.asarray(z["nodes_m"]), np.asarray(z["values"])
        distance, index = cKDTree(nodes_a).query(dump["x"])
        bijective = len(np.unique(index)) == len(index) == len(nodes_a)
        report.add(cmp.Check("V2: AIMMS's nodes map one to one onto MoDELib's by position", f"<= "
                             f"{case['position_tolerance_m']:g} m, a bijection", bijective and float(distance.max())
                             <= float(case["position_tolerance_m"]), f"largest distance {float(distance.max()):.3g} m, "
                             f"{len(np.unique(index))} of {len(nodes_a)} nodes", "equal positions", label))
        mapped = run_dir / "aimms_600nm_30dpa.state"
        record = np.empty(len(dump), dtype=np.dtype([("key", "<u8", 2), ("value", "<f8", 43)]))
        record["key"], record["value"] = dump["key"], values_a[index]
        record.tofile(mapped)
        block = realize_block("aimms_600nm", mesh600, scale, conditions, march, slow, fast, dose, mapped, case["seed"])
        (run_dir / "case_aimms.txt").write_text("\n".join(block) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, run_dir / "case_aimms.txt", run_dir / "aimms"], run_dir / "aimms_run",
                 {"case": run_dir / "case_aimms.txt", "state": mapped})
        R = parse_realization(run_dir / "aimms.txt")["aimms_600nm"]
        theirs = values["families"]
        counts = {k: (int(R["families"][k]["count"]), int(theirs[k]["count"])) for k in FAMILY_NAMES}
        report.add(declared(cmp.Check("V2: the loop counts per family on AIMMS's state", "exact",
                                      all(a == b for a, b in counts.values()),
                                      ", ".join(f"{k} {a}/{b}" for k, (a, b) in counts.items()), "AIMMS's", label),
                            "v2_counts"))
        worst = 0.0
        for k in FAMILY_NAMES:
            for mine, key in (("expected", "expected_count"), ("integral", "volume_integral")):
                b = theirs[k][key]
                worst = max(worst, abs(R["families"][k][mine] - b) / abs(b) if b else abs(R["families"][k][mine]))
        report.add(declared(cmp.Check("V2: the expected counts and volume integrals per family on AIMMS's state",
                                      f"<= {tolerance:g} relative", worst <= tolerance, f"max {worst:.3g}", "AIMMS's",
                                      label), "v2_expected"))
        loops = read_loop_table(run_dir / f"aimms_aimms_600nm_loops.csv")
        groups = (("interstitial a-loops", (0, 1, 2)), ("vacancy a-loops", (3, 4, 5)), ("faulted c-loops", (6,)),
                  ("all loops", tuple(range(8))))
        alpha = float(case["significance"]) / 16.0      # family-wise over 4 groups x 4 quantities (Bonferroni)
        for title, members in groups:
            mine = np.isin(loops["family"], members)
            them = np.isin(A["family"], members)
            if not mine.any() or not them.any():
                cmp.not_evaluated(report, f"V2: {title}, positions and radii", label, "no loop")
                continue
            tests = {axis: ks_2samp(loops["center_m"][mine, i], A["center_m"][them, i]).pvalue
                     for i, axis in enumerate("xyz")}
            tests["radius"] = ks_2samp(loops["radius_m"][mine], A["radius_m"][them]).pvalue
            report.add(declared(cmp.Check(
                f"V2: {title}, positions and radii against AIMMS's realization (two-sample Kolmogorov-Smirnov)",
                f"p >= {alpha:.4g} (5 % family-wise over 16 tests) for x, y, z and the radius", all(p >= alpha for p in tests.values()),
                ", ".join(f"{k} p = {p:.3g}" for k, p in tests.items()) + f" ({int(mine.sum())} against {int(them.sum())})",
                f">= {alpha:g}", label, f"AIMMS's seed {values['seed']}; MoDELib's seed {case['seed']}"),
                f"v2_{title.split()[0]}"))

    from run_srcd import machine, modelib_state
    record = {"modelib": modelib_state(), "machine": machine(), "level": level, "own_states": {k: str(v[1]) for k, v in own.items()},
              "platform": {"system": platform.system(), "machine": platform.machine()},
              "wall_time_s": sum(json.loads(p.read_text(encoding="utf-8"))["wall_time_s"] for p in run_dir.rglob("record.json")
                                 if p.parent != run_dir) + json.loads((run_dir / "record.json").read_text(encoding="utf-8"))["wall_time_s"]}
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:
        if not any(c.expected_failure for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


# PR 12: the polycrystal (migration plan, PR 12: sec:results-polycrystal, fig:pc-mesh, fig:pc-cut-ci, fig:pc-cut-a,
# fig:pc-gb-1, fig:pc-gb-2, fig:pc-sizedist, fig:pc-loops). The manuscript is Zr_SRCD_v7.tex at Overleaf commit 915565e.
#
# MoDELib side: SRCDMarch with `rotations` (each grain's crystal-to-sample rotation, the diffusion tensors and the loops'
# orientations rotated per grain, SRCDReactionDiffusion), the grain boundaries absorbing (SRCDMeshes.h), `layer` and
# `profiles` (the interior means and the 40-bin profiles against the distance to the nearest grain boundary,
# include/SRCD/SRCDSizeMeasures.h) and the kinds `measures` and `realize` of PRs 10 and 11. The numbers are formed by
# polycrystal_numbers below with the arithmetic of AIMMS's manuscript_results_figures.py and boundary_profiles.py.

def parse_polycrystal_march(path: Path) -> dict:
    """SRCDMarch's march with `layer` and `profiles`: per run its counts and per snapshot its dose, the 43 volume means,
    the interior's volume fraction and means and the profiles (edges, weight, raw and clipped bin means, 43 x BINS)."""
    runs, current = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "run":
            current = runs.setdefault(w[1], {"failed": "", "snapshots": []})
        elif w[0] == "end":
            current = None
        elif w[0] == "failed":
            current["failed"] = line[len("failed "):]
        elif w[0] == "nodes":
            current.update({w[k]: int(w[k + 1]) for k in range(0, len(w), 2)})
        elif w[0] == "snapshot":
            current["snapshots"].append({"index": int(w[1]), "dose": float(w[2]), "raw": {}, "clipped": {}})
        elif w[0] in ("means", "visible"):
            current["snapshots"][-1][w[0]] = np.array([float(x) for x in w[1:]])
        elif w[0] == "interior_means":
            current["snapshots"][-1]["interior_fraction"] = float(w[1])
            current["snapshots"][-1]["interior_means"] = np.array([float(x) for x in w[2:]])
        elif w[0] in ("profile_edges", "profile_weight"):
            current["snapshots"][-1][w[0]] = np.array([float(x) for x in w[1:]])
        elif w[0] in ("profile_raw", "profile_clipped"):
            current["snapshots"][-1][w[0][len("profile_"):]][int(w[1])] = np.array([float(x) for x in w[2:]])
        elif w[0] in ("mean_magnitudes", "habits", "substeps"):
            continue
        elif current is not None:
            current[w[0]] = [float(x) for x in w[1:]]
    for run in runs.values():
        for s in run["snapshots"]:
            for kind in ("raw", "clipped"):
                s[kind] = np.array([s[kind][e] for e in sorted(s[kind])]).T if s[kind] else None
    return runs


def polycrystal_numbers(doses, interior_means, profile_raw, profile_clipped, edges, mixtures, info: dict,
                        loops: dict | None = None) -> dict:
    """The numbers of sec:results-polycrystal from one run's measures, by the arithmetic of AIMMS's figure scripts:
    interior means (d > 50 nm) per snapshot (43 entries), the profiles' bin means per snapshot (BINS x 43, the clipped
    ones max(y, 0)), eq:mixture of a1, a1v, cf, cp at the size doses (rows lower edge, upper edge, density, ...), and
    the realized loops' statistics. Densities are n / Omega; a diameter is 2 lambda sqrt(c / n) of the means (lambda
    sqrt(c / n) for a pyramid), absent where n < the family floor or c < n."""
    doses = np.asarray(doses, float)
    omega, lam, floor = float(info["omega"]), info["lambda"], float(info["family_floor"])
    pyramids = set(info["pyramid_families"])
    n_of = lambda f: info["moment_index"][f]["n"]  # noqa: E731
    c_of = lambda f: info["moment_index"][f]["c"]  # noqa: E731

    def at(dose):
        return int(np.argmin(np.abs(np.log10(doses) - math.log10(dose))))

    def diameter(n, c, f):
        n, c = np.asarray(n, float), np.asarray(c, float)
        present = (n >= floor) & (c >= n)
        m = np.where(present, c / np.where(present, n, 1.0), np.nan)
        return (1.0 if f in pyramids else 2.0) * float(lam[f]) * np.sqrt(m) * 1e9

    centers = 0.5 * (np.asarray(edges[:-1]) + np.asarray(edges[1:])) * 1e9
    out = {"bin_centers_nm": centers}
    v, i = info["mobile_index"]["v"], info["mobile_index"]["i"]
    for d in (1e-4, 1.0, 30.0):
        out[f"c_v {d:g}"] = interior_means[at(d)][v]
        out[f"c_i {d:g}"] = interior_means[at(d)][i]
    rho = info["rho_N_index"]
    out["rho_N first"] = interior_means[0][rho]
    out["rho_N 0.01"] = interior_means[at(1e-2)][rho]
    out["rho_N from 0.1"] = np.array([m[rho] for d, m in zip(doses, interior_means) if d >= 0.1 * (1 - 1e-9)])
    k30 = at(30.0)
    density = lambda k, f: profile_clipped[k][:, n_of(f)] / omega  # noqa: E731
    a1 = density(k30, "a1")
    peak = int(np.argmax(a1))
    out["a1 peak density"], out["a1 peak at"] = float(a1[peak]), float(centers[peak])
    beyond = centers > 50.0                                       # "the mean beyond 50 nm": the curve's bins, unweighted
    out["a1 mean of the bins beyond 50 nm"] = float(a1[beyond].mean())
    out["a1 peak over the bins beyond 50 nm"] = out["a1 peak density"] / out["a1 mean of the bins beyond 50 nm"]
    out["a1 diameter at the boundary"] = float(diameter(profile_raw[k30][0, n_of("a1")], profile_raw[k30][0, c_of("a1")], "a1"))
    cf = diameter(profile_raw[k30][:, n_of("cf")], profile_raw[k30][:, c_of("cf")], "cf")
    out["cf diameter at the boundary"] = float(cf[0])
    for x in (43.0, 148.0):
        j = int(np.argmin(np.abs(centers - x)))
        out[f"cf diameter at {x:g} nm"], out[f"cf bin at {x:g} nm"] = float(cf[j]), float(centers[j])
    sfp = density(k30, "sfp")
    out["sfp density first bin"], out["sfp first bin upper edge"] = float(sfp[0]), float(edges[1] * 1e9)
    out["sfp density second bin"], out["sfp second bin"] = float(sfp[1]), float(centers[1])
    out["sfp mean of the bins beyond 50 nm"] = float(sfp[beyond].mean())
    out["sfp density first bin 1"] = float(density(at(1.0), "sfp")[0])
    out["sfp first bin from 10"] = np.array([density(k, "sfp")[0] for k, d in enumerate(doses) if d >= 10.0 * (1 - 1e-9)])
    for f in ("a1", "a1v", "cf", "cp"):
        for d in (1.0, 30.0):
            k = at(d)
            out[f"{f} interior diameter {d:g}"] = float(diameter(interior_means[k][n_of(f)], interior_means[k][c_of(f)], f))
    for (dose, f), rows in mixtures.items():
        lo, hi, dens = (np.asarray(rows[j], float) for j in range(3))
        per_nm = dens / ((hi - lo) * 1e9)
        out[f"{f} peak {dose:g}"] = float(0.5 * (lo + hi)[int(np.argmax(per_nm))] * 1e9) if per_nm.size else math.nan
    if loops is not None:
        out["interstitial prismatic loops"] = sum(int(loops[f]["count"]) for f in ("a1", "a2", "a3"))
        out["vacancy prismatic loops"] = sum(int(loops[f]["count"]) for f in ("a1v", "a2v", "a3v"))
        out["faulted basal loops"] = int(loops["cf"]["count"])
        out["perfect basal loops"] = int(loops["cp"]["count"])
        out["perfect basal expected"] = float(loops["cp"].get("expected", loops["cp"].get("expected_count")))
    return out


def validate_pr12(case: dict, build: Path, references: Path, out: Path, level: str = "quick") -> cmp.Report:
    import os
    import platform
    from scipy.spatial import cKDTree
    from scipy.stats import ks_2samp

    report = cmp.Report(pr=12)
    manifest, A, values = load_bundle(references / case["bundle"])
    seed_values = json.loads((references / "pr08_fast_step" / "values.json").read_text(encoding="utf-8"))
    nine = json.loads((references / "pr09_march" / "values.json").read_text(encoding="utf-8"))
    parameter_file = ROOT / case["parameter_file"]
    f = read_parameter_file(parameter_file)
    expected = case.get("expected_failures", {}) or {}
    executable = build / case["executable"]
    scale, threads = float(case["mesh_scale_m"]), int(case.get("threads", 0))
    run_dir = out / "run"
    run_dir.mkdir(parents=True, exist_ok=True)
    label = "sec:results-polycrystal"
    tol = np.array(case["v2_relative_tolerance"]["means"])

    def declared(check: cmp.Check, tag: str) -> cmp.Check:
        if tag in expected:
            cmp.expect_failure(check, expected[tag])
        return check

    specimen = seed_values["specimen"]
    conditions = [float(seed_values["temperature_k"]), float(seed_values["dose_rate_dpa_s"]),
                  f["network_density_multiplier"], f["prismatic_cascade_partition"], specimen["prismatic_nucleus_size"], 0.0]
    rerun = nine["rerun"]["settings"]
    slow = [rerun["slow"]["rtol"], rerun["slow"]["atol"], int(rerun["slow"]["max_steps"])]
    fast = [rerun["fast"]["tolerance"], rerun["fast"]["forcing_first"], rerun["fast"]["forcing_factor"],
            rerun["fast"]["forcing_floor"]]
    march = [2, 1, 0.1, 1e-8, threads, "warm"]
    doses = [float(d) for d in np.load(references / "pr09_march" / "arrays.npz")["doses_dpa"][1:]]
    words = lambda xs: " ".join(x if isinstance(x, str) else repr(x) for x in xs)  # noqa: E731

    # --- the mesh (the reported file, PR 7) and the grains' rotations from its record
    folders = [Path(os.environ[case["meshes_environment"]])] if os.environ.get(case["meshes_environment"]) else []
    found = [d / f"{case['mesh']}.msh" for d in folders if (d / f"{case['mesh']}.msh").exists()]
    mesh = found[0] if found and sha256(found[0]) == values_mesh_sha(manifest) else None
    report.add(cmp.Check("the reported polycrystal mesh is found and is the file AIMMS's run read", "SHA-256 equal",
                         mesh is not None, str(mesh) if mesh else "missing or different", "found", "sec:S-mesh",
                         f"set {case['meshes_environment']} to a folder holding it and its record (PR 7)"))
    if mesh is None:
        report.manifest = manifest
        return report
    grains = json.loads(mesh.with_suffix(".json").read_text(encoding="utf-8"))["grains"]
    rotations = run_dir / "rotations.txt"
    rotations.write_text("".join(f"{int(g['id'])} " + " ".join(repr(float(x)) for x in np.ravel(g["rotation"])) + "\n"
                                 for g in grains), encoding="utf-8", newline="\n")
    extra = [f"rotations {rotations.as_posix()}", "distance_check no"]

    # --- the march: quick to the first snapshot, full to 30 dpa with the states the measures read (or reused)
    wanted = doses if level == "full" else doses[:1]
    state_doses = sorted(set(case["field_doses"]) | set(case["size_doses"])) if level == "full" else []
    lines = march_block("polycrystal", mesh, scale, "absorbing", conditions, march, slow, fast, wanted,
                        checkpoints=level == "full", states=state_doses or None)
    lines[-1:-1] = [f"layer {float(case['layer_nm'])!r}", f"profiles {int(case['profile_bins'])}"] + extra
    folder = run_dir / "march"
    reuse = Path(os.environ[case["reuse_environment"]]) if os.environ.get(case["reuse_environment"]) else None
    reused = None
    if reuse is not None and (reuse / "case.txt").exists() and (reuse / "march.txt").exists():
        theirs = (reuse / "case.txt").read_text(encoding="utf-8").splitlines()
        drop = lambda ls: [x for x in comparable(ls) if not x.startswith(("rotations", "profiles"))]  # noqa: E731
        if drop(theirs) == drop(lines):
            folder, reused = reuse, {"folder": str(reuse), "case_sha256": sha256(reuse / "case.txt")}
    if reused is None:
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "case.txt").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, folder / "case.txt", folder / "march"], folder,
                 {"case": folder / "case.txt", "parameter_file": parameter_file, "mesh": mesh, "rotations": rotations})
    M = parse_polycrystal_march(folder / "march.txt")["polycrystal"]
    # the march writes the initial state as snapshot 0 (dose 0); AIMMS's record holds the output doses only (its
    # checkpoint_doses, 1e-6 to 30 dpa), so the comparisons take the snapshots at the output doses, matched by dose
    snaps = [s for s in M["snapshots"] if s["dose"] > 0.0]
    recorded = np.asarray(A["checkpoint_doses"], dtype=float)
    if len(snaps) > len(recorded) or not np.allclose([s["dose"] for s in snaps], recorded[:len(snaps)], rtol=1e-9, atol=0.0):
        raise RuntimeError("the march's output doses are not AIMMS's checkpoint doses")
    report.add(cmp.Check("the polycrystal's march completes", "completes, no node failed",
                         not M["failed"] and not any(M.get("slow_failed", [0])) and len(snaps) == len(wanted),
                         M["failed"] or f"{len(snaps)} snapshots, {M.get('nodes')} nodes, wall "
                         f"{M.get('wall_s', [float('nan')])[0]:.0f} s on {int(M.get('threads', [0])[0])} threads"
                         + (f" (reused from {reused['folder']})" if reused else ""), "completes", "sec:S-robust"))
    report.add(cmp.Check("the polycrystal's nodes are AIMMS's", "equal count", M.get("nodes") == values["nodes"],
                         f"{M.get('nodes')} against {values['nodes']}", str(values["nodes"]), "sec:S-mesh"))
    if M["failed"] or not snaps:
        report.manifest = manifest
        return report
    printed = case["printed"]
    fraction = snaps[0]["interior_fraction"]
    declared(cmp.v1_printed(report, "the polycrystal's volume farther than 50 nm from a grain boundary (%)",
                            100.0 * fraction, printed["interior_percent"], label), "interior_percent")
    declared(cmp.v1_printed(report, "the interior network density at the first output dose (m^-2)",
                            snaps[0]["interior_means"][values["rho_N_index"]], printed["rho_N first"], label), "rho_N first")

    # --- V2: the interior means and the profiles against AIMMS's record, per snapshot, to PR 9's tolerance
    mine_means = np.array([s["interior_means"] for s in snaps])
    theirs_means = A["interior_means"][:len(snaps)]
    keep = np.abs(theirs_means) > 0.0
    rel = np.where(keep, np.abs(mine_means - theirs_means) / np.where(keep, np.abs(theirs_means), 1.0),
                   np.where(mine_means == 0, 0.0, np.inf))
    ratio = rel.max(axis=0) / tol
    report.add(declared(cmp.Check(
        f"V2: the interior (d > 50 nm) volume means (43 entries) at {len(snaps)} doses against AIMMS's record",
        "V2: max |q_M - q_A| / |q_A| <= PR 9's measured tolerance, per quantity", bool(np.all(ratio <= 1.0)),
        f"max ratio {float(ratio.max()):.3g} (quantity {int(np.argmax(ratio))}), {int(np.sum(ratio > 1))} of {ratio.size} "
        f"above; max relative difference {float(rel.max()):.3g}", "<= 1", "sec:split",
        f"AIMMS's run {values['run']} ({values['made_on']['system']} {values['made_on']['machine']}, {values['threads']} "
        "threads)"), "v2_interior_means"))
    edges_ok = np.allclose(snaps[0]["profile_edges"], A["profile_edges_m"], rtol=1e-12, atol=0.0) and np.allclose(
        snaps[0]["profile_weight"], A["profile_weight"], rtol=1e-12, atol=0.0)
    report.add(cmp.Check("the profiles' bins and bin volumes are AIMMS's (the distance to the nearest grain boundary)",
                         "<= 1e-12 relative", edges_ok, f"largest distance {snaps[0]['profile_edges'][-1] * 1e9:.6g} nm "
                         f"against {A['profile_edges_m'][-1] * 1e9:.6g}", "equal", "fig:pc-gb-1"))
    worst = np.zeros(43)
    for k, s in enumerate(snaps):
        for kind in ("raw", "clipped"):
            a = A[f"profile_{kind}"][k]
            scale_e = np.abs(a).max(axis=0)
            d = np.abs(s[kind] - a).max(axis=0)
            worst = np.maximum(worst, np.where(scale_e > 0, d / np.where(scale_e > 0, scale_e, 1.0), np.where(d == 0, 0, np.inf)))
    ratio = worst / tol
    report.add(declared(cmp.Check(
        f"V2: the profiles (40 bins, raw and clipped, 43 entries) at {len(snaps)} doses against AIMMS's record",
        "V2: max over bins |q_M - q_A| / max over bins |q_A| <= PR 9's measured tolerance, per quantity",
        bool(np.all(ratio <= 1.0)), f"max ratio {float(ratio.max()):.3g} (quantity {int(np.argmax(ratio))}), "
        f"{int(np.sum(ratio > 1))} of {ratio.size} above", "<= 1", "fig:pc-gb-1"), "v2_profiles"))

    # --- the realization on AIMMS's state at 30 dpa (V1 the printed counts, V2 the counts exactly and the distributions)
    state_env = case["aimms_state_environment"]
    aimms_state = Path(os.environ[state_env]) if os.environ.get(state_env) else None
    state_ok = aimms_state is not None and aimms_state.exists() and sha256(aimms_state) == manifest_state_sha(manifest)
    dump_block = [f"run nodes_polycrystal", "kind nodes", f"mesh {mesh.as_posix()} {scale!r} absorbing",
                  "conditions " + words(conditions), "switches 1 1", "march " + words(march), "slow " + words(slow),
                  "fast " + words(fast), f"snapshots {doses[-1]!r}"] + extra + ["end"]
    loops_aimms_state = None
    if not state_ok:
        cmp.not_evaluated(report, "the realization on AIMMS's state at 30 dpa", "fig:pc-loops",
                          f"AIMMS's state (set {state_env}, held to the bundle's SHA-256)")
    else:
        rdir = run_dir / "realize_aimms"
        rdir.mkdir(parents=True, exist_ok=True)
        (rdir / "case_nodes.txt").write_text("\n".join(dump_block) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, rdir / "case_nodes.txt", rdir / "nodes"], rdir / "nodes_run",
                 {"case": rdir / "case_nodes.txt"})
        dump = np.fromfile(rdir / "nodes_nodes_polycrystal.nodes", dtype=np.dtype([("key", "<u8", 2), ("x", "<f8", 3)]))
        with np.load(aimms_state) as z:
            nodes_a, values_a = np.asarray(z["nodes_m"]), np.asarray(z["values"])
        distance, index = cKDTree(nodes_a).query(dump["x"])
        bijective = len(np.unique(index)) == len(index) == len(nodes_a)
        report.add(cmp.Check("AIMMS's nodes map one to one onto MoDELib's by position",
                             f"<= {case['position_tolerance_m']:g} m, a bijection",
                             bijective and float(distance.max()) <= float(case["position_tolerance_m"]),
                             f"largest distance {float(distance.max()):.3g} m, {len(np.unique(index))} of {len(nodes_a)}",
                             "equal positions", "sec:S-mesh"))
        mapped = rdir / "aimms_polycrystal_30dpa.state"
        record = np.empty(len(dump), dtype=np.dtype([("key", "<u8", 2), ("value", "<f8", 43)]))
        record["key"], record["value"] = dump["key"], values_a[index]
        record.tofile(mapped)
        block = realize_block("aimms_polycrystal", mesh, scale, conditions, march, slow, fast, doses[-1], mapped, case["seed"])
        block[-1:-1] = extra
        (rdir / "case.txt").write_text("\n".join(block) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, rdir / "case.txt", rdir / "realize"], rdir / "realize_run",
                 {"case": rdir / "case.txt", "state": mapped, "rotations": rotations})
        R = parse_realization(rdir / "realize.txt")["aimms_polycrystal"]
        loops_aimms_state = R["families"]
        theirs = values["loops"]["families"]
        counts = {k: (int(R["families"][k]["count"]), int(theirs[k]["count"])) for k in FAMILY_NAMES}
        report.add(declared(cmp.Check("V2: the loop counts per family on AIMMS's 30 dpa state", "exact",
                                      all(a == b for a, b in counts.values()),
                                      ", ".join(f"{k} {a}/{b}" for k, (a, b) in counts.items()), "AIMMS's", "fig:pc-loops"),
                            "v2_counts"))
        for key in ("interstitial prismatic loops", "vacancy prismatic loops", "faulted basal loops"):
            groups = {"interstitial prismatic loops": ("a1", "a2", "a3"), "vacancy prismatic loops": ("a1v", "a2v", "a3v"),
                      "faulted basal loops": ("cf",)}[key]
            count = sum(int(R["families"][g]["count"]) for g in groups)
            declared(cmp.v1_printed(report, f"the {key} realized at 30 dpa (on AIMMS's state)", count, printed[key],
                                    label), key)
        declared(cmp.v1_printed(report, "the expected number of perfect basal loops in the cell at 30 dpa",
                                R["families"]["cp"]["expected"], printed["perfect basal expected"], label),
                 "perfect basal expected")
        report.add(declared(cmp.Check("no perfect basal loop is realized at 30 dpa", "0", int(R["families"]["cp"]["count"]) == 0,
                                      str(int(R["families"]["cp"]["count"])), "none", label), "perfect basal none"))
        table = read_loop_table(rdir / "realize_aimms_polycrystal_loops.csv")
        alpha = float(case["significance"]) / 16.0      # family-wise over 4 groups x 4 quantities (Bonferroni)
        for title, members in (("interstitial a-loops", (0, 1, 2)), ("vacancy a-loops", (3, 4, 5)),
                               ("faulted c-loops", (6,)), ("all loops", tuple(range(8)))):
            mine = np.isin(table["family"], members)
            them = np.isin(A["loop_family"], members)
            if not mine.any() or not them.any():
                cmp.not_evaluated(report, f"V2: {title}, positions and radii", "fig:pc-loops", "no loop")
                continue
            tests = {axis: ks_2samp(table["center_m"][mine, j], A["loop_center_m"][them, j]).pvalue
                     for j, axis in enumerate("xyz")}
            tests["radius"] = ks_2samp(table["radius_m"][mine], A["loop_radius_m"][them]).pvalue
            report.add(declared(cmp.Check(
                f"V2: {title}, positions and radii against AIMMS's realization (two-sample Kolmogorov-Smirnov)",
                f"p >= {alpha:.4g} (5 % family-wise over 16 tests) for x, y, z and the radius", all(p >= alpha for p in tests.values()),
                ", ".join(f"{k} p = {p:.3g}" for k, p in tests.items()) + f" ({int(mine.sum())} against {int(them.sum())})",
                f">= {alpha:g}", "fig:pc-loops", f"AIMMS's seed {values['loops']['seed']}; MoDELib's seed {case['seed']}"),
                f"v2_{title.split()[0]}"))

    # --- AIMMS's record read by the same arithmetic: the printed numbers (each reading of the text held to it)
    info = {**values, "pyramid_families": values["pyramid_families"]}
    mix_a = {(d, fam): A[f"mixture_{d:g}_{fam}"] for d in case["size_doses"] for fam in ("a1", "a1v", "cf", "cp")
             if f"mixture_{d:g}_{fam}" in A}
    numbers_a = polycrystal_numbers(A["checkpoint_doses"], A["interior_means"], A["profile_raw"], A["profile_clipped"],
                                    A["profile_edges_m"], mix_a, info, values["loops"]["families"])
    numbers_a["interior_percent"] = 100.0 * float(values["interior_fraction"])

    def printed_checks(numbers: dict, whose: str) -> None:
        for key in printed:
            if key not in numbers:
                continue
            value = numbers[key]
            name = f"{whose}: {key}"
            if np.ndim(value):
                ok = len(value) > 0 and all(cmp.rounds_to(float(x), printed[key]) for x in value)
                declared(report.add(cmp.Check(name, f"V1: every value rounds to the printed value", ok,
                                              ", ".join(f"{float(x):.4g}" for x in value), printed[key], label)),
                         f"{whose}_{key}")
            else:
                declared(cmp.v1_printed(report, name, float(value), printed[key], label), f"{whose}_{key}")

    printed_checks(numbers_a, "AIMMS's record")

    # --- full: MoDELib's own run, its states measured (eq:mixture) and realized, the printed numbers, the figures
    if level != "full":
        cmp.not_evaluated(report, "V1 and V2 on MoDELib's polycrystal to 30 dpa, the figures", label,
                          "full level (hours: AIMMS took 6.4 h on 20 threads)")
    else:
        index = {d: k for k, d in enumerate(doses, 1)}
        files = [folder / f"march_polycrystal_{index[d]}.state" for d in case["size_doses"]]
        mdir = run_dir / "measures"
        mdir.mkdir(parents=True, exist_ok=True)
        block = measures_block("polycrystal", mesh, scale, conditions, march, slow, fast, case["size_doses"], files,
                               float(case["layer_nm"]), [0.0, float(case["layer_nm"])], case["size_doses"])
        block[-1:-1] = extra
        (mdir / "case.txt").write_text("\n".join(block) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, mdir / "case.txt", mdir / "measures"], mdir,
                 {"case": mdir / "case.txt", **{f"state_{k}": p for k, p in enumerate(files, 1)}})
        Q = parse_measures(mdir / "measures.txt")["polycrystal"]
        mix_m = {}
        for s in Q["snapshots"]:
            for (region, fam), e in s["mixtures"].items():
                if region == "interior" and fam in ("a1", "a1v", "cf", "cp"):
                    mix_m[(s["dose"], fam)] = np.array([e["edges"][:-1], e["edges"][1:], e["density"]])
        worst, where = 0.0, ""
        for (d, fam), rows in mix_m.items():
            theirs = A[f"mixture_{d:g}_{fam}"]
            if theirs.shape[1] != rows.shape[1]:
                worst, where = math.inf, f"{d:g}/{fam} bins"
                continue
            keep = np.abs(theirs[2]) > 1e-12 * np.abs(theirs[2]).max()
            dd = relative_difference(rows[2][keep], theirs[2][keep], 0.0)
            if dd > worst:
                worst, where = dd, f"{d:g}/{fam}"
        report.add(declared(cmp.Check(
            "V2: the interior eq:mixture of a1, a1v, cf, cp at 1e-2, 0.1, 1, 30 dpa against AIMMS's", f"the same bins; "
            f"within {float(tol.max()):.3g} relative (PR 9's largest volume-mean tolerance)", worst <= float(tol.max()),
            f"max {worst:.3g} ({where})", "<= 1", "fig:pc-sizedist"), "v2_mixtures"))
        own = folder / f"march_polycrystal_{index[doses[-1]]}.state"
        rdir = run_dir / "realize_own"
        rdir.mkdir(parents=True, exist_ok=True)
        block = realize_block("polycrystal", mesh, scale, conditions, march, slow, fast, doses[-1], own, case["seed"])
        block[-1:-1] = extra
        (rdir / "case.txt").write_text("\n".join(block) + "\n", encoding="utf-8", newline="\n")
        run_case([executable, parameter_file, rdir / "case.txt", rdir / "realize"], rdir, {"case": rdir / "case.txt",
                                                                                          "state": own})
        R = parse_realization(rdir / "realize.txt")["polycrystal"]
        numbers_m = polycrystal_numbers([s["dose"] for s in snaps], [s["interior_means"] for s in snaps],
                                        [s["raw"] for s in snaps], [s["clipped"] for s in snaps],
                                        snaps[0]["profile_edges"], mix_m, info, None if R["failed"] else R["families"])
        numbers_m["interior_percent"] = 100.0 * fraction
        printed_checks(numbers_m, "MoDELib")
        np.savez_compressed(run_dir / "polycrystal_numbers.npz", **{k.replace(" ", "_"): np.asarray(v) for k, v in
                                                                   numbers_m.items()})
        try:
            sys.path.insert(0, str(ROOT / "python" / "srcd" / "figures"))
            import polycrystal_figures as pf
            ndir = run_dir / "nodes"
            ndir.mkdir(parents=True, exist_ok=True)
            dump_case = ndir / "case.txt"
            dump_case.write_text("\n".join(dump_block) + "\n", encoding="utf-8", newline="\n")
            if not (ndir / "nodes_nodes_polycrystal.nodes").exists():
                run_case([executable, parameter_file, dump_case, ndir / "nodes"], ndir, {"case": dump_case})
            drawn = pf.draw_all(folder, mdir, rdir, mesh, ndir / "nodes_nodes_polycrystal.nodes", values,
                                run_dir / "figures")
            report.add(cmp.Check("the seven figures of sec:results-polycrystal are drawn from MoDELib's run", "drawn",
                                 len(drawn) >= 7, f"{len(drawn)} files in {run_dir / 'figures'}", ">= 7", label))
        except Exception as error:  # noqa: BLE001
            report.add(cmp.Check("the seven figures of sec:results-polycrystal are drawn from MoDELib's run", "drawn",
                                 False, f"{type(error).__name__}: {error}", "drawn", label))

    from run_srcd import machine, modelib_state
    record = {"modelib": modelib_state(), "machine": machine(), "level": level, "reused": reused,
              "platform": {"system": platform.system(), "machine": platform.machine()},
              "wall_time_s": sum(json.loads(p.read_text(encoding="utf-8"))["wall_time_s"] for p in run_dir.rglob("record.json")
                                 if p.parent != run_dir)}
    (run_dir / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for finding in case.get("findings", []) or []:
        cmp.not_evaluated(report, "finding", "", " ".join(finding.split()))
    for key in expected:
        if not any(c.expected_failure for c in report.checks):
            raise RuntimeError(f"the expected failure {key} names no check")
    report.manifest = manifest
    return report


def values_mesh_sha(manifest: dict) -> str:
    return manifest["sources"]["mesh"]["sha256"]


def manifest_state_sha(manifest: dict) -> str:
    return manifest["sources"]["state_out"]["sha256"]


VALIDATIONS = {1: validate_pr01, 2: validate_pr02, 3: validate_pr03, 4: validate_pr04, 5: validate_pr05,
               6: validate_pr06, 7: validate_pr07, 8: validate_pr08, 9: validate_pr09, 10: validate_pr10, 11: validate_pr11, 12: validate_pr12}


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
    validation = VALIDATIONS[arguments.pr]
    extra = {"level": arguments.level} if "level" in inspect.signature(validation).parameters else {}
    report = validation(case, arguments.build, arguments.references, arguments.out, **extra)
    # Checks that miss by round-off on one platform only (that platform's math library, measured there): strict
    # expected failures on that platform, keyed by the check's exact name; every other platform holds them.
    import platform
    by_platform = (case.get("expected_failures_by_platform") or {}).get(platform.system(), {}) or {}
    for name, reason in by_platform.items():
        named = [c for c in report.checks if c.name == name]
        if not named:
            raise RuntimeError(f"the expected failure on {platform.system()} names no check: {name}")
        for check in named:
            if not check.expected_failure:
                cmp.expect_failure(check, f"on {platform.system()} only: {reason}")

    record_file = arguments.out / "run" / "record.json"
    if not record_file.exists():  # the validation stopped before its runs (a missing input): record what is known
        from run_srcd import machine, modelib_state
        record_file.parent.mkdir(parents=True, exist_ok=True)
        record_file.write_text(json.dumps({"modelib": modelib_state(), "machine": machine(), "wall_time_s": 0.0,
                                           "stopped_before_runs": True}, indent=1) + "\n", encoding="utf-8", newline="\n")
    run = json.loads(record_file.read_text(encoding="utf-8"))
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
