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


VALIDATIONS = {1: validate_pr01, 2: validate_pr02, 3: validate_pr03}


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
