#!/usr/bin/env python3
"""Write the AIMMS reference bundles of the SRCD migration (migration plan, ``sec:mig-validation``, PR 0).

AIMMS is private, so the author makes its side of each comparison once, with this script, which lives in MoDELib and
never in AIMMS. It reads

* an export of AIMMS at the pinned commit (``git archive 908940e material_models/__init__.py
  material_models/radiation_damage aimms solvers geometry interfaces backend``), in a folder outside every repository;
* the run records in the author's projects folder;

and writes, outside AIMMS, one bundle per case: arrays as ``.npz``, values as JSON, and a ``manifest.json`` with the
AIMMS commit, the case and the SHA-256 of every file. Bundles under 1 MB are committed to ``tests/srcd/reference/``.

Run it with an interpreter on which AIMMS is NOT installed (``python3 -I``), so that every module it imports is the
export's: the script checks that it is, and refuses otherwise.

Cases so far:

``pr01_derived_quantities``
    The derived quantities and the diffusion tensors (PR 1): AIMMS's ``derived_quantities``, the kernels' inputs
    resolved again from the stage-m values and checked equal to the run record's ``kernel_inputs_si`` bit for bit, the
    four species' tensors at 50 temperatures in the crystal frame and rotated by three fixed orientations, their mean
    diffusivities and anisotropies, and the equilibrium vacancy concentration.

``pr02_reaction_graph``
    The reaction graph (PR 2): the state, the weights and every edge's tail, head, role and deposits (entry, named
    amount, integer coefficient) of AIMMS's generated ``rate_equation_structure.json``, with the file's SHA-256. The
    amounts' definitions are kept as AIMMS prints them; no rate is evaluated.

Usage::

    python3 -I export_aimms_references.py --aimms-export DIR --run RUN_DIR --case pr01_derived_quantities --out DIR
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import math
import sys
from pathlib import Path

import numpy as np

AIMMS_COMMIT = "908940e"
MODEL = "material_models.radiation_damage.spatially_resolved_cluster_dynamics.model"

#: The temperatures of the tensor comparison (K): 50, evenly from 300 to 900 K.
TEMPERATURES_K = np.linspace(300.0, 900.0, 50)
#: The temperatures of the manuscript's p^v (tab:S-mobile, eq:pm).
ANISOTROPY_TEMPERATURES_K = (473.0, 573.0, 673.0)
#: Three fixed grain orientations (Bunge Euler angles, radians), so that the rotation eq:Dten is compared too.
EULER_ANGLES = ((0.0, 0.0, 0.0), (0.3, 0.7, 1.1), (2.0, 1.2, -0.4))


def split_pairs(split_i: float, split_v: float) -> list[tuple[float, float]]:
    """(Delta E^i, Delta E^v) pairs of the coexistence window (eq:window; AIMMS's B14): the run's pair, equal splits,
    splits one ulp apart either way, and a grid across Table F.11's range of Delta E^i (0.12 to 0.30 eV)."""
    pairs = [(split_i, split_v), (split_v, split_v), (math.nextafter(split_v, math.inf), split_v),
             (math.nextafter(split_v, -math.inf), split_v), (split_v, split_i)]
    pairs += [(float(x), split_v) for x in np.linspace(0.0, 0.30, 16)]
    return pairs


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bunge_rotation(phi1: float, Phi: float, phi2: float) -> np.ndarray:
    """The rotation from crystal to laboratory axes for Bunge angles (Z X Z)."""
    def rz(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])

    def rx(t):
        c, s = math.cos(t), math.sin(t)
        return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])

    return rz(phi1) @ rx(Phi) @ rz(phi2)


def import_export(export: Path):
    """Import the reference modules from the export, refusing any module that comes from elsewhere."""
    sys.path.insert(0, str(export))
    modules = {name: importlib.import_module(f"{MODEL}.{name}")
               for name in ("derived_quantities", "transport_tensors", "kinetic_parameters", "parameter_files")}
    root = export.resolve()
    for name in ("material_models", "aimms"):
        module = importlib.import_module(name)
        if root not in Path(module.__file__).resolve().parents:
            raise RuntimeError(f"{name} was imported from {module.__file__}, not from the export {root}: run this "
                               "script with an interpreter on which AIMMS is not installed (python3 -I)")
    modules["__export__"] = root
    return modules


def resolve_kernel_inputs(modules, record: dict) -> dict:
    """The kernels' inputs resolved by AIMMS's code from the record's overrides, as the run resolved them."""
    kp = modules["kinetic_parameters"]
    entries = record["table_entries"]
    overrides = {name: entries[name]["value"] for name in record["provenance"]["overrides"]}
    values = kp.kinetic_parameters(trial=True, overrides=overrides)
    return {name: value for name, value in values.items() if not name.startswith("_")}


def one_ulp_change(function, inputs: list[float]) -> np.ndarray:
    """The largest change of ``function(*inputs)`` when each input alone moves by one ulp up or down: the measured
    round-off sensitivity that sets V2's tolerance of a pointwise quantity (migration plan, sec:mig-validation)."""
    base = np.asarray(function(*inputs), dtype=float)
    change = np.zeros_like(base)
    for i, value in enumerate(inputs):
        for direction in (math.inf, -math.inf):
            moved = list(inputs)
            moved[i] = math.nextafter(value, direction)
            change = np.maximum(change, np.abs(np.asarray(function(*moved), dtype=float) - base))
    return change


def geometry_vector(dq, a_m: float, c_m: float) -> list[float]:
    """The lattice geometry AIMMS's kernels receive, from a and c in metres (kinetic_parameters' arithmetic)."""
    nm = 1e-9
    a_nm, c_nm = a_m / nm, c_m / nm
    omega = dq.atomic_volume_m3(a_nm, c_nm)
    scales = dq.radius_scales_nm(a_nm, c_nm)
    burgers = dq.burgers_vectors_nm(a_nm, c_nm)
    shape = dq.pyramid_shape(dq.axial_ratio(a_nm, c_nm))
    return [omega, scales["a"] * nm, scales["sfp"] * nm, scales["sfbp"] * nm, scales["cf"] * nm, scales["cp"] * nm,
            burgers["cf"] * nm, burgers["b"] * nm, burgers["pi"] * nm, shape["s_tilde"], shape["l_tilde"],
            dq.ledge_height_nm(a_nm, c_nm) * nm]


#: The names of ``geometry_vector``'s entries, as the parameter file names them.
GEOMETRY_NAMES = ("omega", "lambda_a1", "lambda_sfp", "lambda_sfbp", "lambda_cf", "lambda_cp", "burgers_cf", "b_b",
                  "b_pi", "s_tilde", "l_tilde", "ledge_height")


def pr01_derived_quantities(modules, record: dict) -> tuple[dict, dict]:
    """The arrays and values of the case ``pr01_derived_quantities``."""
    dq, tt = modules["derived_quantities"], modules["transport_tensors"]
    kernel = resolve_kernel_inputs(modules, record)
    recorded = record["kernel_inputs_si"]
    differ = sorted(name for name in recorded if kernel.get(name) != recorded[name])
    if differ or set(kernel) != set(recorded):
        raise RuntimeError(f"the export does not resolve the run's kernel inputs bit for bit: {differ}, "
                           f"{sorted(set(kernel) ^ set(recorded))}")

    species = tuple(tt.SPECIES)
    rotations = np.array([bunge_rotation(*angles) for angles in EULER_ANGLES])
    tensors = np.empty((len(species), len(rotations), len(TEMPERATURES_K), 3, 3))
    mean = np.empty((len(species), len(TEMPERATURES_K)))
    anisotropy = np.empty((len(species), len(TEMPERATURES_K)))
    for t, temperature in enumerate(TEMPERATURES_K):
        for r, rotation in enumerate(rotations):
            by_species = tt.species_tensors(recorded, float(temperature), rotation)
            for s, name in enumerate(species):
                tensors[s, r, t] = by_species[name]
        for s, name in enumerate(species):
            mean[s, t] = tt.mean_diffusivity(recorded["d0"], recorded[f"migration_energy_{name}"], float(temperature))
            anisotropy[s, t] = tt.anisotropy(recorded[f"migration_split_{name}"], float(temperature))
    k_b = tt.BOLTZMANN_EV_PER_K
    vacancy_concentration = np.exp(-recorded["e_f_v"] / (k_b * TEMPERATURES_K))

    # V2's tolerances: the change of each AIMMS result when one of its inputs moves by one ulp
    tensor_change = np.empty_like(tensors)
    mean_change = np.empty_like(mean)
    anisotropy_change = np.empty_like(anisotropy)
    for s, name in enumerate(species):
        d0, eff, split = recorded["d0"], recorded[f"migration_energy_{name}"], recorded[f"migration_split_{name}"]
        for t, temperature in enumerate(TEMPERATURES_K):
            for r, rotation in enumerate(rotations):
                tensor_change[s, r, t] = one_ulp_change(
                    lambda d, e, x, T: tt.diffusion_tensor(d, e, x, T, rotation), [d0, eff, split, float(temperature)])
            mean_change[s, t] = one_ulp_change(tt.mean_diffusivity, [d0, eff, float(temperature)])
            anisotropy_change[s, t] = one_ulp_change(tt.anisotropy, [split, float(temperature)])
    vacancy_change = np.array([one_ulp_change(lambda e, T: math.exp(-e / (k_b * T)), [recorded["e_f_v"], float(T)])
                               for T in TEMPERATURES_K])
    geometry = np.array(geometry_vector(dq, recorded["lattice_a"], recorded["lattice_c"]))
    geometry_recorded = np.array([recorded[name] for name in GEOMETRY_NAMES])
    if not np.array_equal(geometry, geometry_recorded):
        raise RuntimeError("the export's lattice geometry is not the run's kernel inputs bit for bit")
    geometry_change = one_ulp_change(lambda a, c: geometry_vector(dq, a, c),
                                     [recorded["lattice_a"], recorded["lattice_c"]])

    pairs = np.array(split_pairs(recorded["migration_split_i"], recorded["migration_split_v"]))
    window_ratio = np.empty((len(pairs), len(TEMPERATURES_K)))
    window_open = np.empty((len(pairs), len(TEMPERATURES_K)), dtype=bool)
    window_change = np.empty_like(window_ratio)
    for q, (si, sv) in enumerate(pairs):
        for t, temperature in enumerate(TEMPERATURES_K):
            window = tt.coexistence_window(float(si), float(sv), float(temperature), refuse_below_bound=False)
            window_ratio[q, t], window_open[q, t] = window["threshold_ratio"], window["open"]
            window_change[q, t] = one_ulp_change(
                lambda a, b, T: tt.coexistence_window(a, b, T, refuse_below_bound=False)["threshold_ratio"],
                [float(si), float(sv), float(temperature)])

    at_573 = {}
    for name in species:
        e22, e33 = tt.migration_energies(recorded[f"migration_energy_{name}"], recorded[f"migration_split_{name}"])
        at_573[name] = {"E_22_eV": e22, "E_33_eV": e33,
                        "p": tt.anisotropy(recorded[f"migration_split_{name}"], 573.0),
                        "Dbar_m2_s": tt.mean_diffusivity(recorded["d0"], recorded[f"migration_energy_{name}"], 573.0)}
    derived = dq.derived_quantities()
    values = {
        "aimms_commit": AIMMS_COMMIT,
        "species": list(species),
        "boltzmann_eV_per_K": k_b,
        "derived_quantities": json.loads(json.dumps(derived, default=float)),
        "kernel_inputs_si": recorded,
        "derived_by_the_kernels": record["derived_by_the_kernels"],
        "at_573K": at_573,
        "c_v_eq_573K": math.exp(-recorded["e_f_v"] / (k_b * 573.0)),
        "vacancy_anisotropy": {str(T): tt.anisotropy(recorded["migration_split_v"], T)
                               for T in ANISOTROPY_TEMPERATURES_K},
        "euler_angles_bunge_rad": [list(angles) for angles in EULER_ANGLES],
        "geometry_names": list(GEOMETRY_NAMES),
    }
    arrays = {"temperatures_K": TEMPERATURES_K, "rotations": rotations, "tensors_m2_s": tensors,
              "mean_diffusivity_m2_s": mean, "anisotropy": anisotropy,
              "vacancy_concentration": vacancy_concentration, "geometry": geometry,
              "one_ulp_change_tensors": tensor_change, "one_ulp_change_mean_diffusivity": mean_change,
              "one_ulp_change_anisotropy": anisotropy_change, "one_ulp_change_vacancy_concentration": vacancy_change,
              "one_ulp_change_geometry": geometry_change, "split_pairs_eV": pairs, "window_threshold_ratio": window_ratio,
              "window_open": window_open, "one_ulp_change_window_threshold_ratio": window_change}
    return arrays, values


STRUCTURE = ("material_models/radiation_damage/spatially_resolved_cluster_dynamics/model/kinetics/generated/"
             "rate_equation_structure.json")


def pr02_reaction_graph(modules, record: dict) -> tuple[dict, dict]:
    """AIMMS's stoichiometry, edge by edge, as the generated structure file holds it."""
    path = modules["__export__"] / STRUCTURE
    structure = json.loads(path.read_text(encoding="utf-8"))
    edges = []
    for process in structure["process_classes"]:
        for edge in process["edges"]:
            edges.append({"label": edge["label"], "process": process["label"], "tail": edge["tail"],
                          "head": edge["head"], "role": edge["role"],
                          "deposits": [[d["entry"], d["amount"], d["coefficient"]] for d in edge["deposits"]]})
    values = {"state": structure["state"], "weights": structure["weights"], "nodes": structure["nodes"],
              "roles": structure["roles"], "checks": structure["checks"], "edges": edges,
              "amounts": {a["name"]: {"definition": a["definition"], "equation": a["equation"]}
                          for a in structure["amounts"]},
              "structure_sha256": sha256(path)}
    return {"host_weights": np.asarray(structure["weights"]["host"], dtype=np.int64)}, values


CASES = {"pr01_derived_quantities": pr01_derived_quantities, "pr02_reaction_graph": pr02_reaction_graph}


def write_bundle(out: Path, case: str, arrays: dict, values: dict, sources: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / "arrays.npz", **arrays)
    (out / "values.json").write_text(json.dumps(values, indent=1, sort_keys=True) + "\n", encoding="utf-8",
                                     newline="\n")
    files = {name: sha256(out / name) for name in ("arrays.npz", "values.json")}
    manifest = {"aimms_commit": AIMMS_COMMIT, "case": case, "files": files, "sources": sources,
                "numpy": np.__version__, "python": sys.version.split()[0],
                "written_by": "python/srcd/validation/export_aimms_references.py"}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n", encoding="utf-8",
                                       newline="\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--aimms-export", type=Path, required=True, help="the export of AIMMS at the pinned commit")
    parser.add_argument("--run", type=Path, required=True, help="a run directory of the pinned commit")
    parser.add_argument("--case", choices=sorted(CASES), required=True)
    parser.add_argument("--out", type=Path, required=True, help="the bundle's folder")
    arguments = parser.parse_args()

    if AIMMS_COMMIT not in arguments.run.name:
        raise SystemExit(f"the run {arguments.run.name} was not made at the pinned commit {AIMMS_COMMIT}")
    modules = import_export(arguments.aimms_export)
    record_path = arguments.run / "parameters_used.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))

    first = CASES[arguments.case](modules, record)
    second = CASES[arguments.case](modules, record)
    for name in first[0]:
        if not np.array_equal(first[0][name], second[0][name]):
            raise RuntimeError(f"the case does not recompute bit for bit: {name}")
    if json.dumps(first[1], sort_keys=True) != json.dumps(second[1], sort_keys=True):
        raise RuntimeError("the case's values do not recompute bit for bit")

    sources = {"run": arguments.run.name, "parameters_used.json": sha256(record_path)}
    write_bundle(arguments.out, arguments.case, *first, sources)


if __name__ == "__main__":
    main()
