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

``pr03_closure``
    The log-normal closure, the family geometry and the capture efficiencies (PR 3): AIMMS's compiled module
    ``zircaloy_closure_kernels`` (built from the export by AIMMS's own bridge, given by ``--closure-module``)
    evaluated on the requests of ``closure_requests.py``, with each result's one-ulp change; and AIMMS's record of
    the boundary-element capacitances (B07), ``reference/capacitances_bem.json`` of its tests.

Usage::

    python3 -I export_aimms_references.py --aimms-export DIR --run RUN_DIR --case pr01_derived_quantities --out DIR
    python3 -I export_aimms_references.py ... --case pr03_closure --closure-module PATH_TO_PYD --out DIR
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

sys.path.insert(0, str(Path(__file__).resolve().parent))   # python -I does not put the script's folder on the path
import closure_requests  # noqa: E402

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


CAPACITANCE_RECORD = ("validation/tests/radiation_damage/spatially_resolved_cluster_dynamics/reference/"
                      "capacitances_bem.json")

#: The kernel inputs the requests of PR 3 read.
CLOSURE_INPUTS = ("omega", "lattice_a", "lattice_c", "s_tilde", "l_tilde", "z0_v", "z0_i", "z_n", "chi", "c_sfp",
                  "c_sfbp", "reference_temperature", "rho_n_0", "nature_asymmetry")


def closure_inputs(record: dict) -> dict:
    recorded = record["kernel_inputs_si"]
    names = list(CLOSURE_INPUTS)
    names += [f"lambda_{k}" for k in closure_requests.FAMILIES]
    names += [f"edge_component_{k}" for k in closure_requests.FAMILIES]
    names += [f"migration_split_{m}" for m in closure_requests.SPECIES]
    return {name: recorded[name] for name in names}


def load_closure_module(path: Path):
    """AIMMS's compiled closure module, loaded from the file its bridge built from the export."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("zircaloy_closure_kernels", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def aimms_closure(m, request: tuple) -> list[float]:
    """One request evaluated by AIMMS's binding of the same function."""
    op, *x = request
    if op == "params":
        n, c, q, eps = x
        return [m.mean_size(n, c, q), m.width(n, c, q, eps), m.log_mean(n, c, q, eps), m.log_variance(n, c, q, eps)]
    if op == "fmom":
        return [m.fractional_moment(*x)]
    if op == "fmomd":
        value, d = m.fractional_moment_derivatives(*x)
        return [value, *d]
    if op == "wratio":
        return [m.weighted_moment_ratio(*x)]
    if op == "wpow":
        return [m.width_power(*x)]
    if op == "perim":
        return [m.perimeter_factor(*x)]
    if op == "dens":
        return [m.density(*x)]
    if op == "densd":
        value, d = m.density_derivatives(*x)
        return [value, *d]
    if op in ("gate", "gated"):
        n, c, q, threshold, j, above, eps = x
        if op == "gated":
            value, d = m.gate_derivatives(n, c, q, threshold, int(j), bool(above), eps)
            return [value, *d]
        function = m.gate_above if above else m.gate_below
        return [function(n, c, q, threshold, int(j), eps)]
    if op == "step":
        return [m.smooth_step(*x)]
    if op == "act":
        return [m.activation(*x)]
    if op == "actd":
        value, d = m.activation_derivatives(*x)
        return [value, *d]
    if op == "len":
        return [m.length_of_size(*x)]
    if op == "size":
        return [m.size_of_length(*x)]
    if op == "loopr":
        return [m.loop_radius_scale(*x)]
    if op == "loopc":
        return [m.loop_content(*x)]
    if op == "pyrc":
        return [m.pyramid_content(*x)]
    if op == "bipc":
        return [m.bipyramid_content(*x)]
    if op == "gb":
        return [m.boundary_gate_size(*x)]
    if op == "shape":
        d = m.pyramid_shape(*x)
        return [d["tan_phi"], d["apex_height_per_edge"], d["s_tilde"], d["l_tilde"]]
    if op in ("fault", "faultpd", "edges"):
        function = {"fault": m.fault_areas, "faultpd": m.fault_areas_per_defect, "edges": m.edge_lengths}[op]
        return list(function(*x))
    if op == "total":
        return [m.total_line_length(*x)]
    if op == "aniso":
        return [m.anisotropy(*x)]
    if op == "orient":
        return [m.orientation_factor(*x)]
    if op == "charf":
        return [m.character_factor(*x)]
    if op == "bias":
        return [m.elastic_bias(*x)]
    if op == "cap":
        return [m.capture_efficiency(*x)]
    if op == "netsink":
        return [m.network_sink(*x)]
    if op == "capedge":
        return [m.capacitance_per_edge(*x)]
    if op == "sigma":
        return [m.single_cluster_capture_strength(*x)]
    if op == "sink":
        return [m.sink_density(*x)]
    if op == "sinkd":
        value, d = m.sink_density_derivatives(*x)
        return [value, *d]
    if op == "charsign":
        return [m.character_sign(*x)]
    raise KeyError(op)


def pr03_closure(modules, record: dict) -> tuple[dict, dict]:
    m = modules["__closure__"]
    inputs = closure_inputs(record)
    requests = closure_requests.requests(inputs)
    lines = [closure_requests.line(r) for r in requests]
    results, changes = [], []
    for request in requests:
        value = [float(v) for v in aimms_closure(m, request)]
        if len(value) != closure_requests.outputs(request[0]):
            raise RuntimeError(f"{request[0]} gave {len(value)} numbers")
        positions = closure_requests.perturbable(request)
        base = np.asarray(value)
        change = np.zeros_like(base)
        for i in positions:
            for direction in (math.inf, -math.inf):
                moved = list(request)
                moved[1 + i] = math.nextafter(float(request[1 + i]), direction)
                other = np.asarray([float(v) for v in aimms_closure(m, tuple(moved))])
                with np.errstate(invalid="ignore"):
                    step = np.abs(other - base)
                change = np.maximum(change, np.where(np.isnan(step), np.inf, step))
        results += value
        changes += list(change)
    capacitances = json.loads((modules["__export__"] / CAPACITANCE_RECORD).read_text(encoding="utf-8"))
    values = {"inputs": inputs, "requests": len(requests), "requests_sha256": closure_requests.digest(lines),
              "anisotropies": closure_requests.anisotropies(inputs), "capacitances_bem": capacitances,
              "closure_module_sha256": modules["__closure_sha256__"],
              "closure_module_source": modules["__closure_source__"]}
    arrays = {"results": np.asarray(results, dtype=float),
              "one_ulp_change": np.asarray(changes, dtype=float)}
    return arrays, values


CASES = {"pr01_derived_quantities": pr01_derived_quantities, "pr02_reaction_graph": pr02_reaction_graph,
         "pr03_closure": pr03_closure}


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
    parser.add_argument("--closure-module", type=Path,
                        help="pr03_closure: AIMMS's zircaloy_closure_kernels built from the export by its bridge")
    arguments = parser.parse_args()

    if AIMMS_COMMIT not in arguments.run.name:
        raise SystemExit(f"the run {arguments.run.name} was not made at the pinned commit {AIMMS_COMMIT}")
    modules = import_export(arguments.aimms_export)
    if arguments.case == "pr03_closure":
        if arguments.closure_module is None:
            raise SystemExit("pr03_closure needs --closure-module")
        source = json.loads((arguments.closure_module.parent / "aimms_build_source.json").read_text(encoding="utf-8"))
        closure_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "kinetics" / "closure").resolve()
        if Path(source["source_dir"]).resolve() != closure_folder:
            raise SystemExit(f"the closure module was not built from the export's {closure_folder}")
        modules["__closure__"] = load_closure_module(arguments.closure_module)
        modules["__closure_sha256__"] = sha256(arguments.closure_module)
        modules["__closure_source__"] = {"source_fingerprint": source["source_fingerprint"]}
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
