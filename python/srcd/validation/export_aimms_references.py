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

``pr04_basal``
    The basal chain and its emission (PR 4): AIMMS's compiled module ``zircaloy_kinetics_kernels`` (built from the
    export by AIMMS's own bridge, given by ``--kinetics-module``) evaluated on the requests of ``basal_requests.py``
    with the run's parameter array, and each result's one-ulp change: every numeric argument of the request and every
    basal input of the array (``basal_requests.ARRAY_INPUTS``) moved by one ulp in turn. The array is
    ``kinetic_parameters.parameter_array`` of the inputs resolved again from the record, checked equal to the record's
    ``kernel_inputs_si`` bit for bit.

``pr05_kinetics``
    The kinetics (PR 5): AIMMS's compiled module ``zircaloy_kinetics_kernels`` (as for pr04_basal) evaluated on the
    request set ``kinetics_requests.py`` wrote (``--requests``) with the run's parameter array: at every request the
    derivative, the firing rate of every edge (AIMMS's 169, with their labels), the ledger and inventory sums; the
    process contributions and the Jacobian with its ledger rows at the requests the set picks; and each number's one-ulp
    change, every state entry, every condition and every kernel input of the array MoDELib reads
    (``KINETICS_IGNORED_INPUTS`` are AIMMS's terms beyond the manuscript, which MoDELib refuses unless off) moved by one
    ulp in turn. The request set is kept in the bundle.

``pr06_mean_field``
    The mean field (PR 6): AIMMS's compiled module ``zircaloy_surrogate_kernels`` (built from the export by AIMMS's own
    bridge into ``AIMMS_CACHE``, named by ``--surrogate-module``) driven by the driver's own ``run_surrogate`` with the
    run's configuration, at the run's tolerances and at tolerances ten times tighter (AIMMS's sensitivity s_A of the
    plan's V2); the run's recorded trajectory (``trajectory.npz``, made on macOS arm64) beside them; at every state the
    visible loops of eq:visible-observables at the 2 nm cut by habit and the families' densities, diameters and widths
    (``visible_observables``, ``loop_populations``); CVODE's statistics. The run was made at 65d257a, before the pinned
    commit (``RUN_EXCEPTIONS``).

Usage::

    python3 -I export_aimms_references.py --aimms-export DIR --run RUN_DIR --case pr01_derived_quantities --out DIR
    python3 -I export_aimms_references.py ... --case pr03_closure --closure-module PATH_TO_PYD --out DIR
    python3 -I export_aimms_references.py ... --case pr04_basal --kinetics-module PATH_TO_PYD --out DIR
    python3 -I export_aimms_references.py ... --case pr05_kinetics --kinetics-module PATH_TO_PYD --requests FILE --out DIR
    python3 -I export_aimms_references.py ... --case pr06_mean_field --surrogate-module PATH_TO_PYD --out DIR
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import json
import math
import platform
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))   # python -I does not put the script's folder on the path
import basal_requests  # noqa: E402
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


def load_module(path: Path, name: str):
    """An AIMMS compiled module, loaded from the file its bridge built from the export."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def basal_conditions(temperature_k: float) -> dict:
    """AIMMS's ``compiled_kinetics.conditions(T)`` with no other argument: the material point at T, nothing else on."""
    return {"temperature_k": float(temperature_k), "displacement_rate_dpa_s": 0.0, "boundary_distance_m": 0.0,
            "grain_boundary_sink_strength_m2": 0.0}


def gate_numbers(g: dict) -> list[float]:
    return [g["gate"], float(g["iterations"]), 1.0 if g["converged"] else 0.0, 1.0 if g["at_floor"] else 0.0]


def aimms_basal(m, array: np.ndarray, names: list[str], request: tuple) -> list[float]:
    """One request evaluated by AIMMS's binding of the same function, with the parameter array given."""
    op, *x = request

    def with_kappa(kappa):
        if kappa == -1.0:
            return array
        a = array.copy()
        a[names.index("kappa_p")] = kappa
        return a

    if op == "diag":
        d = m.basal_diagnostics(array, x[0])
        out = gate_numbers(d["gates"]["col"]) + gate_numbers(d["gates"]["bcol"]) + gate_numbers(d["gates"]["coal"])
        out += [d["m_min"][k] for k in basal_requests.FAMILIES]
        out += [d["m_dis"]["sfp"], d["m_dis"]["sfbp"]]
        out += [d["fault_energy_mev"][s] for s in basal_requests.STATES]
        return out + [d["nu_col"], d["nu_bcol"], d["rate_prefactor"], d["barrier_reduction_ev"]]
    if op == "gates":
        kappa, top = x
        d = m.collapse_gates(array, kappa, top)
        return gate_numbers(d["col"]) + gate_numbers(d["bcol"]) + gate_numbers(d["coal"])
    if op == "energy":
        state, size, kappa = x
        d = m.basal_energies(with_kappa(kappa), state, np.array([size]))
        return [float(np.asarray(d[k])[0]) for k in ("formation_energy_ev", "line_coefficient_j", "self_energy_slope_ev",
                                                     "binding_energy_ev")] + [d["fault_energy_ev"]]
    if op == "trans":
        t, size, kappa = x
        return [float(np.asarray(m.transition_energies(with_kappa(kappa), t, np.array([size])))[0])]
    if op == "rate":
        t, size, temperature, gate = x
        d = m.collapse_rates(array, t, np.array([size]), temperature, gate)
        return [float(np.asarray(d[k])[0]) for k in ("driving_force", "barrier_ev", "rate")] + [d["rate_at_gate"]]
    if op == "emit":
        state, size, temperature, z, d = x
        return [float(np.asarray(m.single_cluster_emission_rates(array, state, np.array([size]), temperature, z, d))[0])]
    if op == "cavity":
        size, gamma, temperature, z, d = x
        r = m.cavity_reference(array, np.array([size]), gamma, temperature, z, d)
        return [r["energy_prefactor_ev"], float(np.asarray(r["binding_energy_ev"])[0]),
                float(np.asarray(r["emission_rate"])[0])]
    if op == "rule":
        nodes, weights = m.gauss_hermite_rule(int(x[0]))
        return [float(v) for v in nodes] + [float(v) for v in weights]
    if op == "family":
        state, n, c, q, _z, _d, temperature, nodes = x
        r = m.family_emission(array, basal_conditions(temperature), state, n, c, q, int(nodes))
        return [r[k] for k in ("mean_rate", "size_weighted_rate", "emission_rate", "emission_size", "equilibrium_vacancy")]
    if op == "zd":
        out = []
        for state in ("sfp", "sfbp"):
            r = m.family_emission(array, basal_conditions(x[0]), state, 1e-9, 1e-7, 1e-5, 16)
            out.append(r["capture_efficiency_v"])
        return out + [r["vacancy_diffusivity"]]
    raise KeyError(op)


def pr04_basal(modules, record: dict) -> tuple[dict, dict]:
    m = modules["__kinetics__"]
    names = list(m.parameter_names())
    resolved = resolve_kernel_inputs(modules, record)
    array = np.ascontiguousarray(modules["kinetic_parameters"].parameter_array(resolved), dtype=float)
    recorded = np.array([record["kernel_inputs_si"][name] for name in names], dtype=float)
    if not np.array_equal(array, recorded):
        raise RuntimeError("the parameter array differs from the record's kernel_inputs_si")
    family_zd = {}
    for temperature in basal_requests.FAMILY_TEMPERATURES:
        z_sfp, z_sfbp, d = aimms_basal(m, array, names, ("zd", temperature))
        family_zd[repr(temperature)] = {"sfp": [z_sfp, d], "sfbp": [z_sfbp, d]}
    requests = basal_requests.requests(family_zd, record["kernel_inputs_si"]["kappa_p"])
    lines = [basal_requests.line(r) for r in requests]
    base = []
    for request in requests:
        value = [float(v) for v in aimms_basal(m, array, names, request)]
        if len(value) != basal_requests.outputs(request):
            raise RuntimeError(f"{request[0]} gave {len(value)} numbers")
        base.append(np.asarray(value))
    changes = [np.zeros_like(b) for b in base]

    def widen(i, other):
        with np.errstate(invalid="ignore"):
            step = np.abs(np.asarray(other, dtype=float) - base[i])
        changes[i] = np.maximum(changes[i], np.where(np.isnan(step), np.inf, step))

    # every numeric argument of a request, one at a time
    for i, request in enumerate(requests):
        for position in basal_requests.perturbable(request):
            for direction in (math.inf, -math.inf):
                moved = list(request)
                moved[1 + position] = math.nextafter(float(request[1 + position]), direction)
                widen(i, aimms_basal(m, array, names, tuple(moved)))
    # every basal input of the array, one at a time, for every request
    for name in basal_requests.ARRAY_INPUTS:
        index = names.index(name)
        for direction in (math.inf, -math.inf):
            moved = array.copy()
            moved[index] = math.nextafter(array[index], direction)
            for i, request in enumerate(requests):
                try:
                    widen(i, aimms_basal(m, moved, names, request))
                except (ValueError, RuntimeError):
                    changes[i] = np.full_like(base[i], np.inf)
    values = {"requests": len(requests), "requests_sha256": basal_requests.digest(lines), "family_zd": family_zd,
              "file_kappa_p": record["kernel_inputs_si"]["kappa_p"], "parameter_names": names,
              "kinetics_module_sha256": modules["__kinetics_sha256__"],
              "kinetics_module_source": modules["__kinetics_source__"]}
    arrays = {"results": np.concatenate(base), "one_ulp_change": np.concatenate(changes)}
    return arrays, values


#: AIMMS's kernel inputs for terms beyond the manuscript (sec:mig-scope of the migration plan): MoDELib refuses them
#: unless they are off, so they are not moved by one ulp (a move would switch on a term MoDELib does not carry).
KINETICS_IGNORED_PREFIXES = ("k_shadow", "k_dis_", "activation_energy_k_dis", "renucleated_fraction",
                             "retained_content_fraction", "r_trap")
KINETICS_CONDITION_KEYS = ("temperature_k", "displacement_rate_dpa_s", "boundary_distance_m",
                           "grain_boundary_sink_strength_m2", "network_density_multiplier", "prismatic_cascade_partition",
                           "prismatic_cascade_activation_energy_ev", "prismatic_nucleus_size", "boundary_gradient_v",
                           "boundary_gradient_i", "boundary_gradient_2i", "boundary_gradient_3i")


def kinetics_numbers(m, state, array, cond, options) -> np.ndarray:
    """derivative (43), edge rates (169), ledger rates and scales (4), inventory rate, its open part and its scale."""
    e = m.evaluate(np.ascontiguousarray(state, dtype=float), array, cond, options)
    return np.concatenate([np.asarray(e["derivative"], float), np.asarray(e["edge_rates"], float),
                           np.asarray(e["ledger_rate"], float), np.asarray(e["ledger_scale"], float),
                           [e["host_inventory_rate"], e["source_sink_inventory_rate"], e["host_inventory_scale"]]])


def kinetics_processes(m, state, array, cond, options) -> np.ndarray:
    e = m.evaluate(np.ascontiguousarray(state, dtype=float), array, cond, options)
    return np.asarray(e["process_contributions"], float).ravel()


def kinetics_jacobian(m, state, array, cond, options) -> np.ndarray:
    return np.asarray(m.jacobian_with_ledgers(np.ascontiguousarray(state, dtype=float), array, cond, options),
                      float).ravel()


def one_ulp_kinetics(function, m, state, array, names, cond, options) -> tuple[np.ndarray, np.ndarray]:
    """The value and its largest change over the one-ulp moves of every state entry, condition and read input."""
    base = function(m, state, array, cond, options)
    change = np.zeros_like(base)

    def widen(other):
        nonlocal change
        with np.errstate(invalid="ignore"):
            step = np.abs(other - base)
        change = np.maximum(change, np.where(np.isnan(step), np.inf, step))

    for i in range(len(state)):
        for direction in (math.inf, -math.inf):
            moved = state.copy()
            moved[i] = math.nextafter(state[i], direction)
            widen(function(m, moved, array, cond, options))
    for key in KINETICS_CONDITION_KEYS:
        if key not in cond:
            continue
        for direction in (math.inf, -math.inf):
            widen(function(m, state, array, {**cond, key: math.nextafter(cond[key], direction)}, options))
    for i, name in enumerate(names):
        if name.startswith(KINETICS_IGNORED_PREFIXES):
            continue
        for direction in (math.inf, -math.inf):
            moved = array.copy()
            moved[i] = math.nextafter(array[i], direction)
            try:
                widen(function(m, state, moved, cond, options))
            except (ValueError, RuntimeError):
                change = np.full_like(base, np.inf)
    return base, change


def pr05_kinetics(modules, record: dict) -> tuple[dict, dict]:
    import kinetics_requests
    m = modules["__kinetics__"]
    requests = modules["__requests__"]
    names = list(m.parameter_names())
    resolved = resolve_kernel_inputs(modules, record)
    array = np.ascontiguousarray(modules["kinetic_parameters"].parameter_array(resolved), dtype=float)
    recorded = np.array([record["kernel_inputs_si"][name] for name in names], dtype=float)
    if not np.array_equal(array, recorded):
        raise RuntimeError("the parameter array differs from the record's kernel_inputs_si")
    closure = modules["__closure_numbers__"]
    results, changes = [], []
    jacobians, jacobian_changes, processes, process_changes = [], [], [], []
    jacobian_rows, process_rows = set(requests["jacobian"].tolist()), set(requests["process"].tolist())
    for r, (word, row, state) in enumerate(zip(requests["words"], requests["conditions"], requests["states"])):
        cond = kinetics_requests.aimms_conditions(row)
        options = kinetics_requests.aimms_options(str(word), closure)
        state = np.asarray(state, dtype=float)
        value, change = one_ulp_kinetics(kinetics_numbers, m, state, array, names, cond, options)
        results.append(value)
        changes.append(change)
        if r in jacobian_rows:
            value, change = one_ulp_kinetics(kinetics_jacobian, m, state, array, names, cond, options)
            jacobians.append(value)
            jacobian_changes.append(change)
        if r in process_rows:
            value, change = one_ulp_kinetics(kinetics_processes, m, state, array, names, cond, options)
            processes.append(value)
            process_changes.append(change)
    edges = [e["label"] for e in m.edge_table()]
    values = {"requests": int(len(requests["words"])), "requests_sha256": kinetics_requests.digest(requests),
              "edge_labels": edges, "process_labels": list(m.process_labels()), "parameter_names": names,
              "closure": closure, "kinetics_module_sha256": modules["__kinetics_sha256__"],
              "kinetics_module_source": modules["__kinetics_source__"],
              "ignored_inputs": [n for n in names if n.startswith(KINETICS_IGNORED_PREFIXES)],
              "ignored_inputs_values": {n: float(array[i]) for i, n in enumerate(names)
                                        if n.startswith(KINETICS_IGNORED_PREFIXES)}}
    arrays = {key: np.asarray(requests[key]) for key in requests}
    arrays.update({"results": np.array(results), "one_ulp_change": np.array(changes, dtype=np.float32),
                   "jacobian_results": np.array(jacobians), "jacobian_one_ulp_change": np.array(jacobian_changes, dtype=np.float32),
                   "process_results": np.array(processes),
                   "processes_one_ulp_change": np.array(process_changes, dtype=np.float32)})
    for key in ("one_ulp_change", "jacobian_one_ulp_change", "processes_one_ulp_change"):
        # float32 holds the tolerance's size; rounded up so that it never shrinks below the measured change
        arrays[key] = np.nextafter(arrays[key], np.float32(np.inf)).astype(np.float32)
    return arrays, values


#: Runs made before the pinned commit that a case may read, each with the reason it stands for the pinned commit. The
#: case checks what can be checked from the export: the kernel inputs resolved again equal the record's bit for bit.
RUN_EXCEPTIONS = {
    "20261202_171251_af2cef4_stage_m_harte_0p5um_16g_to30dpa":
        "the polycrystal of sec:results-polycrystal, made at af2cef4, a sibling of 908940e: between the two the model's "
        "folder differs by one key of march_driver.CRYSTAL_PARAMETERS (growth_factor, a mesh generator's option this run "
        "does not use) and the deleted study that launched it; only its record is read",
    "20261202_001907_65d257a_zry2_573K_mean_field_to_30dpa":
        "the mean-field run of tab:zry2-crystal-size, made at 65d257a, an ancestor of 908940e; between the two the "
        "model's folder differs by one line of march_driver.py (CRYSTAL_PARAMETERS gains growth_factor, which the "
        "surrogate does not read), and the run's 162 kernel inputs equal those of the 908940e runs bit for bit",
    "20261202_002010_65d257a_zry2_573K_cube_100nm_to_30dpa_compact_nsub2":
        "the reported 100 nm run of tab:zry2-crystal-size, made at 65d257a, an ancestor of 908940e; between the two "
        "the model's folder and the fast step's solver differ by the same one line of march_driver.py, and the seed "
        "is computed again here at 908940e from the run's resolved inputs, checked against the record",
    "20261202_002015_65d257a_zry2_573K_cube_300nm_to_30dpa_compact_nsub2":
        "the reported 300 nm run of tab:zry2-crystal-size, made at 65d257a as the 100 nm run; only its record is read",
    "20261202_002047_65d257a_zry2_573K_cube_600nm_to_30dpa_compact_nsub2":
        "the reported 600 nm run of tab:zry2-crystal-size, made at 65d257a as the 100 nm run; only its record is read, "
        "with the study's own comparison.json (manuscript_section_6_1), against which the measures are checked",
    "20261202_000105_65d257a_zry2_573K_cube_100nm_to_30dpa":
        "the refined calculation of the 100 nm cube in the text of tab:zry2-crystal-size (12,549 nodes, four "
        "substeps), made at 65d257a as the run above; only its record is read (its trajectory and checkpoints), never "
        "computed again here",
}

MEAN_FIELD_CUT_NM = 2.0
MEAN_FIELD_HABITS = ("prismatic", "basal")


def mean_field_observables(vo, lp, states: np.ndarray, values: dict) -> dict:
    """At every state: the visible loops by habit at the 2 nm cut (density m^-3, diameter m; eq:visible-observables)
    and the families' number densities, mean diameters and widths (loop_populations.populations)."""
    habits = []
    for habit in MEAN_FIELD_HABITS:
        p = vo.habit_visible_observables(states, values, MEAN_FIELD_CUT_NM, habit)
        habits += [p["density_m3"], p["diameter_m"]]
    pop = lp.populations(states, values)
    return {"habits": np.stack(habits, axis=1), "family_density": pop["number_density_m3"],
            "family_diameter": pop["mean_diameter_m"], "family_width": pop["width"]}


def pr06_mean_field(modules, record: dict) -> tuple[dict, dict]:
    sd, vo, lp = modules["__driver__"], modules["__visible__"], modules["__populations__"]
    resolved = resolve_kernel_inputs(modules, record)
    names = list(modules["kinetic_parameters"].PARAMETER_NAMES)
    if any(float(resolved[n]) != float(record["kernel_inputs_si"][n]) for n in names):
        raise RuntimeError("the kernel inputs differ from the record's kernel_inputs_si")
    c = modules["__configuration__"]
    trajectory = modules["__trajectory__"]

    def configure(rtol: float, atol: float):
        return sd.configure("surrogate_reference", RUN=c["RUN"], PARAMETERS=c["PARAMETERS"],
                            PARAMETER_OVERRIDES=c["PARAMETER_OVERRIDES"], MODEL_CONTROLS=c["MODEL_CONTROLS"],
                            SPECIMEN=c["SPECIMEN"], IRRADIATION=c["IRRADIATION"], INITIAL=c["INITIAL"],
                            ANNEAL=c["ANNEAL"], SOLVER={**c["SOLVER"], "rtol": rtol, "atol": atol},
                            OUTPUT={"snapshot_doses": c["OUTPUT"]["snapshot_doses"], "figures": False, "results": False})

    rtol, atol = float(c["SOLVER"]["rtol"]), float(c["SOLVER"]["atol"])
    runs = {"rerun": sd.run_surrogate(configure(rtol, atol), None, verbose=False),
            "tight": sd.run_surrogate(configure(rtol / 10.0, atol / 10.0), None, verbose=False)}
    for name, run in runs.items():
        if not np.array_equal(run["times"], trajectory["time_s"]):
            raise RuntimeError(f"the {name} run's output times differ from the record's")
    values = runs["rerun"]["values"]
    arrays = {"time_s": trajectory["time_s"], "dose_dpa": trajectory["dose_dpa"],
              "recorded_state": trajectory["state"]}
    for name, states in (("recorded", trajectory["state"]), ("rerun", runs["rerun"]["states"]),
                         ("tight", runs["tight"]["states"])):
        if name != "recorded":
            arrays[f"{name}_state"] = states
        for key, value in mean_field_observables(vo, lp, states, values).items():
            arrays[f"{name}_{key}"] = value
    irradiation, specimen, controls = c["IRRADIATION"], c["SPECIMEN"], c["MODEL_CONTROLS"]
    statistics = {name: {k: float(v) for k, v in run["statistics"].items()} for name, run in runs.items()}
    out = {"run_exception": RUN_EXCEPTIONS[modules["__run_name__"]],
           "temperature_k": float(irradiation["temperature_K"]),
           "dose_rate_dpa_s": float(irradiation["dose_rate_dpa_s"]),
           "final_dose_dpa": float(irradiation["final_dose_dpa"]),
           "grain_boundary_sink_strength_m2": float(irradiation["grain_boundary_sink_strength_m2"]),
           "specimen": {k: (None if v is None else float(v)) for k, v in specimen.items()},
           "model_controls": controls, "options": {k: str(v) for k, v in runs["rerun"]["options"].items()},
           "settings": {"rerun": dict(runs["rerun"]["settings"]), "tight": dict(runs["tight"]["settings"])},
           "snapshot_doses": [float(d) for d in c["OUTPUT"]["snapshot_doses"]],
           "cut_nm": MEAN_FIELD_CUT_NM, "habits": list(MEAN_FIELD_HABITS),
           "habit_columns": ["prismatic_density_m3", "prismatic_diameter_m", "basal_density_m3", "basal_diameter_m"],
           "families": list(modules["__families__"]), "entry_names": [str(x) for x in trajectory["entry_names"]],
           "statistics": statistics,
           "surrogate_module_sha256": modules["__surrogate_sha256__"],
           "surrogate_module_source": modules["__surrogate_source__"],
           "trajectory_npz_sha256": modules["__trajectory_sha256__"]}
    return arrays, out


#: PR 7: the meshes of the reported runs (sec:results-single-crystal, fig:pc-mesh): name -> (the run, relative to the
#: projects folder; the mesh's stem; its kind).
PR07_MESHES = {
    "cube_100nm": ("zirconium/spatially_resolved_cluster_dynamics/runs/20261202_002010_65d257a_zry2_573K_cube_100nm_to_30dpa_compact_nsub2",
                   "crystal_cube_100nm_f10_n1_far28_d33_k0.25_seed0", "graded"),
    "cube_300nm": ("zirconium/spatially_resolved_cluster_dynamics/runs/20261202_002015_65d257a_zry2_573K_cube_300nm_to_30dpa_compact_nsub2",
                   "crystal_cube_300nm_f10_n1_far28_d33_k0.25_seed0", "graded"),
    "cube_600nm": ("zirconium/spatially_resolved_cluster_dynamics/runs/20261202_002047_65d257a_zry2_573K_cube_600nm_to_30dpa_compact_nsub2",
                   "crystal_cube_600nm_f10_n1_far28_d33_k0.25_seed0", "graded"),
    "cube_1500nm_tensor": ("zirconium/spatially_resolved_cluster_dynamics/runs/20261202_201714_908940e_zry2_573K_cube_1500nm_to_30dpa_tensor_nsub2_f10_r1.35_far100",
                           "crystal_cube_1500nm_tensor_f10_n2_r1.35_far100_seed0", "tensor"),
    "cube_600nm_tensor": ("zirconium/spatially_resolved_cluster_dynamics/runs/20261202_180217_908940e_zry2_573K_cube_600nm_to_30dpa_tensor_nsub2_f10_r1.35_far200",
                          "crystal_cube_600nm_tensor_f10_n2_r1.35_far200_seed0", "tensor"),
    "polycrystal": ("zirconium/zircaloy_polycrystal_periodic/runs/20261202_171251_af2cef4_stage_m_harte_0p5um_16g_to30dpa",
                    "polycrystal_grown_16g_L500nm_t1_ratio8_f5nm_f10nm_l4_far50_d33_k2_seed0_periodic_plateau_saturation",
                    "polycrystal"),
}


def pr07_meshes(modules, projects: Path, meshes: Path, work: Path) -> tuple[dict, dict]:
    """The reported meshes (their files' hashes, the runs' counts, the platform that made them) and AIMMS's generators
    at the pinned commit run again here: the graded and tensor cubes from their records' specs, the polycrystal from its
    record's spec and tessellation (the power diagram of the record's seeds and weights)."""
    from geometry.mesh.generation import crystal_meshes as cm, polycrystal_meshes as pm
    from geometry.generators.polycrystal_tessellation import power_diagram
    root = modules["__export__"]
    for module in (cm, pm):
        if root not in Path(module.__file__).resolve().parents:
            raise RuntimeError(f"{module.__name__} was not imported from the export")
    arrays, out = {}, {"meshes": {}}
    for name, (run, stem, kind) in PR07_MESHES.items():
        run = projects / run
        summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))["mesh"]
        provenance = json.loads((run / "provenance.json").read_text(encoding="utf-8"))
        run_record = json.loads((run / "mesh_record.json").read_text(encoding="utf-8"))
        record = json.loads((meshes / f"{stem}.json").read_text(encoding="utf-8"))
        file_sha = sha256(meshes / f"{stem}.msh")
        if record["sha256"] != file_sha or run_record.get("sha256") != file_sha:
            raise RuntimeError(f"{stem}: the file's SHA-256 is not its record's or its run's")
        entry = {"run": run.name, "stem": stem, "kind": kind, "file_sha256": file_sha,
                 "made_on": {k: provenance["machine"][k] for k in ("system", "machine")},
                 "gmsh_version": record.get("gmsh_version"),
                 "reported": {k: summary[k] for k in ("vertices", "tetrahedra", "nodes_quadratic", "free_nodes")}}
        folder = work / name
        folder.mkdir(parents=True, exist_ok=True)
        if kind in ("graded", "tensor"):
            spec = cm.CrystalSpec(**record["spec"])
            entry["spec"] = record["spec"]
            entry["reported"]["attempts"] = record["size_law"].get("attempts") if kind == "graded" else None
            result = cm.generate_crystal_mesh(spec)
            paths = cm.write_crystal_mesh(result, folder)
            msh = next(p for p in paths if p.suffix == ".msh")
            entry["rerun"] = {"vertices": int(result.measures["vertices"]), "tetrahedra": int(result.measures["tetrahedra"]),
                              "nodes_quadratic": int(result.measures["nodes_quadratic"]),
                              "face_delivered_nm": float(result.measures["face_size_delivered_nm"]),
                              "attempts": result.attempts, "file_sha256": sha256(msh), "gmsh_version": result.gmsh_version}
            if kind == "tensor":
                arrays[f"{name}_axis"] = cm.tensor_axis(spec)
        else:
            spec = pm.spec_from_record(record)
            t = record["tessellation"]
            tessellation = power_diagram(np.asarray(t["seeds"], float), np.asarray(t["weights"], float),
                                         np.asarray(t["cell"], float), "periodic")
            result = pm.generate_polycrystal_mesh(spec, tessellation=tessellation)
            paths = pm.write_polycrystal_mesh(result, folder)
            msh = next(p for p in paths if p.suffix == ".msh")
            measures = pm.polycrystal_measures(result)
            entry["reported"]["attempts"] = record["size_law"]["attempts"]
            entry["reported"]["grain_boundary_faces"] = record["measures"]["grain_boundary_faces"]
            entry["rerun"] = {"vertices": int(measures["vertices"]), "tetrahedra": int(measures["tetrahedra"]),
                              "nodes_quadratic": int(measures["nodes_quadratic"]),
                              "grain_boundary_faces": int(measures["grain_boundary_faces"]),
                              "attempts": result.size_law["attempts"], "file_sha256": sha256(msh),
                              "gmsh_version": result.gmsh_version,
                              "regularization": result.regularization}
        out["meshes"][name] = entry
        print(f"{name}: reported {entry['reported']['nodes_quadratic']} nodes, rerun here {entry['rerun']['nodes_quadratic']}",
              flush=True)
    out["platform"] = {"system": platform.system(), "machine": platform.machine()}
    return arrays, out


#: PR 8: the run whose seed fast step is compared (the 100 nm cube of tab:zry2-crystal-size) and its mesh's stem.
PR08_RUN = "20261202_002010_65d257a_zry2_573K_cube_100nm_to_30dpa_compact_nsub2"
PR08_MESH = "crystal_cube_100nm_f10_n1_far28_d33_k0.25_seed0"
#: The fast step's tolerances that V2's sensitivity divides tenfold (sec:fem, eq:forcing).
PR08_TOLERANCES = ("tolerance", "gmres_tolerance", "forcing_first", "forcing_factor", "forcing_floor")


def pr08_fast_step(modules, record: dict) -> tuple[dict, dict]:
    """The seed's fast step (sec:split: the march begins with a fast step on the seed, from the pure-diffusion solution)
    on the reported 100 nm mesh, by AIMMS's compiled march at the pinned commit with the run's configuration: the run's
    settings, and every tolerance of the fast step divided by ten (V2's sensitivity)."""
    sd, md, cm, layout = modules["__driver__"], modules["__march_driver__"], modules["__compiled_march__"], modules["__layout__"]
    from geometry.io import read_gmsh
    from geometry.mesh import TetrahedralMesh
    from geometry.mesh.lagrange_tetrahedra import quadratic_connectivity
    c = modules["__configuration__"]
    cfg = sd.configure(c["preset"], **{k: c[k] for k in sd.DEFAULTS if k in c})
    values = sd.parameters(cfg)
    resolved = resolve_kernel_inputs(modules, record)
    if any(float(resolved[n]) != float(record["kernel_inputs_si"][n]) for n in modules["kinetic_parameters"].PARAMETER_NAMES):
        raise RuntimeError("the kernel inputs differ from the record's kernel_inputs_si")
    array = modules["kinetic_parameters"].parameter_array(values)
    if not np.array_equal(array, modules["kinetic_parameters"].parameter_array(resolved)):
        raise RuntimeError("the driver's parameters are not the record's")
    mesh_record = modules["__mesh_record__"]
    scale = md.mesh_scale_m(cfg, mesh_record)
    raw = read_gmsh(modules["__mesh_path__"])
    mesh = TetrahedralMesh(np.asarray(raw.vertices, dtype=float) * scale, raw.tetrahedra, raw.regions)
    _, edges, nodes = quadratic_connectivity(np.asarray(mesh.vertices, dtype=float), np.asarray(mesh.tetrahedra, dtype=np.int64))
    irr, controls = cfg["IRRADIATION"], cfg["MODEL_CONTROLS"]
    conditions = cm.conditions(float(irr["temperature_K"]), 0.0, **sd.specimen_conditions(cfg))
    options = cm.options(cfg["MESH"]["faces"], thermal_emission=controls["thermal_emission"],
                         basal_chain=controls["basal_chain"], **sd.closure_options(controls), **sd.trap_options(controls),
                         **sd.shadow_options(controls))
    sets = md.face_sets(cfg, mesh, mesh_record, scale)

    def seed(divide: float):
        base = md.march_settings(cfg)
        fast = {**cm.MANUSCRIPT_SETTINGS["fast"], **base["fast"]}
        settings = {**base, "fast": {**fast, **{k: float(fast[k]) / divide for k in PR08_TOLERANCES}}}
        buffer = np.zeros((len(nodes), layout.STATE_SIZE))
        buffer[:] = sd.initial_state(cfg, values)
        march = cm.march(buffer, mesh, sets, array, conditions, options, sd.schedule(cfg), settings, rotations={},
                         quadrature=cfg["FAST_STEP"]["quadrature"])
        if not np.allclose(march.nodes(), nodes, rtol=0.0, atol=1e-12 * float(np.abs(nodes).max())):
            raise RuntimeError("the march's node order differs from the quadratic connectivity")
        fast = dict(march.fast_step(0.0, "cold"))
        weights = np.asarray(march.node_weights())
        mobile = buffer[:, layout.MOBILE_BEGIN:layout.MOBILE_BEGIN + layout.MOBILE_COUNT].copy()
        return mobile, fast, weights, settings["fast"], np.asarray(march.production()), np.asarray(march.dirichlet_values())

    rerun, fast, weights, settings, production, dirichlet = seed(1.0)
    tight, fast_tight, _, settings_tight, _, _ = seed(10.0)
    trajectory = modules["__trajectory__"]
    recorded = np.asarray(trajectory["state"][0][layout.MOBILE_BEGIN:layout.MOBILE_BEGIN + layout.MOBILE_COUNT], dtype=float)
    means = lambda field: (weights @ field) / weights.sum()   # noqa: E731  (march_driver.volume_means)
    arrays = {"edges": np.asarray(edges, dtype=np.int32), "vertex_count": np.int64(len(mesh.vertices)),
              "node_weights_m3": weights,
              "rerun_field": rerun, "tight_field": tight,
              "recorded_means": recorded, "rerun_means": means(rerun), "tight_means": means(tight)}
    keep = ("newton_iterations", "gmres_iterations", "gmres_total", "converged", "errors", "residual_norms", "floored",
            "start", "coarse_factorizations")
    summary = json.loads((modules["__run_dir__"] / "summary.json").read_text(encoding="utf-8"))
    out = {"run": PR08_RUN, "run_exception": RUN_EXCEPTIONS[PR08_RUN], "mesh": PR08_MESH,
           "mesh_sha256": modules["__mesh_sha256__"],
           "temperature_k": float(irr["temperature_K"]), "dose_rate_dpa_s": float(irr["dose_rate_dpa_s"]),
           "specimen": {k: (None if v is None else float(v)) for k, v in cfg["SPECIMEN"].items()},
           "model_controls": controls, "options": {k: str(v) for k, v in options.items()},
           "conditions": {k: (float(v) if isinstance(v, (int, float)) else v) for k, v in conditions.items()},
           "settings": {"rerun": settings, "tight": settings_tight},
           "production_per_s": production.tolist(), "dirichlet_values": dirichlet.tolist(),
           "recorded_production_per_s": summary["production_per_s"], "recorded_dirichlet_values": summary["dirichlet_values"],
           "recorded_seed": {k: summary["seed_fast_step"][k] for k in keep},
           "rerun_seed": {k: fast[k] for k in keep}, "tight_seed": {k: fast_tight[k] for k in keep},
           "made_on": modules["__made_on__"], "platform": {"system": platform.system(), "machine": platform.machine()},
           "march_module_sha256": modules["__march_sha256__"], "march_module_source": modules["__march_source__"],
           "trajectory_npz_sha256": modules["__trajectory_sha256__"]}
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


#: PR 9: the refined calculation of the 100 nm cube (12,549 nodes, four substeps), the text of tab:zry2-crystal-size's
#: section, made at 65d257a as the run of PR 8.
PR09_REFINED_RUN = "20261202_000105_65d257a_zry2_573K_cube_100nm_to_30dpa"
PR09_REFINED_MESH = "crystal_cube_100nm_f10_n2_far20_d33_k1_seed0"
#: The visibility cut of tab:zry2-crystal-size (its caption: the same 2 nm cut for the mean field and the cubes).
PR09_CUT_NM = 2.0
#: The march's tolerances that V2's sensitivity divides tenfold: the slow step's (SOLVER) and the fast step's.
PR09_SLOW_TOLERANCES = ("rtol", "atol")
PR09_FAST_TOLERANCES = ("tolerance", "forcing_first", "forcing_factor", "forcing_floor")


def whole_crystal_visible(modules, states: np.ndarray, values: dict, volumes: np.ndarray) -> np.ndarray:
    """tab:zry2-crystal-size's entries at every state of ``states`` (snapshots x nodes x 43): the visible counts of the
    nodal mixture (eq:mixture) over the whole crystal, per habit: N = sum_A V_A N_vis,A / sum_A V_A and the
    count-weighted mean diameter d = sum_A V_A N_vis,A d_vis,A / sum_A V_A N_vis,A, with AIMMS's own
    eq:visible-observables at each node (visible_observables.habit_visible_observables, the 2 nm cut). Columns: N_a
    (1/m^3), d_a (m), N_c, d_c."""
    vo = modules["__visible__"]
    out = np.zeros((len(states), 4))
    total = float(volumes.sum())
    for i, nodal in enumerate(states):
        for j, habit in enumerate(("prismatic", "basal")):
            seen = vo.habit_visible_observables(nodal, values, PR09_CUT_NM, habit)
            density, diameter = np.asarray(seen["density_m3"]), np.asarray(seen["diameter_m"])
            count = float(volumes @ density)
            out[i, 2 * j] = count / total
            out[i, 2 * j + 1] = float(volumes @ (density * diameter)) / count if count > 0.0 else 0.0
    return out


def recorded_states(modules, run: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The nodal states of a run at its snapshots, from its checkpoints (one per snapshot after the seed), with their
    doses and the run's node volumes (mesh.npz)."""
    ck = modules["__checkpoints__"]
    files = sorted((run / "checkpoints").glob("checkpoint_*.arrows"))
    read = [ck.read_checkpoint(f) for f in files]
    mesh = np.load(run / "mesh.npz")
    return (np.array([r.values for r in read]), np.array([r.dose for r in read]), np.asarray(mesh["node_volume_m3"]))


def pr09_march(modules, record: dict) -> tuple[dict, dict]:
    """The 100 nm run of tab:zry2-crystal-size (sec:split, sec:slow) by AIMMS's compiled march at the pinned commit with
    the run's configuration, twice: at the run's tolerances and with every tolerance of the slow and the fast step
    divided by ten (V2's sensitivity s_A). Each march's volume means at the 19 snapshots (the trajectory the run
    records) and the table's visible entries at every snapshot (whole_crystal_visible). Beside them, the same from the
    run's own record (made on macOS: its trajectory and its checkpoints) and from the refined run's record."""
    import os
    import tempfile
    sd, md, layout = modules["__driver__"], modules["__march_driver__"], modules["__layout__"]
    c = modules["__configuration__"]
    resolved = resolve_kernel_inputs(modules, record)
    base = sd.configure(c["preset"], **{k: c[k] for k in sd.DEFAULTS if k in c})
    values = sd.parameters(base)
    if any(float(resolved[n]) != float(record["kernel_inputs_si"][n]) for n in modules["kinetic_parameters"].PARAMETER_NAMES):
        raise RuntimeError("the kernel inputs differ from the record's kernel_inputs_si")
    if not np.array_equal(modules["kinetic_parameters"].parameter_array(values),
                          modules["kinetic_parameters"].parameter_array(resolved)):
        raise RuntimeError("the driver's parameters are not the record's")

    def march(divide: float) -> dict:
        settings = {k: dict(c[k]) for k in sd.DEFAULTS if k in c and isinstance(c[k], dict)}
        settings["SOLVER"] = {**settings["SOLVER"], **{k: float(settings["SOLVER"][k]) / divide for k in PR09_SLOW_TOLERANCES}}
        settings["FAST_STEP"] = {**settings["FAST_STEP"],
                                 **{k: float(settings["FAST_STEP"][k]) / divide for k in PR09_FAST_TOLERANCES}}
        settings["MARCH"] = {**settings["MARCH"], "threads": modules["__threads__"]}
        settings["CHECKPOINT"] = {"every_snapshots": 0, "keep_last": 0, "resume_from": None}
        settings["OUTPUT"] = {**settings["OUTPUT"], "save_states": True, "figures": False, "results": False,
                              "project": None, "tag": f"pr09_divide_{divide:g}"}
        cfg = sd.configure(c["preset"], **settings)
        with tempfile.TemporaryDirectory(prefix="pr09_") as folder:
            os.environ["AIMMS_PROJECTS"] = folder
            sd.OUTPUT_ROOT = Path(folder) / "scratch"
            md.resolve_mesh_record = modules["__resolve_mesh_record__"]
            output = sd.create_output(cfg)
            result = md.run_march(cfg, output, verbose=False)
        states = np.asarray(result["states"])
        return {"means": np.asarray(result["means"]), "doses": np.asarray(result["doses"]),
                "visible": whole_crystal_visible(modules, states, values, np.asarray(result["node_volumes"])),
                "fast_steps": int(result["fast_steps"]), "slow_steps": int(result["slow_steps"]),
                "newton": [int(r["newton_iterations"]) for r in result["fast_records"]],
                "integrated": [int(r["integrated"]) for r in result["slow_records"]],
                "seed_newton": int(result["seed_fast_step"]["newton_iterations"]),
                "settings": {"slow": dict(result["settings"]["slow"]), "fast": dict(result["settings"]["fast"])}}

    rerun, tight = march(1.0), march(10.0)
    trajectory = modules["__trajectory__"]
    states, doses, volumes = recorded_states(modules, modules["__run_dir__"])
    refined_states, refined_doses, refined_volumes = recorded_states(modules, modules["__refined_run__"])
    refined = dict(np.load(modules["__refined_run__"] / "trajectory.npz"))
    arrays = {"doses_dpa": rerun["doses"], "recorded_means": np.asarray(trajectory["state"], dtype=float),
              "rerun_means": rerun["means"], "tight_means": tight["means"],
              "recorded_visible": whole_crystal_visible(modules, states, values, volumes), "recorded_visible_doses": doses,
              "rerun_visible": rerun["visible"], "tight_visible": tight["visible"],
              "refined_recorded_means": np.asarray(refined["state"], dtype=float),
              "refined_recorded_visible": whole_crystal_visible(modules, refined_states, values, refined_volumes),
              "refined_recorded_visible_doses": refined_doses}
    if not np.array_equal(np.asarray(trajectory["dose_dpa"], dtype=float), rerun["doses"]):
        raise RuntimeError("the rerun's snapshots are not the run's")
    keep = ("fast_steps", "slow_steps", "newton", "integrated", "seed_newton", "settings")
    summary = json.loads((modules["__run_dir__"] / "summary.json").read_text(encoding="utf-8"))
    out = {"run": PR08_RUN, "run_exception": RUN_EXCEPTIONS[PR08_RUN], "refined_run": PR09_REFINED_RUN,
           "refined_run_exception": RUN_EXCEPTIONS[PR09_REFINED_RUN], "mesh": PR08_MESH, "refined_mesh": PR09_REFINED_MESH,
           "mesh_sha256": modules["__mesh_sha256__"], "cut_nm": PR09_CUT_NM, "entry_names": list(layout.ENTRY_NAMES),
           "visible_columns": ["N_a_m3", "d_a_m", "N_c_m3", "d_c_m"],
           "n_sub": int(c["MARCH"]["n_sub"]), "n_fast": int(c["MARCH"]["n_fast"]),
           "neighbor_averaging": float(c["MARCH"]["neighbor_averaging"]),
           "rerun": {k: rerun[k] for k in keep}, "tight": {k: tight[k] for k in keep},
           "recorded": {"fast_steps": summary["fast_steps"], "slow_steps": summary["slow_steps"],
                        "deduplication": summary["deduplication"], "wall_s": summary["wall_s"]},
           "threads": modules["__threads__"],
           "made_on": modules["__made_on__"], "platform": {"system": platform.system(), "machine": platform.machine()},
           "march_module_sha256": modules["__march_sha256__"], "march_module_source": modules["__march_source__"],
           "trajectory_npz_sha256": modules["__trajectory_sha256__"]}
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


#: PR 10's runs (sec:results-single-crystal; the migration plan's pinned sources): tag -> run directory name.
PR10_RUNS = {
    "100": PR08_RUN,
    "300": "20261202_002015_65d257a_zry2_573K_cube_300nm_to_30dpa_compact_nsub2",
    "600": "20261202_002047_65d257a_zry2_573K_cube_600nm_to_30dpa_compact_nsub2",
    "1500": "20261202_201714_908940e_zry2_573K_cube_1500nm_to_30dpa_tensor_nsub2_f10_r1.35_far100",
    "600_tensor": "20261202_180217_908940e_zry2_573K_cube_600nm_to_30dpa_tensor_nsub2_f10_r1.35_far200",
}
#: The mesh each run read (the files' copies in --meshes, held to the runs' mesh_record.json by SHA-256).
PR10_MESHES = {
    "100": PR08_MESH, "300": "crystal_cube_300nm_f10_n1_far28_d33_k0.25_seed0",
    "600": "crystal_cube_600nm_f10_n1_far28_d33_k0.25_seed0",
    "1500": "crystal_cube_1500nm_tensor_f10_n2_r1.35_far100_seed0",
    "600_tensor": "crystal_cube_600nm_tensor_f10_n2_r1.35_far200_seed0",
}
#: The text's delta (sec:results-single-crystal, eq:mixture) and the shells of the study's boundary_profile (nm).
PR10_LAYER_NM = 50.0
PR10_SHELLS_NM = (0, 5, 10, 15, 20, 30, 40, 50, 75, 100, 125, 150, 200, 250, 301)
#: The doses of the table, and 30 dpa (the text's), at which the shells are written; eq:mixture at 30 dpa.
PR10_SHELL_DOSES = (14.5, 15.8, 16.2, 24.5, 30.0)


def pr10_volume_mixture(density: np.ndarray, diameter: np.ndarray, volumes: np.ndarray) -> tuple[float, float]:
    """The size study's volume_mixture (postprocess_study.py of the 600 nm run's manuscript_section_6_1, which wrote
    tab:zry2-crystal-size): N = sum V N / sum V, d = sum V N d / sum V N (nm there, m here)."""
    if not len(volumes):
        return 0.0, 0.0
    count = density * volumes
    total = count.sum()
    return float(total / volumes.sum()), (float(count @ diameter / total) if total else 0.0)


def pr10_region(seen: dict, volumes: np.ndarray, inside: np.ndarray) -> list[float]:
    """[fraction, nodes, N_a, d_a, N_c, d_c] over the nodes ``inside`` selects (the study's interior_mixture and
    boundary_profile entries)."""
    row = [float(volumes[inside].sum() / volumes.sum()), float(inside.sum())]
    for habit in ("prismatic", "basal"):
        row += list(pr10_volume_mixture(seen[habit][0][inside], seen[habit][1][inside], volumes[inside]))
    return row


def pr10_measures(modules, run: Path, values: dict) -> dict:
    """One run's measures from its record: the volume means (trajectory.npz), and from its checkpoints at every
    snapshot the whole crystal and the interior (d > delta); at PR10_SHELL_DOSES the shells of the distance to the
    faces, beside the prism faces and beside the basal faces (the study's face_profiles: the nearest face's axis from
    the nodes' extent, only nodes farther than delta from every other face); at 30 dpa eq:mixture of the eight loop
    families over the interior and the whole crystal (loop_populations.mixture_distribution, the families' smallest
    sizes from the run's loop_distribution.json)."""
    vo, lp, ck = modules["__visible__"], modules["__populations__"], modules["__checkpoints__"]
    mesh = np.load(run / "mesh.npz")
    nodes, volumes = np.asarray(mesh["nodes_m"]), np.asarray(mesh["node_volume_m3"])
    dist = np.asarray(mesh["boundary_distance_m"]) * 1e9
    face = np.minimum(nodes - nodes.min(axis=0), nodes.max(axis=0) - nodes) * 1e9
    normal = np.argmin(face, axis=1)
    others = np.partition(face, 1, axis=1)[:, 1] > PR10_LAYER_NM
    smallest = {p["name"]: float(p["smallest_size"])
                for p in json.loads((run / "loop_distribution.json").read_text(encoding="utf-8"))["populations"]}
    trajectory = np.load(run / "trajectory.npz")
    files = sorted((run / "checkpoints").glob("checkpoint_*.arrows"))
    out = {"means": np.asarray(trajectory["state"], dtype=float), "doses": np.asarray(trajectory["dose_dpa"], dtype=float),
           "visible": [], "interior": [], "checkpoint_doses": [], "shells": {}, "mixtures": {},
           "nodes": len(volumes), "checkpoints": {f.name: sha256(f) for f in files}}
    for path in files:
        c = ck.read_checkpoint(path)
        if not np.array_equal(c.nodes, np.arange(len(volumes))):
            raise RuntimeError(f"{path} is not a state of every node of the run's mesh")
        seen = {h: (np.asarray(r["density_m3"]), np.asarray(r["diameter_m"]))
                for h in ("prismatic", "basal") for r in [vo.habit_visible_observables(c.values, values, PR09_CUT_NM, h)]}
        out["checkpoint_doses"].append(float(c.dose))
        whole = pr10_region(seen, volumes, np.ones(len(volumes), dtype=bool))
        out["visible"].append(whole[2:])
        out["interior"].append(pr10_region(seen, volumes, dist > PR10_LAYER_NM))
        matched = [d for d in PR10_SHELL_DOSES if abs(c.dose - d) <= 1e-9 * d]
        if matched:
            rows = []
            for kind, select in ((0, np.ones(len(volumes), dtype=bool)), (1, others & (normal < 2)), (2, others & (normal == 2))):
                for low, high in zip(PR10_SHELLS_NM[:-1], PR10_SHELLS_NM[1:]):
                    inside = (dist >= low) & (dist < high) & select
                    if inside.any():
                        rows.append([kind, low, high] + pr10_region(seen, volumes, inside))
            out["shells"][matched[0]] = np.array(rows)
        if abs(c.dose - 30.0) <= 1e-9 * 30.0:
            pop = lp.populations(c.values, values)
            interior = ~(dist * 1e-9 <= PR10_LAYER_NM * 1e-9)
            for region, mask in (("interior", interior), ("whole_crystal", np.ones(len(volumes), dtype=bool))):
                for f in lp.LOOP_FAMILIES:
                    k = lp.FAMILIES.index(f)
                    m = lp.mixture_distribution(pop["number_density_m3"][mask, k], pop["mean_size"][mask, k],
                                                pop["width"][mask, k], volumes[mask], float(values[f"lambda_{f}"]),
                                                0.5e-9, smallest[f])
                    out["mixtures"][(region, f)] = (np.array([m["bin_edges_m"][:-1], m["bin_edges_m"][1:],
                                                              m["number_density_m3"], m["mean_diameter_m"], m["mean_size"]]),
                                                    m["total_number_density_m3"], m["nodes_populated"])
    out["smallest_size"] = smallest
    return out


def pr10_check_study(measures: dict, study: dict) -> dict:
    """The measures of the 100, 300 and 600 nm runs against the study's own comparison.json, which wrote the table and
    the text's numbers: every compared number to 1e-12 relative (the same arithmetic in another order), else refused."""
    worst = 0.0

    def same(a: float, b: float) -> None:
        nonlocal worst
        r = abs(a - b) / max(abs(b), 1e-300) if b else abs(a)
        worst = max(worst, r)
        if r > 1e-12:
            raise RuntimeError(f"the measures differ from the study's comparison.json: {a!r} against {b!r}")

    for size in ("100", "300", "600"):
        m = measures[size]
        for dose_text, entry in study["comparison"].items():
            k = [i for i, d in enumerate(m["checkpoint_doses"]) if abs(d - float(dose_text)) <= 1e-9 * float(dose_text)][0]
            for j, habit in enumerate(("prismatic", "basal")):
                same(m["visible"][k][2 * j], entry[habit][size]["density_m3"])
                same(m["visible"][k][2 * j + 1] * 1e9, entry[habit][size]["diameter_nm"])
        final = study["final"][size]
        k = [i for i, d in enumerate(m["checkpoint_doses"]) if abs(d - 30.0) <= 1e-9][0]
        for j, habit in enumerate(("prismatic", "basal")):
            interior = final[habit]["interior_50nm"]
            if interior is not None:
                same(m["interior"][k][0], interior["volume_fraction"])
                same(m["interior"][k][2 + 2 * j], interior["density_m3"])
                if interior["diameter_nm"] is not None:
                    same(m["interior"][k][3 + 2 * j] * 1e9, interior["diameter_nm"])
    shells = measures["600"]["shells"][30.0]
    for kind, name in ((1, "prism_faces"), (2, "basal_faces")):
        for entry in study["largest_field_metrics"]["30.0"]["face_profiles"][name]:
            row = [r for r in shells if r[0] == kind and r[1] == entry["range_nm"][0]][0]
            same(row[3], entry["volume_fraction"])
            same(row[5], entry["density_m3"])
    return {"compared_to": "comparison.json of the 600 nm run's manuscript_section_6_1", "largest_relative_difference": worst}


def pr10_crystal_size(modules, record: dict) -> tuple[dict, dict]:
    """sec:results-single-crystal from AIMMS's records (no march made here): per run of PR10_RUNS, its volume means at
    the 19 snapshots, and from its checkpoints the table's visible entries, the interior, the shells and eq:mixture
    (pr10_measures). The kernels' inputs are each run's parameters_used.json, every one equal to the 600 nm run's bit
    for bit. The 100, 300 and 600 nm measures are held to the study's comparison.json (pr10_check_study)."""
    values = record["kernel_inputs_si"]
    measures, out = {}, {"runs": {}, "layer_nm": PR10_LAYER_NM, "shells_nm": list(PR10_SHELLS_NM), "cut_nm": PR09_CUT_NM,
                         "visible_columns": ["N_a_m3", "d_a_m", "N_c_m3", "d_c_m"],
                         "region_columns": ["volume_fraction", "nodes", "N_a_m3", "d_a_m", "N_c_m3", "d_c_m"],
                         "shell_columns": ["kind (0 all, 1 prism faces, 2 basal faces)", "low_nm", "high_nm",
                                           "volume_fraction", "nodes", "N_a_m3", "d_a_m", "N_c_m3", "d_c_m"]}
    arrays = {}
    for tag, name in PR10_RUNS.items():
        run = modules["__runs_folder__"] / name
        other = json.loads((run / "parameters_used.json").read_text(encoding="utf-8"))["kernel_inputs_si"]
        if other != values:
            raise RuntimeError(f"{name}'s kernel inputs are not the 600 nm run's")
        m = measures[tag] = pr10_measures(modules, run, values)
        summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
        provenance = json.loads((run / "provenance.json").read_text(encoding="utf-8"))
        arrays[f"{tag}_doses_dpa"], arrays[f"{tag}_means"] = m["doses"], m["means"]
        arrays[f"{tag}_visible"], arrays[f"{tag}_interior"] = np.array(m["visible"]), np.array(m["interior"])
        arrays[f"{tag}_checkpoint_doses"] = np.array(m["checkpoint_doses"])
        for dose, rows in m["shells"].items():
            arrays[f"{tag}_shells_{dose:g}"] = rows
        mixtures = {}
        for (region, family), (table, total, populated) in m["mixtures"].items():
            arrays[f"{tag}_mixture_{region}_{family}"] = table
            mixtures[f"{region}/{family}"] = {"total_number_density_m3": total, "nodes_populated": populated}
        out["runs"][tag] = {"run": name, "exception": RUN_EXCEPTIONS.get(name), "nodes": m["nodes"],
                            "mesh": PR10_MESHES[tag], "mesh_sha256": modules["__mesh_sha256__"][tag],
                            "wall_s": summary["wall_s"], "threads": summary["threads"], "n_sub": summary["n_sub"],
                            "fast_steps": summary["fast_steps"], "slow_steps": summary["slow_steps"],
                            "deduplication": summary["deduplication"], "peak_rss_bytes": summary.get("peak_rss_bytes"),
                            "made_on": {k: provenance["machine"][k] for k in ("system", "machine")},
                            "commit": provenance["repository"]["git_commit"],
                            "configuration": {k: provenance["configuration"][k] for k in ("MARCH", "FAST_STEP", "SOLVER")},
                            "smallest_size": m["smallest_size"], "mixtures": mixtures}
    out["study_check"] = pr10_check_study(measures, modules["__study__"])
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


#: PR 10's runs whose platform difference is measured (decision:platform-tolerance): the 1500 nm cube's record was made on
#: macOS arm64, and on its tensor mesh the slow step's deduplication groups the symmetric nodes by their boundary
#: distances, which an ulp regroups; AIMMS's own march is rerun at the record's configuration on this machine.
PR10_PLATFORM_RUNS = ("1500",)


def pr10_platform(modules, record: dict) -> tuple[dict, dict]:
    """The measured platform difference d_P of PR 10's V2: per run of PR10_PLATFORM_RUNS, AIMMS's compiled march at the
    pinned commit rerun on this machine at the record's configuration (the reported mesh, never one made again), its
    volume means at the 19 snapshots and the table's visible entries at every snapshot, beside the record's own."""
    import os
    import tempfile
    sd, md = modules["__driver__"], modules["__march_driver__"]
    arrays, out = {}, {"runs": {}}
    for tag in PR10_PLATFORM_RUNS:
        run, stem = modules["__runs_folder__"] / PR10_RUNS[tag], PR10_MESHES[tag]
        mesh_path = modules["__meshes__"] / f"{stem}.msh"
        provenance = json.loads((run / "provenance.json").read_text(encoding="utf-8"))
        c = provenance["configuration"]

        def resolve_mesh_record(cfg, generate: bool = True) -> dict:
            found = md._record_from_file(f"generated/{stem}", mesh_path, f"the reported mesh {stem}", None)
            found["crystal"] = dict(cfg["MESH"]["crystal"])
            found["nodes_quadratic"] = found["measures"].get("nodes_quadratic")
            if md.crystal_spec(cfg["MESH"]["crystal"])[0].name() != stem:
                raise RuntimeError("the run's MESH['crystal'] does not name the reported mesh")
            return found

        settings = {k: dict(c[k]) for k in sd.DEFAULTS if k in c and isinstance(c[k], dict)}
        settings["MARCH"] = {**settings["MARCH"], "threads": modules["__threads__"]}
        settings["CHECKPOINT"] = {"every_snapshots": 0, "keep_last": 0, "resume_from": None}
        settings["OUTPUT"] = {**settings["OUTPUT"], "save_states": True, "figures": False, "results": False,
                              "project": None, "tag": f"pr10_platform_{tag}"}
        cfg = sd.configure(c["preset"], **settings)
        values = sd.parameters(cfg)
        with tempfile.TemporaryDirectory(prefix="pr10_") as folder:
            os.environ["AIMMS_PROJECTS"] = folder
            sd.OUTPUT_ROOT = Path(folder) / "scratch"
            md.resolve_mesh_record = resolve_mesh_record
            result = md.run_march(cfg, sd.create_output(cfg), verbose=False)
        trajectory = np.load(run / "trajectory.npz")
        if not np.array_equal(np.asarray(trajectory["dose_dpa"], dtype=float), np.asarray(result["doses"])):
            raise RuntimeError(f"the rerun's snapshots are not the {tag} nm run's")
        states, doses, volumes = recorded_states(modules, run)
        arrays[f"{tag}_recorded_means"] = np.asarray(trajectory["state"], dtype=float)
        arrays[f"{tag}_rerun_means"] = np.asarray(result["means"])
        arrays[f"{tag}_recorded_visible"] = whole_crystal_visible(modules, states, values, volumes)
        arrays[f"{tag}_rerun_visible"] = whole_crystal_visible(modules, np.asarray(result["states"]), values,
                                                                np.asarray(result["node_volumes"]))[1:]
        summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
        out["runs"][tag] = {"run": PR10_RUNS[tag], "mesh": stem, "mesh_sha256": sha256(mesh_path),
                            "made_on": {k: provenance["machine"][k] for k in ("system", "machine")},
                            "recorded": {"deduplication": summary["deduplication"], "slow_steps": summary["slow_steps"],
                                         "fast_steps": summary["fast_steps"]},
                            "rerun": {"integrated": [int(r["integrated"]) for r in result["slow_records"]],
                                      "fast_steps": int(result["fast_steps"]), "slow_steps": int(result["slow_steps"])}}
    out.update({"threads": modules["__threads__"], "cut_nm": PR09_CUT_NM,
                "platform": {"system": platform.system(), "machine": platform.machine()},
                "march_module_sha256": modules["__march_sha256__"], "march_module_source": modules["__march_source__"],
                "visible_columns": ["N_a_m3", "d_a_m", "N_c_m3", "d_c_m"]})
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


#: PR 11's realization (sec:loop-realization): the size study's loops of the 600 nm cube at 30 dpa
#: (manuscript_section_6_1/discrete_loops_30dpa.csv of the 600 nm run, written by postprocess_study.reconstruct).
PR11_DOSE = 30.0
PR11_FAMILIES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "cf", "cp")


def pr11_loop_realization(modules, record: dict) -> tuple[dict, dict]:
    """sec:loop-realization from AIMMS: the run's 30 dpa checkpoint realized again by discrete_loops.realize with the
    study's records (postprocess_study.reconstruct: the mesh's ten-node elements rebuilt from the reported file as
    run_records.rebuild_mesh does, the consistent weights, the seed DEFAULT_SEED + the snapshot counter), held to the
    study's table (discrete_loops_30dpa.csv) and its statistics (comparison.json) bit for bit, else refused. The bundle
    keeps the loops (family, center, radius, size, node) and every family's statistics; the state itself is written
    beside it, outside the repository (--state-out), for the validation's realization on AIMMS's state."""
    dl, rr, ck = modules["__discrete__"], modules["__records__"], modules["__checkpoints__"]
    lt, gio = modules["__lagrange__"], modules["__geometry_io__"]
    run = modules["__run_dir__"]
    values = record["kernel_inputs_si"]
    summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
    provenance = json.loads((run / "provenance.json").read_text(encoding="utf-8"))
    with np.load(run / "mesh.npz") as mesh:
        nodes_m, dist = np.asarray(mesh["nodes_m"]), np.asarray(mesh["boundary_distance_m"])
        volumes, weights = np.asarray(mesh["node_volume_m3"]), np.asarray(mesh["weights_m3"])
    gmsh = gio.read_gmsh(modules["__mesh_file__"])
    vertices = np.asarray(gmsh.vertices, dtype=float) * 1e-9
    tets = np.asarray(gmsh.tetrahedra, dtype=np.int64)
    element_nodes, _, rebuilt = lt.quadratic_connectivity(vertices, tets)
    if rebuilt.shape != nodes_m.shape or not np.allclose(rebuilt, nodes_m, rtol=0.0, atol=1e-9 * float(np.abs(nodes_m).max())):
        raise RuntimeError("the reported mesh's ten-node space is not the run's")
    p = vertices[tets]
    element_volumes = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0
    k = int(np.flatnonzero(np.isclose(summary["snapshot_doses"], PR11_DOSE, rtol=0.0, atol=1e-12))[0])
    path = run / "checkpoints" / f"checkpoint_{k:05d}{ck.SUFFIX}"
    state = ck.read_checkpoint(path)
    if not np.array_equal(state.nodes, np.arange(len(nodes_m))) or state.parameter_hash != summary["parameter_hash"]:
        raise RuntimeError(f"{path} is not the recorded snapshot")
    records = rr.RunRecords(run, state.values[None, ...], np.array([state.dose]), np.array([state.time]), nodes_m, volumes,
                            "mesh.npz node_volume_m3", dist, values, summary, provenance, weights_m3=weights,
                            element_nodes=element_nodes, element_volumes_m3=element_volumes)
    seed = dl.DEFAULT_SEED + int(state.counters["snapshot"])
    loops, stats = dl.realize(records, 0, seed=seed)
    # the study's table at its printed digits (centers and radii to 1e-4 nm, sizes to 6 figures) and its statistics to
    # 1e-12 relative: the realization was made on macOS arm64, and the sums of another platform differ in the last bits
    table = dl.read_table(modules["__study_folder__"] / "discrete_loops_30dpa.csv")
    if len(table) != len(loops) or list(table.family) != list(loops.family) or not np.array_equal(table.node, loops.node):
        raise RuntimeError("the realization's loops are not the study's discrete_loops_30dpa.csv")
    printed = {"center_nm": float(np.abs(loops.center_m * 1e9 - table.center_m * 1e9).max()),
               "radius_nm": float(np.abs(loops.radius_m * 1e9 - table.radius_m * 1e9).max()),
               "size_relative": float(np.max(np.abs(loops.size - table.size) / np.abs(table.size)))}
    if printed["center_nm"] > 0.5e-4 + 1e-9 or printed["radius_nm"] > 0.5e-4 + 1e-9 or printed["size_relative"] > 5e-6:
        raise RuntimeError(f"the realization differs from the study's table beyond its printed digits: {printed}")
    study = modules["__study__"]["discrete_loops"]["30.0"]
    largest = 0.0
    for f, entry in stats.items():
        for key, value in entry.items():
            theirs = study["families"][f][key]
            if isinstance(value, int) and value != theirs:
                raise RuntimeError(f"{f} {key}: {value} against the study's {theirs}")
            largest = max(largest, abs(value - theirs) / abs(theirs) if theirs else abs(value))
    if study["seed"] != seed or study["checkpoint_sha256"] != sha256(path) or largest > 1e-12:
        raise RuntimeError(f"the realization's statistics are not the study's comparison.json ({largest:.3g})")
    modules["__state__"] = (nodes_m, np.asarray(state.values, dtype=float), path)
    family = np.array([PR11_FAMILIES.index(str(f)) for f in loops.family], dtype=np.int64)
    arrays = {"family": family, "center_m": np.asarray(loops.center_m), "radius_m": np.asarray(loops.radius_m),
              "size": np.asarray(loops.size), "node": np.asarray(loops.node, dtype=np.int64),
              "normal": np.asarray(loops.normal), "burgers_m": np.asarray(loops.burgers_m)}
    out = {"dose": float(state.dose), "seed": int(seed), "snapshot_counter": int(state.counters["snapshot"]),
           "checkpoint": path.name, "checkpoint_sha256": sha256(path), "families": stats, "family_order": list(PR11_FAMILIES),
           "nodes": len(nodes_m), "element_count": len(tets), "volume_m3": float(records.volume_m3),
           "lattice_a_m": float(values["lattice_a"]), "lattice_c_m": float(values["lattice_c"]),
           "lambda": {f: float(values[f"lambda_{f}"]) for f in PR11_FAMILIES},
           "reproduces": {"what": "discrete_loops_30dpa.csv at its printed digits and comparison.json's discrete_loops at "
                          "30 dpa (made on macOS arm64) to 1e-12 relative", "largest_table_differences": printed,
                          "largest_statistics_relative_difference": largest}}
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


#: PR 12's run (sec:results-polycrystal): the 500 nm periodic cell of 16 grown grains, made at af2cef4, a sibling of
#: 908940e whose model differs from it by one mesh-generator key (march_driver.CRYSTAL_PARAMETERS gains growth_factor).
PR12_RUN = "20261202_171251_af2cef4_stage_m_harte_0p5um_16g_to30dpa"
PR12_MESH = "polycrystal_grown_16g_L500nm_t1_ratio8_f5nm_f10nm_l4_far50_d33_k2_seed0_periodic_plateau_saturation"
#: manuscript_results_figures.py's doses: the cuts and profiles, the size distributions, the loops.
PR12_FIELD_DOSES = (1e-4, 1e-2, 1.0, 30.0)
PR12_SIZE_DOSES = (1e-2, 0.1, 1.0, 30.0)
PR12_PROFILE_BINS = 40


def pr12_polycrystal(modules, record: dict) -> tuple[dict, dict]:
    """sec:results-polycrystal from AIMMS's record (its 18 checkpoints; the run kept no states.npz), with the arithmetic
    of manuscript_results_figures.py, which drew fig:pc-gb-1/2, fig:pc-sizedist and fig:pc-loops: per snapshot the
    interior (d > 50 nm) volume fraction and its volume means of the 43 entries (V_A the node volumes); per snapshot
    the 40-bin profiles against the distance to the nearest grain boundary (bins linspace(0, max d), the V_A-weighted
    bin means of each entry as it is and clipped at zero, boundary_profiles.profile); at 1e-2, 0.1, 1 and 30 dpa the
    interior mixtures (eq:mixture) of a1, a1v, cf, cp; at 30 dpa discrete_loops.realize with the figures' seed
    (DEFAULT_SEED, the snapshot's index 18 among the 19 doses), the elements from the reported mesh file and each
    element's grain rotation from its record."""
    lp, dl, ck = modules["__populations__"], modules["__discrete__"], modules["__checkpoints__"]
    rr, lt, gio, lay = modules["__records__"], modules["__lagrange__"], modules["__geometry_io__"], modules["__layout__"]
    run = modules["__run_dir__"]
    values = record["kernel_inputs_si"]
    summary = json.loads((run / "summary.json").read_text(encoding="utf-8"))
    provenance = json.loads((run / "provenance.json").read_text(encoding="utf-8"))
    parameters = json.loads((run / "parameters_used.json").read_text(encoding="utf-8"))
    with np.load(run / "mesh.npz") as mesh:
        nodes_m, dist = np.asarray(mesh["nodes_m"]), np.asarray(mesh["boundary_distance_m"])
        volumes, weights = np.asarray(mesh["node_volume_m3"]), np.asarray(mesh["weights_m3"])
    interior = dist > 50e-9
    edges = np.linspace(0.0, float(dist.max()), PR12_PROFILE_BINS + 1)
    index = np.clip(np.digitize(dist, edges) - 1, 0, PR12_PROFILE_BINS - 1)
    weight = np.bincount(index, weights=volumes, minlength=PR12_PROFILE_BINS)
    held = weight > 0.0
    doses = np.asarray(summary["snapshot_doses"], dtype=float)
    files = {k: run / "checkpoints" / f"checkpoint_{k:05d}{ck.SUFFIX}" for k in range(1, len(doses))}
    arrays = {"doses_dpa": doses, "profile_edges_m": edges, "profile_weight": weight}
    means, raw, clipped, ckdoses = [], [], [], []
    smallest = parameters["derived_by_the_kernels"]["m_min"]
    mixtures, last = {}, None
    for k, path in files.items():
        c = ck.read_checkpoint(path)
        if not np.array_equal(c.nodes, np.arange(len(nodes_m))) or c.parameter_hash != summary["parameter_hash"]:
            raise RuntimeError(f"{path} is not the recorded snapshot")
        if abs(c.dose - doses[k]) > 1e-12 * max(doses[k], 1.0):
            raise RuntimeError(f"{path} is at {c.dose} dpa, not {doses[k]}")
        y = np.asarray(c.values, dtype=float)
        ckdoses.append(float(c.dose))
        V = volumes * interior
        means.append(y.T @ V / V.sum())
        sums = np.stack([np.bincount(index, weights=volumes * y[:, e], minlength=PR12_PROFILE_BINS) for e in range(y.shape[1])], 1)
        positive = np.stack([np.bincount(index, weights=volumes * np.maximum(y[:, e], 0.0), minlength=PR12_PROFILE_BINS)
                             for e in range(y.shape[1])], 1)
        raw.append(np.where(held[:, None], sums / np.where(held, weight, 1.0)[:, None], 0.0))
        clipped.append(np.where(held[:, None], positive / np.where(held, weight, 1.0)[:, None], 0.0))
        if any(abs(c.dose - d) <= 1e-9 * d for d in PR12_SIZE_DOSES):
            pop = lp.populations(y, values)
            for f in ("a1", "a1v", "cf", "cp"):
                j = lp.FAMILIES.index(f)
                m = lp.mixture_distribution(pop["number_density_m3"][interior, j], pop["mean_size"][interior, j],
                                            pop["width"][interior, j], volumes[interior], float(values[f"lambda_{f}"]),
                                            0.5e-9, float(smallest[f]))
                mixtures[f"{c.dose:g}/{f}"] = m["total_number_density_m3"]
                arrays[f"mixture_{c.dose:g}_{f}"] = np.array([m["bin_edges_m"][:-1], m["bin_edges_m"][1:],
                                                               m["number_density_m3"], m["mean_diameter_m"], m["mean_size"]])
        if k == len(doses) - 1:
            last = (y, path, c)
    arrays.update(interior_means=np.array(means), profile_raw=np.array(raw), profile_clipped=np.array(clipped),
                  checkpoint_doses=np.array(ckdoses))

    # the loops at 30 dpa (manuscript_results_figures.write_all: dl.realize(r, run.index(30)), the default seed)
    y, path, c = last
    modules["__state__"] = (nodes_m, y, path)
    gmsh = gio.read_gmsh(modules["__mesh_file__"])
    vertices = np.asarray(gmsh.vertices, dtype=float) * 1e-9
    tets = np.asarray(gmsh.tetrahedra, dtype=np.int64)
    regions = np.asarray(gmsh.regions, dtype=np.int64)
    element_nodes, _, rebuilt = lt.quadratic_connectivity(vertices, tets)
    if rebuilt.shape != nodes_m.shape or not np.allclose(rebuilt, nodes_m, rtol=0.0, atol=1e-9 * float(np.abs(nodes_m).max())):
        raise RuntimeError("the reported mesh's ten-node space is not the run's")
    p = vertices[tets]
    element_volumes = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0
    table = {int(g["id"]): np.asarray(g["rotation"], dtype=float) for g in modules["__mesh_record__"]["grains"]}
    rotations = np.stack([table[int(g)] for g in regions])
    states = np.broadcast_to(y, (len(doses),) + y.shape)          # the 30 dpa state at its index 18, a view
    records = rr.RunRecords(run, states, doses, np.asarray(summary["snapshot_times_s"], float), nodes_m, volumes,
                            "mesh.npz node_volume_m3", dist, values, summary, provenance, weights_m3=weights,
                            element_nodes=element_nodes, element_volumes_m3=element_volumes, element_rotations=rotations)
    loops, stats = dl.realize(records, len(doses) - 1, seed=dl.DEFAULT_SEED)
    family = np.array([PR11_FAMILIES.index(str(f)) for f in loops.family], dtype=np.int64)
    arrays.update(loop_family=family, loop_center_m=np.asarray(loops.center_m), loop_radius_m=np.asarray(loops.radius_m),
                  loop_size=np.asarray(loops.size), loop_node=np.asarray(loops.node, dtype=np.int64),
                  loop_normal=np.asarray(loops.normal), loop_burgers_m=np.asarray(loops.burgers_m))
    entries = list(lay.ENTRY_NAMES)
    out = {"run": PR12_RUN, "exception": RUN_EXCEPTIONS.get(PR12_RUN), "nodes": len(nodes_m), "elements": len(tets),
           "interior_fraction": float(volumes[interior].sum() / volumes.sum()), "layer_nm": 50.0,
           "profile_bins": PR12_PROFILE_BINS, "field_doses": list(PR12_FIELD_DOSES), "size_doses": list(PR12_SIZE_DOSES),
           "entry_names": entries, "moment_index": {f: {"n": lay.moment_index("n", f), "c": lay.moment_index("c", f)}
                                                     for f in lp.FAMILIES},
           "mobile_index": {s: lay.mobile_index(s) for s in ("v", "i")}, "rho_N_index": entries.index("rho_N"),
           "omega": float(values["omega"]), "lambda": {f: float(values[f"lambda_{f}"]) for f in lp.FAMILIES},
           "smallest_size": smallest, "mixtures": mixtures, "family_floor": float(lp.FAMILY_FLOOR),
           "pyramid_families": list(lp.PYRAMID_FAMILIES),
           "loops": {"seed": int(dl.DEFAULT_SEED), "index": len(doses) - 1, "checkpoint": path.name,
                     "checkpoint_sha256": sha256(path), "families": stats},
           "wall_s": summary["wall_s"], "threads": summary["threads"], "peak_rss_bytes": summary["peak_rss_bytes"],
           "made_on": {k: provenance["machine"][k] for k in ("system", "machine")},
           "commit": provenance["repository"]["git_commit"],
           "configuration": {k: provenance["configuration"][k] for k in ("MARCH", "FAST_STEP", "SOLVER", "MESH")},
           "n_sub": summary["n_sub"], "fast_steps": summary["fast_steps"], "slow_steps": summary["slow_steps"]}
    return arrays, json.loads(json.dumps(out, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))


CASES = {"pr01_derived_quantities": pr01_derived_quantities, "pr02_reaction_graph": pr02_reaction_graph,
         "pr03_closure": pr03_closure, "pr04_basal": pr04_basal, "pr05_kinetics": pr05_kinetics,
         "pr06_mean_field": pr06_mean_field, "pr07_meshes": pr07_meshes,
         "pr08_fast_step": pr08_fast_step, "pr09_march": pr09_march,
         "pr10_crystal_size": pr10_crystal_size, "pr10_platform": pr10_platform,
         "pr11_loop_realization": pr11_loop_realization, "pr12_polycrystal": pr12_polycrystal}


def write_bundle(out: Path, case: str, arrays: dict, values: dict, sources: dict) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (np.savez_compressed if case in ("pr05_kinetics", "pr08_fast_step", "pr09_march", "pr10_crystal_size",
                                     "pr10_platform", "pr11_loop_realization", "pr12_polycrystal") else np.savez)(
        out / "arrays.npz", **arrays)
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
    parser.add_argument("--run", type=Path, help="a run directory of the pinned commit (every case but pr07_meshes)")
    parser.add_argument("--projects", type=Path, help="pr07_meshes: the projects folder holding the reported runs")
    parser.add_argument("--meshes", type=Path,
                        help="pr07_meshes: a folder holding copies of the reported meshes and their records (Windows "
                             "refuses the projects folder's longest paths)")
    parser.add_argument("--work", type=Path, help="pr07_meshes: a folder for the meshes AIMMS's generators make here")
    parser.add_argument("--case", choices=sorted(CASES), required=True)
    parser.add_argument("--out", type=Path, required=True, help="the bundle's folder")
    parser.add_argument("--closure-module", type=Path,
                        help="pr03_closure: AIMMS's zircaloy_closure_kernels built from the export by its bridge")
    parser.add_argument("--kinetics-module", type=Path,
                        help="pr04_basal, pr05_kinetics: AIMMS's zircaloy_kinetics_kernels built from the export by its "
                             "bridge")
    parser.add_argument("--requests", type=Path, help="pr05_kinetics: the request set kinetics_requests.py wrote")
    parser.add_argument("--surrogate-module", type=Path,
                        help="pr06_mean_field: AIMMS's zircaloy_surrogate_kernels built from the export by its bridge "
                             "(the file compiled_surrogate loads from AIMMS_CACHE)")
    parser.add_argument("--march-module", type=Path,
                        help="pr08_fast_step: AIMMS's zircaloy_march_kernels built from the export by its bridge (the "
                             "file compiled_march loads from AIMMS_CACHE)")
    parser.add_argument("--refined-run", type=Path, help="pr09_march: the refined 100 nm run (12,549 nodes, four substeps)")
    parser.add_argument("--state-out", type=Path,
                        help="pr11_loop_realization: the .npz the realized state is written to (outside the repository)")
    parser.add_argument("--threads", type=int, default=0, help="pr09_march: the march's OpenMP threads (0: OpenMP's default)")
    arguments = parser.parse_args()

    if arguments.case == "pr07_meshes":
        if None in (arguments.projects, arguments.meshes, arguments.work):
            raise SystemExit("pr07_meshes needs --projects, --meshes and --work")
        modules = import_export(arguments.aimms_export)
        first = pr07_meshes(modules, arguments.projects, arguments.meshes, arguments.work / "first")
        second = pr07_meshes(modules, arguments.projects, arguments.meshes, arguments.work / "second")
        for name in first[0]:
            if not np.array_equal(first[0][name], second[0][name]):
                raise RuntimeError(f"the case does not recompute bit for bit: {name}")
        strip = lambda v: {n: {**e, "rerun": {k: x for k, x in e["rerun"].items() if k != "attempts"}}   # noqa: E731
                           for n, e in v["meshes"].items()}
        if json.dumps(strip(first[1]), sort_keys=True) != json.dumps(strip(second[1]), sort_keys=True):
            raise RuntimeError("the meshes made again differ between two runs of the generators")
        sources = {name: {"run": run.rsplit("/", 1)[-1], "summary.json": sha256(arguments.projects / run / "summary.json"),
                          "mesh_record.json": sha256(arguments.projects / run / "mesh_record.json")}
                   for name, (run, _, _) in PR07_MESHES.items()}
        write_bundle(arguments.out, arguments.case, *first, sources)
        return
    if arguments.run is None:
        raise SystemExit(f"{arguments.case} needs --run")
    if AIMMS_COMMIT not in arguments.run.name and arguments.run.name not in RUN_EXCEPTIONS:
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
    if arguments.case in ("pr04_basal", "pr05_kinetics"):
        if arguments.kinetics_module is None:
            raise SystemExit(f"{arguments.case} needs --kinetics-module")
        source = json.loads((arguments.kinetics_module.parent / "aimms_build_source.json").read_text(encoding="utf-8"))
        kinetics_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "kinetics").resolve()
        if Path(source["source_dir"]).resolve() != kinetics_folder:
            raise SystemExit(f"the kinetics module was not built from the export's {kinetics_folder}")
        modules["__kinetics__"] = load_module(arguments.kinetics_module, "zircaloy_kinetics_kernels")
        modules["__kinetics_sha256__"] = sha256(arguments.kinetics_module)
        modules["__kinetics_source__"] = {"source_fingerprint": source["source_fingerprint"]}
    record_path = arguments.run / "parameters_used.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    if arguments.case == "pr05_kinetics":
        if arguments.requests is None:
            raise SystemExit("pr05_kinetics needs --requests")
        modules["__requests__"] = dict(np.load(arguments.requests))
        provenance = json.loads((arguments.run / "provenance.json").read_text(encoding="utf-8"))
        controls = provenance["configuration"]["MODEL_CONTROLS"]
        modules["__closure_numbers__"] = {k: float(controls[k]) for k in ("closure_width_floor",
                                                                          "closure_activation_number",
                                                                          "closure_activation_width")}

    if arguments.case == "pr06_mean_field":
        if arguments.surrogate_module is None:
            raise SystemExit("pr06_mean_field needs --surrogate-module")
        if arguments.run.name not in RUN_EXCEPTIONS:
            raise SystemExit("pr06_mean_field reads the mean-field run of tab:zry2-crystal-size")
        # a multi-configuration generator puts the module under Release/, beside which the bridge writes no record
        record_file = next(folder / "aimms_build_source.json" for folder in (arguments.surrogate_module.parent,
                                                                            arguments.surrogate_module.parent.parent)
                           if (folder / "aimms_build_source.json").exists())
        source = json.loads(record_file.read_text(encoding="utf-8"))
        surrogate_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "surrogate").resolve()
        if Path(source["source_dir"]).resolve() != surrogate_folder:
            raise SystemExit(f"the surrogate module was not built from the export's {surrogate_folder}")
        cs = importlib.import_module(f"{MODEL}.surrogate.compiled_surrogate")
        if cs.module_file() is None or cs.module_file().resolve() != arguments.surrogate_module.resolve():
            raise SystemExit(f"compiled_surrogate loads {cs.module_file()}, not {arguments.surrogate_module} "
                             "(set AIMMS_CACHE to the cache that holds it)")
        modules["__surrogate_sha256__"] = sha256(arguments.surrogate_module)
        modules["__surrogate_source__"] = {"source_fingerprint": source["source_fingerprint"]}
        modules["__driver__"] = importlib.import_module(f"{MODEL}.simulation_driver")
        modules["__visible__"] = importlib.import_module(f"{MODEL}.visible_observables")
        modules["__populations__"] = importlib.import_module(f"{MODEL}.loop_populations")
        modules["__families__"] = importlib.import_module(f"{MODEL}.state_layout").FAMILIES
        provenance = json.loads((arguments.run / "provenance.json").read_text(encoding="utf-8"))
        modules["__configuration__"] = provenance["configuration"]
        modules["__trajectory__"] = dict(np.load(arguments.run / "trajectory.npz"))
        modules["__trajectory_sha256__"] = sha256(arguments.run / "trajectory.npz")
        modules["__run_name__"] = arguments.run.name

    if arguments.case == "pr08_fast_step":
        if arguments.march_module is None or arguments.meshes is None:
            raise SystemExit("pr08_fast_step needs --march-module and --meshes")
        if arguments.run.name != PR08_RUN:
            raise SystemExit(f"pr08_fast_step reads the seed of {PR08_RUN}")
        record_file = next(folder / "aimms_build_source.json" for folder in (arguments.march_module.parent,
                                                                            arguments.march_module.parent.parent)
                           if (folder / "aimms_build_source.json").exists())
        source = json.loads(record_file.read_text(encoding="utf-8"))
        march_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "march").resolve()
        if Path(source["source_dir"]).resolve() != march_folder:
            raise SystemExit(f"the march module was not built from the export's {march_folder}")
        cmarch = importlib.import_module(f"{MODEL}.march.compiled_march")
        if cmarch.module_file() is None or cmarch.module_file().resolve() != arguments.march_module.resolve():
            raise SystemExit(f"compiled_march loads {cmarch.module_file()}, not {arguments.march_module} "
                             "(set AIMMS_CACHE to the cache that holds it)")
        mesh_path = arguments.meshes / f"{PR08_MESH}.msh"
        mesh_record = json.loads((arguments.meshes / f"{PR08_MESH}.json").read_text(encoding="utf-8"))
        run_mesh = json.loads((arguments.run / "mesh_record.json").read_text(encoding="utf-8"))
        if sha256(mesh_path) != mesh_record["sha256"] or run_mesh["sha256"] != mesh_record["sha256"]:
            raise SystemExit("the 100 nm mesh is not the file the run read")
        provenance = json.loads((arguments.run / "provenance.json").read_text(encoding="utf-8"))
        modules.update({"__driver__": importlib.import_module(f"{MODEL}.simulation_driver"),
                        "__march_driver__": importlib.import_module(f"{MODEL}.march_driver"),
                        "__compiled_march__": cmarch, "__layout__": importlib.import_module(f"{MODEL}.state_layout"),
                        "__configuration__": provenance["configuration"],
                        "__made_on__": {k: provenance["machine"][k] for k in ("system", "machine")},
                        "__mesh_path__": mesh_path, "__mesh_record__": mesh_record, "__mesh_sha256__": sha256(mesh_path),
                        "__march_sha256__": sha256(arguments.march_module),
                        "__march_source__": {"source_fingerprint": source["source_fingerprint"]},
                        "__trajectory__": dict(np.load(arguments.run / "trajectory.npz")),
                        "__trajectory_sha256__": sha256(arguments.run / "trajectory.npz"), "__run_dir__": arguments.run})

    if arguments.case == "pr09_march":
        if arguments.march_module is None or arguments.meshes is None or arguments.refined_run is None:
            raise SystemExit("pr09_march needs --march-module, --meshes and --refined-run")
        if arguments.run.name != PR08_RUN or arguments.refined_run.name != PR09_REFINED_RUN:
            raise SystemExit(f"pr09_march reads {PR08_RUN} and {PR09_REFINED_RUN}")
        record_file = next(folder / "aimms_build_source.json" for folder in (arguments.march_module.parent,
                                                                            arguments.march_module.parent.parent)
                           if (folder / "aimms_build_source.json").exists())
        source = json.loads(record_file.read_text(encoding="utf-8"))
        march_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "march").resolve()
        if Path(source["source_dir"]).resolve() != march_folder:
            raise SystemExit(f"the march module was not built from the export's {march_folder}")
        cmarch = importlib.import_module(f"{MODEL}.march.compiled_march")
        if cmarch.module_file() is None or cmarch.module_file().resolve() != arguments.march_module.resolve():
            raise SystemExit(f"compiled_march loads {cmarch.module_file()}, not {arguments.march_module} "
                             "(set AIMMS_CACHE to the cache that holds it)")
        md = importlib.import_module(f"{MODEL}.march_driver")
        mesh_path = arguments.meshes / f"{PR08_MESH}.msh"
        mesh_record = json.loads((arguments.meshes / f"{PR08_MESH}.json").read_text(encoding="utf-8"))
        for run, stem in ((arguments.run, PR08_MESH), (arguments.refined_run, PR09_REFINED_MESH)):
            run_mesh = json.loads((run / "mesh_record.json").read_text(encoding="utf-8"))
            copy = json.loads((arguments.meshes / f"{stem}.json").read_text(encoding="utf-8"))
            if sha256(arguments.meshes / f"{stem}.msh") != copy["sha256"] or run_mesh["sha256"] != copy["sha256"]:
                raise SystemExit(f"the mesh {stem} is not the file the run {run.name} read")
        provenance = json.loads((arguments.run / "provenance.json").read_text(encoding="utf-8"))

        def resolve_mesh_record(cfg, generate: bool = True) -> dict:
            """The reported 100 nm mesh, never one made again here (Gmsh's graded meshes differ between platforms)."""
            found = md._record_from_file(f"generated/{PR08_MESH}", mesh_path, f"the reported mesh {PR08_MESH}", None)
            found["crystal"] = dict(cfg["MESH"]["crystal"])
            found["nodes_quadratic"] = found["measures"].get("nodes_quadratic")
            if md.crystal_spec(cfg["MESH"]["crystal"])[0].name() != PR08_MESH:
                raise RuntimeError("the run's MESH['crystal'] does not name the reported mesh")
            return found

        modules.update({"__driver__": importlib.import_module(f"{MODEL}.simulation_driver"), "__march_driver__": md,
                        "__resolve_mesh_record__": resolve_mesh_record,
                        "__layout__": importlib.import_module(f"{MODEL}.state_layout"),
                        "__visible__": importlib.import_module(f"{MODEL}.visible_observables"),
                        "__checkpoints__": importlib.import_module(f"{MODEL}.checkpoints"),
                        "__configuration__": provenance["configuration"], "__threads__": arguments.threads,
                        "__made_on__": {k: provenance["machine"][k] for k in ("system", "machine")},
                        "__mesh_sha256__": sha256(mesh_path), "__march_sha256__": sha256(arguments.march_module),
                        "__march_source__": {"source_fingerprint": source["source_fingerprint"]},
                        "__trajectory__": dict(np.load(arguments.run / "trajectory.npz")),
                        "__trajectory_sha256__": sha256(arguments.run / "trajectory.npz"), "__run_dir__": arguments.run,
                        "__refined_run__": arguments.refined_run})

    if arguments.case == "pr10_crystal_size":
        if arguments.meshes is None:
            raise SystemExit("pr10_crystal_size needs --meshes")
        if arguments.run.name != PR10_RUNS["600"]:
            raise SystemExit(f"pr10_crystal_size reads {PR10_RUNS['600']} (and the others beside it)")
        digests = {}
        for tag, name in PR10_RUNS.items():
            stem = PR10_MESHES[tag]
            run_mesh = json.loads((arguments.run.parent / name / "mesh_record.json").read_text(encoding="utf-8"))
            copy = json.loads((arguments.meshes / f"{stem}.json").read_text(encoding="utf-8"))
            digests[tag] = sha256(arguments.meshes / f"{stem}.msh")
            if digests[tag] != copy["sha256"] or run_mesh["sha256"] != copy["sha256"]:
                raise SystemExit(f"the mesh {stem} is not the file the run {name} read")
        study_file = arguments.run / "manuscript_section_6_1" / "comparison.json"
        modules.update({"__visible__": importlib.import_module(f"{MODEL}.visible_observables"),
                        "__populations__": importlib.import_module(f"{MODEL}.loop_populations"),
                        "__checkpoints__": importlib.import_module(f"{MODEL}.checkpoints"),
                        "__runs_folder__": arguments.run.parent, "__mesh_sha256__": digests,
                        "__study__": json.loads(study_file.read_text(encoding="utf-8")),
                        "__study_sha256__": sha256(study_file)})

    if arguments.case == "pr11_loop_realization":
        if arguments.meshes is None or arguments.state_out is None:
            raise SystemExit("pr11_loop_realization needs --meshes and --state-out")
        if arguments.run.name != PR10_RUNS["600"]:
            raise SystemExit(f"pr11_loop_realization reads {PR10_RUNS['600']}")
        stem = PR10_MESHES["600"]
        mesh_file = arguments.meshes / f"{stem}.msh"
        run_mesh = json.loads((arguments.run / "mesh_record.json").read_text(encoding="utf-8"))
        if sha256(mesh_file) != run_mesh["sha256"]:
            raise SystemExit(f"the mesh {stem} is not the file the run read")
        study_folder = arguments.run / "manuscript_section_6_1"
        modules.update({"__discrete__": importlib.import_module(
                            "material_models.radiation_damage.spatially_resolved_cluster_dynamics.postprocessing.discrete_loops"),
                        "__records__": importlib.import_module(
                            "material_models.radiation_damage.spatially_resolved_cluster_dynamics.postprocessing.run_records"),
                        "__checkpoints__": importlib.import_module(f"{MODEL}.checkpoints"),
                        "__lagrange__": importlib.import_module("geometry.mesh.lagrange_tetrahedra"),
                        "__geometry_io__": importlib.import_module("geometry.io"),
                        "__run_dir__": arguments.run, "__mesh_file__": mesh_file, "__study_folder__": study_folder,
                        "__study__": json.loads((study_folder / "comparison.json").read_text(encoding="utf-8"))})
    if arguments.case == "pr10_platform":
        if arguments.march_module is None or arguments.meshes is None:
            raise SystemExit("pr10_platform needs --march-module and --meshes")
        if arguments.run.name != PR10_RUNS["600"]:
            raise SystemExit(f"pr10_platform reads {PR10_RUNS['600']}'s folder (and the runs beside it)")
        record_file = next(folder / "aimms_build_source.json" for folder in (arguments.march_module.parent,
                                                                            arguments.march_module.parent.parent)
                           if (folder / "aimms_build_source.json").exists())
        source = json.loads(record_file.read_text(encoding="utf-8"))
        march_folder = (arguments.aimms_export / MODEL.replace(".", "/") / "march").resolve()
        if Path(source["source_dir"]).resolve() != march_folder:
            raise SystemExit(f"the march module was not built from the export's {march_folder}")
        cmarch = importlib.import_module(f"{MODEL}.march.compiled_march")
        if cmarch.module_file() is None or cmarch.module_file().resolve() != arguments.march_module.resolve():
            raise SystemExit(f"compiled_march loads {cmarch.module_file()}, not {arguments.march_module} "
                             "(set AIMMS_CACHE to the cache that holds it)")
        for tag in PR10_PLATFORM_RUNS:
            stem = PR10_MESHES[tag]
            run_mesh = json.loads((arguments.run.parent / PR10_RUNS[tag] / "mesh_record.json").read_text(encoding="utf-8"))
            copy = json.loads((arguments.meshes / f"{stem}.json").read_text(encoding="utf-8"))
            if sha256(arguments.meshes / f"{stem}.msh") != copy["sha256"] or run_mesh["sha256"] != copy["sha256"]:
                raise SystemExit(f"the mesh {stem} is not the file the run {PR10_RUNS[tag]} read")
        modules.update({"__driver__": importlib.import_module(f"{MODEL}.simulation_driver"),
                        "__march_driver__": importlib.import_module(f"{MODEL}.march_driver"),
                        "__visible__": importlib.import_module(f"{MODEL}.visible_observables"),
                        "__checkpoints__": importlib.import_module(f"{MODEL}.checkpoints"),
                        "__runs_folder__": arguments.run.parent, "__meshes__": arguments.meshes,
                        "__threads__": arguments.threads, "__march_sha256__": sha256(arguments.march_module),
                        "__march_source__": {"source_fingerprint": source["source_fingerprint"]}})

    if arguments.case == "pr12_polycrystal":
        if arguments.meshes is None:
            raise SystemExit("pr12_polycrystal needs --meshes")
        if arguments.run.name != PR12_RUN:
            raise SystemExit(f"pr12_polycrystal reads {PR12_RUN}")
        mesh_file = arguments.meshes / f"{PR12_MESH}.msh"
        mesh_record = json.loads((arguments.meshes / f"{PR12_MESH}.json").read_text(encoding="utf-8"))
        run_mesh = json.loads((arguments.run / "mesh_record.json").read_text(encoding="utf-8"))
        if sha256(mesh_file) != run_mesh["sha256"] or mesh_record["sha256"] != run_mesh["sha256"]:
            raise SystemExit(f"the mesh {PR12_MESH} is not the file the run read")
        modules.update({"__populations__": importlib.import_module(f"{MODEL}.loop_populations"),
                        "__discrete__": importlib.import_module(
                            "material_models.radiation_damage.spatially_resolved_cluster_dynamics.postprocessing.discrete_loops"),
                        "__records__": importlib.import_module(
                            "material_models.radiation_damage.spatially_resolved_cluster_dynamics.postprocessing.run_records"),
                        "__checkpoints__": importlib.import_module(f"{MODEL}.checkpoints"),
                        "__layout__": importlib.import_module(f"{MODEL}.state_layout"),
                        "__lagrange__": importlib.import_module("geometry.mesh.lagrange_tetrahedra"),
                        "__geometry_io__": importlib.import_module("geometry.io"),
                        "__run_dir__": arguments.run, "__mesh_file__": mesh_file, "__mesh_record__": mesh_record})

    first = CASES[arguments.case](modules, record)
    second = CASES[arguments.case](modules, record)
    for name in first[0]:
        if not np.array_equal(first[0][name], second[0][name]):
            raise RuntimeError(f"the case does not recompute bit for bit: {name}")
    if json.dumps(first[1], sort_keys=True) != json.dumps(second[1], sort_keys=True):
        raise RuntimeError("the case's values do not recompute bit for bit")

    sources = {"run": arguments.run.name, "parameters_used.json": sha256(record_path)}
    if arguments.case == "pr10_crystal_size":
        sources["runs"] = {tag: {"run": name, **{f: sha256(arguments.run.parent / name / f) for f in
                                                 ("trajectory.npz", "mesh.npz", "summary.json", "provenance.json",
                                                  "loop_distribution.json", "parameters_used.json")}}
                           for tag, name in PR10_RUNS.items()}
        sources["comparison.json"] = modules["__study_sha256__"]
    if arguments.case == "pr12_polycrystal":
        sources.update({"mesh": {"file": modules["__mesh_file__"].name, "sha256": sha256(modules["__mesh_file__"])},
                        "checkpoints": {f.name: sha256(f) for f in sorted((arguments.run / "checkpoints").glob("*.arrows"))},
                        **{f: sha256(arguments.run / f) for f in ("trajectory.npz", "mesh.npz", "summary.json",
                                                                  "provenance.json", "loop_distribution.json")}})
    if arguments.case in ("pr11_loop_realization", "pr12_polycrystal") and arguments.state_out is None:
        raise SystemExit(f"{arguments.case} needs --state-out")
    if arguments.case == "pr12_polycrystal":
        nodes_m, state_values, checkpoint = modules["__state__"]
        arguments.state_out.parent.mkdir(parents=True, exist_ok=True)
        np.savez(arguments.state_out, nodes_m=nodes_m, values=state_values)
        sources["state_out"] = {"file": arguments.state_out.name, "sha256": sha256(arguments.state_out),
                                "checkpoint": checkpoint.name,
                                "arrays": "nodes_m (n, 3), values (n, 43): the 30 dpa checkpoint's nodes in the run's order"}
    if arguments.case == "pr11_loop_realization":
        nodes_m, state_values, checkpoint = modules["__state__"]
        arguments.state_out.parent.mkdir(parents=True, exist_ok=True)
        np.savez(arguments.state_out, nodes_m=nodes_m, values=state_values)
        sources.update({"mesh": {"file": modules["__mesh_file__"].name, "sha256": sha256(modules["__mesh_file__"])},
                        "discrete_loops_30dpa.csv": sha256(modules["__study_folder__"] / "discrete_loops_30dpa.csv"),
                        "comparison.json": sha256(modules["__study_folder__"] / "comparison.json"),
                        "checkpoint": {"file": checkpoint.name, "sha256": sha256(checkpoint)},
                        "state_out": {"file": arguments.state_out.name, "sha256": sha256(arguments.state_out),
                                      "arrays": "nodes_m (n, 3), values (n, 43): the checkpoint's nodes in the run's order"}})
    if arguments.case == "pr10_platform":
        sources["runs"] = {tag: {"run": PR10_RUNS[tag], **{f: sha256(arguments.run.parent / PR10_RUNS[tag] / f) for f in
                                 ("trajectory.npz", "summary.json", "provenance.json", "parameters_used.json")},
                                 "checkpoints": {f.name: sha256(f) for f in sorted(
                                     (arguments.run.parent / PR10_RUNS[tag] / "checkpoints").glob("*.arrows"))}}
                           for tag in PR10_PLATFORM_RUNS}
    if arguments.case == "pr09_march":
        sources["refined_run"] = {"run": arguments.refined_run.name,
                                  "trajectory.npz": sha256(arguments.refined_run / "trajectory.npz"),
                                  "checkpoints": {f.name: sha256(f) for f in sorted((arguments.refined_run / "checkpoints").glob("*.arrows"))}}
        sources["checkpoints"] = {f.name: sha256(f) for f in sorted((arguments.run / "checkpoints").glob("*.arrows"))}
    if arguments.case in ("pr06_mean_field", "pr08_fast_step", "pr09_march"):
        sources.update({"provenance.json": sha256(arguments.run / "provenance.json"),
                        "trajectory.npz": sha256(arguments.run / "trajectory.npz")})
    write_bundle(arguments.out, arguments.case, *first, sources)


if __name__ == "__main__":
    main()
