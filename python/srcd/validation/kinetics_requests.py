"""The requests of PR 5 (the kinetics: the rate kernels, the right-hand side and its Jacobian), shared by the
exporter (export_aimms_references.py, case ``pr05_kinetics``) and the validation (validate_pr.py, PR 5).

A request is an evaluation of the right-hand side at one material point: its options (a word of six letters, the
driver's), its conditions, and the 43 entries of the state. ``write`` makes the request set once, with the copied
reference's state generators (kinetics_reference.py) and the states of AIMMS's runs (extract_run_states.py), and stores
it as an ``.npz``; the exporter evaluates AIMMS's module on that file and keeps it in the bundle, and the validation
reads it from the bundle and makes it again to check that it is the same.

The groups (``GROUPS``):

- ``admissible``: random admissible states (kinetics_reference.admissible_state) under the six configurations of
  ``CONFIGURATIONS``, at 473, 573 and 673 K, the specimen's multiplier s on every second state and its prismatic
  cascade partition (eq:cascade-fraction-specimen) on every third, a nucleus size (eq:nucleus-size-material) on every
  seventh; the slow step's states are layered (eq:boundary-traffic) with gradients drawn so that R |grad c| crosses c;
- ``basal_active``: states in which the collapses, the coalescence, the dissolution and the emission fire at once
  (AIMMS's B12 generator, written here again), the closed homogeneous configuration;
- ``dissolving`` and ``small_vacancy_loops``: kinetics_reference.dissolving_compact_state and small_vacancy_loop_state,
  every control on (P13 with k^2_gb 1e12 1/m^2, P14 at 10 nm);
- ``run``: the states of the runs, each with its run's options and conditions (the march's slow step at its node's
  distance, not layered: the checkpoints do not hold the gradients; the march's volume means at the cube's center; the
  mean field's surrogate with its k^2_gb);
- ``seed``: B04's seeded state.

The Jacobian is compared at the requests ``JACOBIAN`` picks and the process contributions at ``PROCESS`` (the bundle's
size: migration plan, sec:mig-validation, a bundle under 1 MB is committed).
"""
from __future__ import annotations

import hashlib
import math

import numpy as np


class _LazyReference:
    """kinetics_reference.py, imported on first use: it needs scipy, which the exporter's interpreter does not have and
    does not need (it reads the request set from a file)."""

    def __getattr__(self, name):
        import kinetics_reference
        return getattr(kinetics_reference, name)


ref = _LazyReference()

N = 43
UNKNOWNS = 35
SEED = 20261209
TEMPERATURES = (473.0, 573.0, 673.0)
DISPLACEMENT_RATE = 1e-7
#: name -> (word, k^2_gb, boundary distance rule, layered); the word's letters: frozen, P13, P14, thermal, basal, smooth
CONFIGURATIONS = {
    "surrogate": ("01011", "sink", "none", False),
    "slow_step": ("10111", "none", "drawn", True),
    "closed": ("00011", "none", "none", False),
    "all_on": ("01111", "sink", "fixed", False),
    "no_thermal_emission": ("01101", "sink", "fixed", False),
    "no_basal_chain": ("01110", "sink", "fixed", False),
}
COUNTS = {"admissible": 330, "basal_active": 30, "dissolving": 15, "small_vacancy_loops": 15}
JACOBIAN_GROUPS = {"admissible": 6, "basal_active": 1, "dissolving": 1, "small_vacancy_loops": 1, "run": 4, "seed": 1}
PROCESS_GROUPS = {"admissible": 4, "basal_active": 1, "dissolving": 1, "small_vacancy_loops": 1, "run": 2}
#: B04's seed (n per host atom, m_bar, Delta) and mobile concentrations, as AIMMS's test_ledger_closure.py sets them
B04_SEED = {"a1": (1e-9, 100.0, 1.2), "a2": (1e-9, 80.0, 1.2), "a3": (1e-9, 120.0, 1.3), "a1v": (5e-10, 50.0, 1.2),
            "a2v": (5e-10, 60.0, 1.2), "a3v": (5e-10, 40.0, 1.2), "sfp": (2e-10, 30.0, 1.05),
            "sfbp": (1e-11, 40.0, 1.05), "cf": (1e-10, 500.0, 1.2), "cp": (2e-11, 1000.0, 1.2)}
B04_MOBILE = {"v": 1e-12, "i": 1e-13, "2i": 1e-18, "3i": 1e-18}
#: the cube's half edge of the march (600 nm): the volume means are evaluated at its center
MARCH_CENTER_DISTANCE = 3e-7


def set_family(state, family, n, mbar, width):
    c = n * mbar
    state[ref.idx(f"n_{family}")] = n
    state[ref.idx(f"c_{family}")] = c
    state[ref.idx(f"q_{family}")] = width * c * c / n


def basal_active_state(rng, values, m_min, gate_bcol):
    """AIMMS's B12 state (test_basal_conservation.basal_active_state), written again: the pyramid above m*_col (its
    lower bound of the faulted loops, m_min[cf]), the bipyramid above m*_bcol, a dense faulted-loop family, the vacancy
    prismatic families at m_van."""
    state = np.zeros(N)
    for s, low, high in (("v", -12, -8), ("i", -12.5, -8.5), ("2i", -18, -14), ("3i", -18, -14)):
        state[ref.idx(f"c_{s}")] = 10 ** rng.uniform(low, high)
    for f in ("a1", "a2", "a3"):
        set_family(state, f, 10 ** rng.uniform(-10, -8), 10 ** rng.uniform(1, 3), rng.uniform(1.05, 2.0))
    for f in ("a1v", "a2v", "a3v"):
        set_family(state, f, 10 ** rng.uniform(-11, -9), rng.uniform(0.5, 2.0) * values["m_van"], rng.uniform(1.05, 2.0))
    set_family(state, "sfp", 10 ** rng.uniform(-11, -9), m_min["cf"] * rng.uniform(0.8, 3.0), rng.uniform(1.05, 1.5))
    set_family(state, "sfbp", 10 ** rng.uniform(-12, -10), gate_bcol * rng.uniform(0.8, 3.0), rng.uniform(1.05, 1.5))
    set_family(state, "cf", 10 ** rng.uniform(-8, -7), 10 ** rng.uniform(2.7, 3.7), rng.uniform(1.05, 1.5))
    set_family(state, "cp", 10 ** rng.uniform(-11, -9), 10 ** rng.uniform(3.0, 4.0), rng.uniform(1.05, 1.5))
    state[ref.idx("rho_N")] = 10 ** rng.uniform(12, 14)
    return state


def b04_state(values):
    state = np.zeros(N)
    for s, c in B04_MOBILE.items():
        state[ref.idx(f"c_{s}")] = c
    for family, (n, mbar, width) in B04_SEED.items():
        set_family(state, family, n, mbar, width)
    state[ref.idx("rho_N")] = values["rho_n_0"]
    return state


def conditions_row(T, G, d, k2, s, layered, gradient, cp, qcp, mnuc):
    return [T, G, d, k2, s, 1.0 if layered else 0.0, *gradient, cp, qcp, mnuc]


CONDITION_COLUMNS = ("temperature_k", "displacement_rate", "boundary_distance_m", "grain_boundary_sink_strength_m2",
                     "network_density_multiplier", "layered", "gradient_v", "gradient_i", "gradient_2i", "gradient_3i",
                     "prismatic_cascade_partition", "prismatic_cascade_activation_energy_ev", "prismatic_nucleus_size")


def make(values: dict, m_min: dict, gate_bcol: float, run_states: dict) -> dict:
    """The request set: ``words`` (each request's six letters), ``conditions`` (13 columns, CONDITION_COLUMNS; a
    negative cp, qcp or m_nuc is "not given"), ``states`` (43), ``groups`` and ``labels``, ``jacobian`` and ``process``
    (the indices of the requests at which they are compared)."""
    rng = np.random.default_rng(SEED)
    words, conditions, states, groups, labels = [], [], [], [], []
    s_file = values["network_density_multiplier"]
    cp_file = values["prismatic_cascade_partition"]
    smooth = "1"

    def add(word, cond, state, group, label):
        words.append(word)
        conditions.append([float(x) for x in cond])
        states.append(np.asarray(state, dtype=float))
        groups.append(group)
        labels.append(label)

    names = list(CONFIGURATIONS)
    for n in range(COUNTS["admissible"]):
        config = names[n % len(names)]
        letters, sink, distance, layered = CONFIGURATIONS[config]
        word = letters + ("1" if (n // len(names)) % 2 == 0 else "0")   # smooth and clamped closures in turn
        state = ref.admissible_state(rng, values)
        T = float(rng.choice(TEMPERATURES))
        k2 = 10 ** rng.uniform(11.0, 13.0) if sink == "sink" else 0.0
        d = {"none": 0.0, "fixed": 1e-8, "drawn": 10 ** rng.uniform(math.log10(3e-9), math.log10(1e-7))}[distance]
        gradient = [0.0] * 4
        if layered:
            gradient = [state[ref.idx(f"c_{s}")] / d * rng.uniform(0.0, 3.0) * 10 ** rng.uniform(-1.0, 1.0)
                        for s in ref.SPECIES]
        s = s_file if n % 2 else 1.0
        cp = cp_file if n % 3 == 0 else -1.0
        mnuc = 2.0 * values["m_nuc_a"] if n % 7 == 0 else -1.0
        add(word, conditions_row(T, DISPLACEMENT_RATE, d, k2, s, layered, gradient, cp, -1.0, mnuc), state,
            "admissible", f"admissible {n} {config}")
    for n in range(COUNTS["basal_active"]):
        state = basal_active_state(rng, values, m_min, gate_bcol)
        T = float(rng.choice(TEMPERATURES))
        add("000110", conditions_row(T, DISPLACEMENT_RATE, 0.0, 0.0, 1.0, False, [0.0] * 4, -1.0, -1.0, -1.0), state,
            "basal_active", f"basal_active {n}")
    for group, generator in (("dissolving", ref.dissolving_compact_state),
                             ("small_vacancy_loops", ref.small_vacancy_loop_state)):
        for n in range(COUNTS[group]):
            state = generator(rng, values)
            T = float(rng.choice((573.0, 668.0, 723.0)))
            add("011110", conditions_row(T, DISPLACEMENT_RATE, 1e-8, 1e12, 1.0, False, [0.0] * 4, -1.0, -1.0, -1.0),
                state, group, f"{group} {n}")
    for state, distance, label in zip(run_states["states"], run_states["boundary_distance_m"], run_states["labels"]):
        label = str(label)
        kind = label.rsplit("|", 1)[1]
        if kind == "mean_field":
            word, d, k2 = "010111", 0.0, 1e12
        elif distance < 0.0:
            word, d, k2 = "101111", MARCH_CENTER_DISTANCE, 0.0
        else:
            word, d, k2 = "101111", float(distance), 0.0
        add(word, conditions_row(573.0, DISPLACEMENT_RATE, d, k2, s_file, False, [0.0] * 4, cp_file, -1.0, -1.0),
            state, "run", label)
    add("000110", conditions_row(573.0, DISPLACEMENT_RATE, 0.0, 0.0, 1.0, False, [0.0] * 4, -1.0, -1.0, -1.0),
        b04_state(values), "seed", "B04 seed")
    groups_array = np.array(groups)

    def pick(counts):
        chosen = []
        for group, count in counts.items():
            members = np.flatnonzero(groups_array == group)
            chosen += [int(i) for i in members[np.linspace(0, len(members) - 1, count).round().astype(int)]]
        return np.array(sorted(set(chosen)), dtype=np.int64)

    return {"words": np.array(words), "conditions": np.array(conditions), "states": np.array(states),
            "groups": groups_array, "labels": np.array(labels), "jacobian": pick(JACOBIAN_GROUPS),
            "process": pick(PROCESS_GROUPS)}


def line(op: str, word: str, conditions, state) -> str:
    """The driver's request line (SRCDKineticsKernels): ``op word T G d k2 s flag g g g g cp qcp mnuc | state``."""
    return " ".join([op, word] + [repr(float(x)) for x in conditions] + ["|"] + [repr(float(x)) for x in state])


def digest(requests: dict) -> str:
    """The SHA-256 of the request set's numbers and words, as the bundle records it."""
    h = hashlib.sha256()
    for key in ("words", "conditions", "states", "groups", "labels", "jacobian", "process"):
        h.update(key.encode())
        h.update(np.ascontiguousarray(requests[key]).tobytes() if requests[key].dtype.kind != "U"
                 else "\n".join(map(str, requests[key])).encode())
    return h.hexdigest()


def aimms_conditions(row) -> dict:
    """AIMMS's conditions dictionary (compiled_kinetics.conditions, with the bindings' boundary_gradient_<species> of
    eq:boundary-traffic) of a request's 13 columns."""
    T, G, d, k2, s, layered, g_v, g_i, g_2i, g_3i, cp, qcp, mnuc = (float(x) for x in row)
    out = {"temperature_k": T, "displacement_rate_dpa_s": G, "boundary_distance_m": d,
           "grain_boundary_sink_strength_m2": k2}
    if layered != 0.0:
        out.update({"boundary_gradient_v": g_v, "boundary_gradient_i": g_i, "boundary_gradient_2i": g_2i,
                    "boundary_gradient_3i": g_3i})
    if s != 1.0:
        out["network_density_multiplier"] = s
    if cp >= 0.0:
        out["prismatic_cascade_partition"] = cp
    if qcp >= 0.0:
        out["prismatic_cascade_activation_energy_ev"] = qcp
    if mnuc >= 0.0:
        out["prismatic_nucleus_size"] = mnuc
    return out


def aimms_options(word: str, closure: dict) -> dict:
    """AIMMS's options dictionary of a request's six letters; ``closure`` is the file's smooth closure (its numbers)."""
    switch = {"1": "on", "0": "off"}
    out = {"mobile_block": "frozen" if word[0] == "1" else "integrated", "grain_boundary_sink": switch[word[1]],
           "boundary_loop_removal": switch[word[2]], "thermal_emission": switch[word[3]], "basal_chain": switch[word[4]]}
    if word[5] == "1":
        out.update({"closure": "smooth", **closure})
    else:
        out["closure"] = "clamped"
    return out


def make_from_files(parameter_file, run_states_file) -> dict:
    """The request set of a parameter file of Library/SRCD/ and the states extract_run_states.py wrote."""
    from pathlib import Path
    from validate_pr import read_parameter_file
    values = read_parameter_file(Path(parameter_file))
    m_min = ref.lower_bounds(values)
    gate_bcol = ref.collapse_gate_by_brent(values, "bcol")
    run_states = dict(np.load(run_states_file))
    requests = make(values, m_min, gate_bcol, run_states)
    requests["run_states"] = run_states["states"]
    requests["run_boundary_distance_m"] = run_states["boundary_distance_m"]
    requests["run_labels"] = run_states["labels"]
    requests["run_files"] = run_states["files"]
    return requests


def main() -> None:
    import argparse
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    parser = argparse.ArgumentParser(description="Write PR 5's request set.")
    parser.add_argument("--parameters", type=Path, required=True, help="the parameter file of Library/SRCD/")
    parser.add_argument("--run-states", type=Path, required=True, help="the output of extract_run_states.py")
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    requests = make_from_files(arguments.parameters, arguments.run_states)
    np.savez(arguments.out, **requests)
    print(f"{len(requests['words'])} requests ({len(requests['jacobian'])} with the Jacobian, "
          f"{len(requests['process'])} with the processes), sha256 {digest(requests)} -> {arguments.out}")


if __name__ == "__main__":
    main()
