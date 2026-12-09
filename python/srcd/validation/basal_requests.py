"""The requests of PR 4's comparison: the basal chain's energies, critical sizes, collapse rates and Gauss-Hermite
emission (migration plan, PR 4).

One list of requests is evaluated twice: by AIMMS's compiled module ``zircaloy_kinetics_kernels`` (built from the
export by AIMMS's bridge) in ``export_aimms_references.py``, and by MoDELib's ``tests/srcd/SRCDBasalKernels`` on the
parameter file in ``validate_pr.py``. A request is ``(op, arguments)``; its line is the op and the arguments, numbers
written with ``repr`` (read back exactly) and counts as integers. AIMMS's bindings take the parameter array, so the
basal inputs are the file's on the MoDELib side and the array's on AIMMS's (both the run record's
``kernel_inputs_si``; PR 1). A kappa of -1 keeps the file's kappa_p.

The family requests carry the capture efficiency Z_{k,v} and the mean diffusivity Dbar^v that AIMMS's
``family_emission`` computes from the parameter set at each temperature; the bundle records them (``family_zd``), and
the request ``zd`` holds MoDELib's own to them.
"""
from __future__ import annotations

import hashlib

import numpy as np

STATES = ("sfp", "sfbp", "cf", "cp")
TRANSITIONS = ("col", "bcol", "coal")
FAMILIES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "sfp", "sfbp", "cf", "cp")

#: The sizes of the energies: 2 to 1e6 vacancies, 4 per decade, and the sizes the manuscript quotes.
SIZES = tuple(float(x) for x in np.round(np.logspace(np.log10(2.0), 6.0, 23), 12)) + (10.0, 30.0, 34.7, 100.0, 400.0, 891.0)
#: kappa_p: the file's (-1), the manuscript's bounds and reference, and the bipyramid's discontinuity.
ENERGY_KAPPAS = (-1.0, 0.31, 0.535, 0.62)
#: The scan of the critical sizes in kappa_p (0.30 to 0.70 by 0.01, and about the bipyramid's drop near 0.579).
GATE_KAPPAS = tuple(float(round(x, 2)) for x in np.arange(0.30, 0.7001, 0.01)) + (0.578, 0.5785, 0.579, 0.5795, 0.580)
TEMPERATURES = (450.0, 573.0, 673.0, 750.0)
RATE_SIZES = (150.0, 210.0, 400.0, 401.0, 450.0, 891.0, 1000.0, 2000.0, 1e4)
RATE_GATES = (-1.0, 400.0, 891.0)
EMISSION = ((1.0, 1.46e-17),)                     # Z, Dbar^v of tab:S-novc
SURFACE_ENERGY = 1.69                             # gamma_s of eq:Evc [J/m^2]
RULE_COUNTS = (1, 2, 3, 4, 5, 8, 12, 16, 20, 24, 32, 64)
FAMILY_MEANS = (10.0, 50.0, 100.0, 400.0, 2000.0)
FAMILY_WIDTHS = (1.0, 1.001, 1.05, 1.2, 1.3, 1.5, 2.0, 3.0)
FAMILY_NODES = (4, 8, 16, 32, 64)
FAMILY_TEMPERATURES = (573.0, 673.0)
FAMILY_NUMBER = 1e-9

#: The numbers each op writes.
OUTPUTS = {"diag": 12 + 10 + 2 + 4 + 4, "gates": 12, "energy": 5, "trans": 1, "rate": 4, "emit": 1, "cavity": 3,
           "family": 5, "zd": 3}
#: The arguments of an op that are options, never moved by one ulp (positions in request[1:]).
OPTIONS = {"diag": (), "gates": (1,), "energy": (2,), "trans": (2,), "rate": (3,), "family": (7,), "rule": (0,)}


def outputs(request: tuple) -> int:
    if request[0] == "rule":
        return 2 * int(request[1])
    return OUTPUTS[request[0]]


def family_states() -> list[tuple[float, float, float]]:
    out = []
    for mean in FAMILY_MEANS:
        for width in FAMILY_WIDTHS:
            c = FAMILY_NUMBER * mean
            out.append((FAMILY_NUMBER, c, width * c * c / FAMILY_NUMBER))
    out += [(0.0, 1e-8, 1e-6), (1e-9, 1e-7, 1e-5 * 0.999)]   # the empty family, a width below 1 (the clamp)
    return out


def requests(family_zd: dict, file_kappa: float) -> list[tuple]:
    """Every request compared with AIMMS, in order. ``family_zd[T][state]`` is (Z_{k,v}, Dbar^v) at T."""
    out = [("diag", T) for T in TEMPERATURES]
    out += [("gates", kappa, 1e6) for kappa in GATE_KAPPAS + (file_kappa,)]
    for kappa in ENERGY_KAPPAS:
        for state in STATES:
            out += [("energy", state, m, kappa) for m in SIZES]
        for t in TRANSITIONS:
            out += [("trans", t, m, kappa) for m in SIZES]
    for t in ("col", "bcol"):
        for gate in RATE_GATES:
            for T in TEMPERATURES:
                out += [("rate", t, m, T, gate) for m in RATE_SIZES]
    for state in ("sfp", "sfbp"):
        for z, d in EMISSION:
            for T in (573.0,):
                out += [("emit", state, m, T, z, d) for m in SIZES]
    for z, d in EMISSION:
        out += [("cavity", m, SURFACE_ENERGY, 573.0, z, d) for m in SIZES]
    out += [("rule", n) for n in RULE_COUNTS]
    for T in FAMILY_TEMPERATURES:
        out.append(("zd", T))
        for state in ("sfp", "sfbp"):
            z, d = family_zd[repr(T)][state]
            for n, c, q in family_states():
                out += [("family", state, n, c, q, z, d, T, nodes) for nodes in FAMILY_NODES]
    return out


def line(request: tuple) -> str:
    def text(x):
        if isinstance(x, str):
            return x
        if isinstance(x, (int, np.integer)):
            return str(int(x))
        return repr(float(x))
    return " ".join([request[0]] + [text(x) for x in request[1:]])


def digest(lines: list[str]) -> str:
    return hashlib.sha256(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()


def perturbable(request: tuple) -> list[int]:
    """The positions (in request[1:]) of the numeric inputs moved by one ulp: not options, not names, not counts, not
    zero (one ulp from zero is a different branch), not the kappa sentinel -1."""
    options = OPTIONS.get(request[0], ())
    return [i for i, x in enumerate(request[1:])
            if isinstance(x, float) and i not in options and x != 0.0 and x != -1.0]


#: The basal and emission inputs of the parameter array that AIMMS's functions read, each moved by one ulp for V2.
ARRAY_INPUTS = ("omega", "lattice_a", "lattice_c", "c_sfp", "c_sfbp", "lambda_sfp", "lambda_sfbp", "lambda_cf",
                "lambda_cp", "burgers_cf", "burgers_cp", "fault_energy_cf", "line_energy_prefactor", "e_f_v",
                "m_min_interstitial", "m_min_vacancy", "kappa_p", "gamma_pi", "b_b", "b_pi", "b_e", "s_tilde",
                "l_tilde", "ledge_height", "debye_frequency", "kink_pair_energy", "shear_modulus", "d0",
                "migration_energy_v", "migration_split_v", "z0_v", "z0_i", "chi")
