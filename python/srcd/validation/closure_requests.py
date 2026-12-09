"""The requests of PR 3's comparison: the closure, the family geometry and the capture efficiencies evaluated on a
lattice of family states (migration plan, PR 3).

One list of requests, generated here from the inputs a bundle records, is evaluated twice: by AIMMS's compiled module
``zircaloy_closure_kernels`` in ``export_aimms_references.py`` and by MoDELib's ``tests/srcd/SRCDClosureKernels`` in
``validate_pr.py``. A request is ``(op, arguments)``; its line is the op and the arguments, numbers written with
``repr`` (which a double reads back exactly). The bundle records the SHA-256 of the lines, so that both sides are held
to the same requests.

The lattice: 2 densities x 12 mean sizes x 14 widths (Delta from 1 - 1e-14 to 30, the clamp below 1 included), at
width floors 0 and 0.05, and the degenerate states (empty, negative, the underflow of c^2, the activation's edges).
About 350 states, not the plan's 10^4 (a stated deviation: each state carries some 140 evaluations, and the bundle is
held under 1 MB).
"""
from __future__ import annotations

import hashlib
import math

FAMILIES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "sfp", "sfbp", "cf", "cp")
SPECIES = ("v", "i", "2i", "3i")

DENSITIES = (1e-12, 1e-6)
MEAN_SIZES = (1.05, 2.0, 4.0, 10.0, 30.0, 100.0, 300.0, 1e3, 1e4, 1e5, 1e6, 3e7)
WIDTHS = (1.0 - 1e-14, 1.0, 1.0 + 1e-12, 1.0 + 1e-8, 1.001, 1.01, 1.1, 1.5, 2.0, 3.0, 4.0, 10.0, 30.0, 0.999)
WIDTH_FLOORS = (0.0, 0.05)
EXPONENTS = (-1.0, -0.5, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
DERIVATIVE_EXPONENTS = (0.5, 1.5)
WEIGHTED = ((1.0, 0.0), (1.0, 1.0), (0.5, 1.0), (1.5, 2.0))
DENSITY_SIZES = (0.3, 1.0, 3.0)                  # times the mean size
THRESHOLDS = (0.1, 0.5, 1.0, 2.0, 10.0)          # times the mean size
DERIVATIVE_THRESHOLDS = (0.5, 2.0)
ACTIVATION = (1e-18, 0.1)                        # n_on, delta: the parameter file's
SMOOTH_STEP_POINTS = (-1.0, 0.0, 1.0 / 745.0, math.nextafter(1.0 / 745.0, 1.0), 0.01, 0.25, 0.5, 0.75, 0.99,
                      math.nextafter(1.0 - 1.0 / 745.0, 0.0), 1.0 - 1.0 / 745.0, 1.0, 2.0)

#: The arguments of an op that are options of the request, not inputs: never moved by one ulp.
OPTIONS = {"params": (3,), "fmom": (3,), "fmomd": (3,), "wratio": (3, 4), "wpow": (3,), "dens": (4,), "densd": (4,),
           "gate": (4, 5, 6), "gated": (4, 5, 6), "act": (3, 4), "actd": (3, 4)}
#: The numbers each op writes.
OUTPUTS = {"params": 4, "fmomd": 4, "densd": 4, "gated": 4, "actd": 4, "sinkd": 4, "shape": 4, "fault": 2,
           "faultpd": 2, "edges": 2}


def outputs(op: str) -> int:
    return OUTPUTS.get(op, 1)


def states() -> list[tuple[float, float, float]]:
    """The family states (n, c, q), per host atom."""
    out = []
    for n in DENSITIES:
        for mean in MEAN_SIZES:
            c = n * mean
            for width in WIDTHS:
                out.append((n, c, width * c * c / n))
    out += [(0.0, 1e-8, 1e-6), (1e-8, 0.0, 0.0), (-1e-9, 1e-8, 1e-7), (1e-8, -1e-8, 1e-8),
            (1e-170, 1e-168, 1e-166), (1e-200, 3e-199, 1e-196), (5e-19, 1e-17, 3e-16), (1e-18, 2e-17, 6e-16),
            (2e-18, 4e-17, 1e-15), (1e-6, 1e-6, 1.2e-6), (1e-6, 1.05e-6, 1.3e-6), (1e-6, 1.1e-6, 1.5e-6)]
    return out


def closure_requests() -> list[tuple]:
    requests = []
    for n, c, q in states():
        mean = c / n if n > 0.0 and c > 0.0 else 1.0
        for eps in WIDTH_FLOORS:
            requests.append(("params", n, c, q, eps))
        for a in EXPONENTS:
            requests.append(("fmom", n, c, q, a))
        for a in DERIVATIVE_EXPONENTS:
            requests.append(("fmomd", n, c, q, a))
        for a, p in WEIGHTED:
            requests.append(("wratio", n, c, q, a, p))
        requests.append(("wpow", n, c, q, 0.5))
        requests.append(("perim", n, c, q))
        for eps in WIDTH_FLOORS:
            for f in DENSITY_SIZES:
                requests.append(("dens", n, c, q, f * mean, eps))
        requests.append(("densd", n, c, q, mean, 0.05))
        for eps in WIDTH_FLOORS:
            for f in THRESHOLDS:
                for j in (0.0, 1.0, 2.0):
                    for above in (1.0, 0.0):
                        requests.append(("gate", n, c, q, f * mean, j, above, eps))
            for f in DERIVATIVE_THRESHOLDS:
                for j in (0.0, 2.0):
                    requests.append(("gated", n, c, q, f * mean, j, 1.0, eps))
        requests.append(("act", n, c, q, *ACTIVATION))
        requests.append(("actd", n, c, q, *ACTIVATION))
    for z in SMOOTH_STEP_POINTS:
        requests.append(("step", z))
    return requests


def anisotropies(inputs: dict) -> dict[str, float]:
    """p^m at the reference temperature (eq:pm), as AIMMS's module computes it (exp(-dE/(6 kB T)))."""
    k_b = 8.617333262e-5
    T = inputs["reference_temperature"]
    return {m: math.exp(-inputs[f"migration_split_{m}"] / (6.0 * k_b * T)) for m in SPECIES}


def geometry_requests(inputs: dict) -> list[tuple]:
    requests = []
    omega, a = inputs["omega"], inputs["lattice_a"]
    c_over_a = inputs["lattice_c"] / inputs["lattice_a"]
    s_tilde, l_tilde = inputs["s_tilde"], inputs["l_tilde"]
    sizes = (1.0, 2.0, 37.5, 1e3, 1e6)
    for k in FAMILIES:
        lam = inputs[f"lambda_{k}"]
        for m in (0.0,) + sizes:
            requests.append(("len", lam, m))
            requests.append(("total", k, lam, m, l_tilde))
        for length in (3e-10, 2e-9, 5e-8):
            requests.append(("size", lam, length))
            requests.append(("fault", k, length, s_tilde))
            requests.append(("edges", k, length, l_tilde))
            requests.append(("gb", length, lam))
        requests.append(("faultpd", k, a, s_tilde))
        if inputs[f"edge_component_{k}"] > 0.0:
            requests.append(("loopr", omega, inputs[f"edge_component_{k}"]))
            requests.append(("loopc", 2e-9, inputs[f"edge_component_{k}"], omega))
    for length in (3e-10, 2e-9, 5e-8):
        requests.append(("pyrc", length, a))
        requests.append(("bipc", length, a))
    for ratio in (c_over_a, 1.5925, 1.593, 1.6330):
        requests.append(("shape", ratio))
    return requests


def capture_requests(inputs: dict) -> list[tuple]:
    requests = []
    p = anisotropies(inputs)
    z0v, z0i, z_n, chi = inputs["z0_v"], inputs["z0_i"], inputs["z_n"], inputs["chi"]
    c_sfp, c_sfbp, omega = inputs["c_sfp"], inputs["c_sfbp"], inputs["omega"]
    T = inputs["reference_temperature"]
    for m in SPECIES:
        for temperature in (473.0, T, 673.0):
            requests.append(("aniso", inputs[f"migration_split_{m}"], temperature))
    for habit in ("prismatic", "basal"):
        for value in (0.5, p["v"], 1.0, p["i"], 2.0):
            requests.append(("orient", habit, value))
    for fc in ("interstitial", "vacancy"):
        for sc in ("interstitial", "vacancy"):
            requests.append(("charf", fc, sc, chi))
    for m in SPECIES:
        requests.append(("bias", m, z0v, z0i))
        requests.append(("netsink", m, z_n, p[m], inputs["rho_n_0"]))
    for k in FAMILIES:
        requests.append(("capedge", k, c_sfp, c_sfbp))
        for m in SPECIES:
            requests.append(("charsign", k, m))
            for sipa in (1.0, 1.1):
                requests.append(("cap", k, m, z0v, z0i, p[m], chi, sipa))
        lam = inputs[f"lambda_{k}"]
        for size in (2.0, 100.0, 1e4):
            requests.append(("sigma", k, size, lam, omega, c_sfp, c_sfbp))
        for mean in (10.0, 1e3):
            for width in (1.0, 1.5, 4.0):
                n = 1e-6
                c = n * mean
                for op in ("sink", "sinkd"):
                    requests.append((op, k, n, c, width * c * c / n, lam, omega, c_sfp, c_sfbp))
    return requests


def nature_requests(inputs: dict) -> list[tuple]:
    """capnat: no AIMMS function (AIMMS applies beta_IV in its rate kernels); held to the cap requests by identity."""
    p = anisotropies(inputs)
    out = []
    for beta in (inputs["nature_asymmetry"], 1.0):
        for k in FAMILIES:
            for m in SPECIES:
                out.append(("capnat", k, m, inputs["z0_v"], inputs["z0_i"], p[m], inputs["chi"], 1.0, beta))
    return out


def requests(inputs: dict) -> list[tuple]:
    """Every request compared with AIMMS, in order."""
    return closure_requests() + geometry_requests(inputs) + capture_requests(inputs)


def line(request: tuple) -> str:
    return " ".join([request[0]] + [x if isinstance(x, str) else repr(float(x)) for x in request[1:]])


def digest(lines: list[str]) -> str:
    return hashlib.sha256(("\n".join(lines) + "\n").encode("utf-8")).hexdigest()


def perturbable(request: tuple) -> list[int]:
    """The positions (in request[1:]) of the numeric inputs moved by one ulp for V2's tolerance. An input that is
    exactly zero is not moved: one ulp from zero is a denormal that turns an empty family into a nonempty one (a
    different branch, not round-off), so a result on such a state is compared to its own ulp."""
    options = OPTIONS.get(request[0], ())
    return [i for i, x in enumerate(request[1:]) if not isinstance(x, str) and i not in options and x != 0.0]
