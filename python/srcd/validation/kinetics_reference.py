# Copied from AIMMS at commit 908940e, validation/tests/radiation_damage/spatially_resolved_cluster_dynamics/
# kinetics_reference.py (decision:srcd-public: the SRCD part of AIMMS is public under GPL v2), declared in
# include/SRCD/COPIED_FROM_AIMMS.md. Converted: AIMMS's state_layout is replaced by MoDELib's declaration
# (python/srcd/network/declaration.py), and AIMMS's unused import of kinetic_parameters is dropped; the arithmetic is
# unchanged. It is the Python reference of PR 5's V1 (per process), written in AIMMS from the manuscript's equations and
# independent of the C++ kernels (AIMMS's and MoDELib's).
"""A reference for the kinetic core, written in Python from the manuscript's equations and independent of the C++
(model/kinetics/): the contribution of every process class P1-P15 and of the lower-bound flux J^min to the 43 entries
of the state at one state, the random admissible states of benchmark B06, the closed-form quantities the tests
compare with (the sink strengths of Eq. KL, the climb speed of Eq. vabs), and since step 2 the basal chain: the
energies of the four basal states with kappa_p (Eqs. Ebasal, fbasal, Lbasal), the emission energies (Eqs. S-eps-chain,
eps-loop), the collapse gates as the zeros of Eq. dEbasal found by Brent's method (where the C++ iterates Eq. mstar to
a fixed point), the ledge-collapse rate (Eq. nu-col), the Gauss-Hermite averaged emission of the pyramid and bipyramid
(Eqs. emission, S-em-moments, with numpy's hermgauss) and the diffusion tensors (Eqs. Dtensor, Emsplit, pm, Deff).

Every formula carries the manuscript's label. The reference uses math, numpy and scipy only; the log-normal closure is
rewritten here from Eqs. lognormal, frac-moments and gate rather than taken from the compiled closure, so that the two
implementations share nothing but the manuscript.
"""
from __future__ import annotations

import math

import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import brentq

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "network"))
import declaration  # noqa: E402


class layout:
    """The state layout of tab:S-state from MoDELib's declaration (in place of AIMMS's state_layout)."""
    ENTRY_NAMES = tuple(declaration.state_entries())
    STATE_SIZE = len(ENTRY_NAMES)
    FAMILIES = tuple(k for k, _ in declaration.FAMILIES)
    MOBILE_SPECIES = ("v", "i", "2i", "3i")

    @staticmethod
    def index_of(entry: str) -> int:
        return layout.ENTRY_NAMES.index(entry)

KB = 8.617333262e-5          # eV/K
EV = 1.602176634e-19         # J
FAMILIES = layout.FAMILIES
SPECIES = layout.MOBILE_SPECIES
SIGNED_CONTENT = {"v": -1, "i": 1, "2i": 2, "3i": 3}
CHARACTER = {"v": "v", "i": "i", "2i": "i", "3i": "i"}
FAMILY_CHARACTER = {"a1": "i", "a2": "i", "a3": "i", "a1v": "v", "a2v": "v", "a3v": "v",
                    "sfp": "v", "sfbp": "v", "cf": "v", "cp": "v"}
FAMILY_POLARITY = {k: (+1 if ch == "i" else -1) for k, ch in FAMILY_CHARACTER.items()}
HABIT = {"a1": "prismatic", "a2": "prismatic", "a3": "prismatic", "a1v": "prismatic", "a2v": "prismatic",
         "a3v": "prismatic", "sfp": "basal", "sfbp": "basal", "cf": "basal", "cp": "basal"}
LOOPS = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "cf", "cp")
CASCADE_FED = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "sfp", "sfbp")
PROCESSES = tuple(f"P{k}" for k in range(1, 17)) + ("Jmin",)
E2 = math.e ** 2
GAUSS_HERMITE_NODES = 16        # B10


def idx(entry: str) -> int:
    return layout.index_of(entry)


# ── the basal chain: Eqs. Ebasal, fbasal, Lbasal, S-eps-chain, eps-loop, S-Eb, dEbasal, mstar, dg, nu-col ──────────
def basal_fault_energy(v, k):
    """f_k of Eq. fbasal, J: the pyramid a^2 (sqrt3/2 gamma_b + 3 s_tilde gamma_pi), the bipyramid 3 s_tilde a^2
    gamma_pi, the faulted loop sqrt3/2 a^2 gamma_b, the perfect loop 0."""
    a2 = v["lattice_a"] ** 2
    gamma_b, gamma_pi, s = v["fault_energy_cf"], v["gamma_pi"], v["s_tilde"]
    return {"sfp": a2 * (math.sqrt(3.0) / 2.0 * gamma_b + 3.0 * s * gamma_pi), "sfbp": 3.0 * s * a2 * gamma_pi,
            "cf": math.sqrt(3.0) / 2.0 * a2 * gamma_b, "cp": 0.0}[k]


def basal_line_coefficient(v, k, m, kappa_p=None):
    """Lambda_k(m) of Eq. Lbasal, J (the partials of the pyramid: b_b on the base with l_b = 1 and b_pi on the inclined
    edges with l_pi = l_tilde; of the bipyramid: b_e on the equator and b_pi on the six inclined edges, 2 l_tilde)."""
    kappa = v["kappa_p"] if kappa_p is None else kappa_p
    K, lam = v["line_energy_prefactor"], v[f"lambda_{k}"]
    L = lam * math.sqrt(m)
    if k == "sfp":
        return kappa * 3.0 * lam / (4.0 * math.pi) * (K * v["b_b"] ** 2 * math.log(L / v["b_b"]) + v["l_tilde"] * K * v["b_pi"] ** 2 * math.log(L / v["b_pi"]))
    if k == "sfbp":
        return kappa * 3.0 * lam / (4.0 * math.pi) * (K * v["b_e"] ** 2 * math.log(L / v["b_e"]) + 2.0 * v["l_tilde"] * K * v["b_pi"] ** 2 * math.log(L / v["b_pi"]))
    b = v[f"burgers_{k}"]
    return K * b ** 2 * lam / 2.0 * math.log(8.0 * L / (E2 * b))


def basal_formation_energy_ev(v, k, m, kappa_p=None):
    """E_k(m) = f_k m + sqrt(m) Lambda_k(m) (Eq. Ebasal), eV."""
    return (basal_fault_energy(v, k) * m + math.sqrt(m) * basal_line_coefficient(v, k, m, kappa_p)) / EV


def basal_self_energy_slope_ev(v, k, m):
    """dE_k/dm, eV: Eq. S-eps-chain for the pyramid and bipyramid, Eq. eps-loop for the loops."""
    K, lam = v["line_energy_prefactor"], v[f"lambda_{k}"]
    L = lam * math.sqrt(m)
    f = basal_fault_energy(v, k)
    if k == "sfp":
        line = v["kappa_p"] * 3.0 * lam / (8.0 * math.pi * math.sqrt(m)) * (K * v["b_b"] ** 2 * (1.0 + math.log(L / v["b_b"]))
                                                                             + v["l_tilde"] * K * v["b_pi"] ** 2 * (1.0 + math.log(L / v["b_pi"])))
    elif k == "sfbp":
        line = v["kappa_p"] * 3.0 * lam / (8.0 * math.pi * math.sqrt(m)) * (K * v["b_e"] ** 2 * (1.0 + math.log(L / v["b_e"]))
                                                                             + 2.0 * v["l_tilde"] * K * v["b_pi"] ** 2 * (1.0 + math.log(L / v["b_pi"])))
    else:
        b = v[f"burgers_{k}"]
        line = K * b ** 2 * lam / (4.0 * math.sqrt(m)) * (1.0 + math.log(8.0 * L / (E2 * b)))
    return (f + line) / EV


def basal_binding_energy_ev(v, k, m):
    """E^b_k(m) = E^f_v - dE_k/dm (Eq. S-Eb), eV."""
    return v["e_f_v"] - basal_self_energy_slope_ev(v, k, m)


def transition_energy_ev(v, t, m, kappa_p=None):
    """Eq. dEbasal, eV: col = E_cf - E_sfp, bcol = E_cp - E_sfbp, coal = E_cp(2m) - 2 E_cf(m)."""
    E = lambda k, x: basal_formation_energy_ev(v, k, x, kappa_p)   # noqa: E731
    if t == "col":
        return E("cf", m) - E("sfp", m)
    if t == "bcol":
        return E("cp", m) - E("sfbp", m)
    return E("cp", 2.0 * m) - 2.0 * E("cf", m)


def arrhenius(v, q_ev, temperature_k):
    """exp[(Q / k_B)(1/T - 1/T_ref)] of eq:eps-T and eq:rhoN0-T."""
    return math.exp(q_ev / KB * (1.0 / temperature_k - 1.0 / v["reference_temperature"]))


def cascade_partition_at(v, k, temperature_k):
    """epsilon_k(T) of eq:eps-T for family k: its partition at T_ref times min{epsilon_h(T_ref) exp(...), epsilon^max_h}
    / epsilon_h(T_ref), h the habit (a: the six prismatic families, c: the pyramid and the bipyramid)."""
    h = "a" if HABIT[k] == "prismatic" else "c"
    reference = v[f"partition_reference_{h}"]
    if not reference > 0.0:
        return v[f"cascade_partition_{k}"]
    at_t = min(reference * arrhenius(v, v[f"activation_energy_{h}"], temperature_k), v[f"partition_maximum_{h}"])
    return v[f"cascade_partition_{k}"] * at_t / reference


def material_cascade_partition_at(v, k, cond):
    """eq:cascade-fraction-specimen: epsilon_k(T) of a prismatic family for the material the conditions name, its
    share of eps_a^g(T) = min{eps_a,g exp[(Q_a,g / k_B)(1/T - 1/T_ref)], eps^max_a} in the ratio of eq:eps-T
    (eps_a,g and Q_a,g the shared values where not given); eq:eps-T for the basal chain and where neither is given."""
    T = cond["temperature_k"]
    given = ("prismatic_cascade_partition" in cond) or ("prismatic_cascade_activation_energy_ev" in cond)
    if HABIT[k] != "prismatic" or not given:
        return cascade_partition_at(v, k, T)
    reference = v["partition_reference_a"]
    eps_g = cond.get("prismatic_cascade_partition", reference)
    q_g = cond.get("prismatic_cascade_activation_energy_ev", v["activation_energy_a"])
    at_t = min(eps_g * arrhenius(v, q_g, T), v["partition_maximum_a"])
    return v[f"cascade_partition_{k}"] * at_t / reference


def nucleation_size(v, k, cond):
    """m^nuc_k: m^nuc_a,g of eq:nucleus-size-material for the six prismatic families where the conditions give it,
    m^nuc_a or m^nuc_c of eq:nuc otherwise."""
    if HABIT[k] == "prismatic":
        return cond.get("prismatic_nucleus_size", v["m_nuc_a"])
    return v["m_nuc_c"]


def smooth_step(z):
    """h of eq:smooth-activation: F(z) / (F(z) + F(1 - z)), F(z) = exp(-1/z) for z > 0 and 0 otherwise."""
    F = lambda x: math.exp(-1.0 / x) if x > 0.0 else 0.0    # noqa: E731
    a, b = F(z), F(1.0 - z)
    return a / (a + b) if a + b > 0.0 else 0.0


FREE_FRACTION_WIDTH = 1e-2      # w_f of eq:shadow-free-fraction (chosen)


def free_fraction(v, F):
    """eq:shadow-free-fraction: f = z h(z / w_f), z = 1 - V N, V = k_sh (4/3) pi R^3 Delta^{3/8}; 1 for an empty family
    (and for k_sh = 0)."""
    if F["n"] <= 0.0 or v["k_shadow"] <= 0.0:
        return 1.0
    volume = v["k_shadow"] * 4.0 / 3.0 * math.pi * F["R"] ** 3 * F["delta"] ** 0.375
    z = 1.0 - volume * F["N"]
    return z * smooth_step(z / FREE_FRACTION_WIDTH)


def avrami_factor(v, F):
    """S_k of eq:nuc-shadow, exp(-k_sh (4/3) pi R^3 N), 1 for an empty family."""
    if F["n"] <= 0.0 or v["k_shadow"] <= 0.0:
        return 1.0
    return math.exp(-v["k_shadow"] * 4.0 / 3.0 * math.pi * F["R"] ** 3 * F["N"])


def grown_in_density(v, temperature_k):
    """rho_N^0(T) of eq:rhoN0-T."""
    return v["rho_n_0"] * arrhenius(v, v["activation_energy_rho_n"], temperature_k)


def collapse_gate_by_brent(v, t, kappa_p=None, bracket=(2.0, 1e6)):
    """The gate m*_t as the largest zero of Delta E_t(m) on the vacancy ladder (Brent's method on a sign change found
    by a logarithmic scan), the floor of the ladder, M_v + 1 = 2 (eq:bin-def), when Delta E_t < 0 over the whole ladder
    (downhill at every size; eq:mstar since amendment 4). A method independent of the C++'s golden-section bracketing
    and bisection."""
    grid = np.logspace(math.log10(bracket[0]), math.log10(bracket[1]), 4000)
    d = np.array([transition_energy_ev(v, t, m, kappa_p) for m in grid])
    if np.all(d < 0.0):
        return float(bracket[0])
    crossings = np.where((d[:-1] > 0.0) & (d[1:] <= 0.0))[0]
    if len(crossings) == 0:
        return math.inf
    i = crossings[-1]
    return brentq(lambda m: transition_energy_ev(v, t, m, kappa_p), grid[i], grid[i + 1], xtol=1e-12, rtol=1e-14)


def lower_bounds(v) -> dict:
    """m^min_k of Eq. bin-def with the gates of Eq. mstar: M_i + 1, M_v + 1, m*_col, min(m*_bcol, 2 m*_col)."""
    m_col, m_bcol = collapse_gate_by_brent(v, "col"), collapse_gate_by_brent(v, "bcol")
    out = {k: (v["m_min_interstitial"] if FAMILY_CHARACTER[k] == "i" else v["m_min_vacancy"]) for k in FAMILIES}
    out["cf"] = m_col
    out["cp"] = min(m_bcol, 2.0 * m_col)
    return out


MINIMUM_STABLE_RADIUS = 1e-9    # R_min, m: the minimum stable radius of sec:A-emission (amendment 2026-11-03)
MINIMUM_LOOP_SIZE = 2.0         # m_rem of Eq. gate-removal-vacancy-loops (amendment 2026-11-03 (2))
VACANCY_LOOPS = ("a1v", "a2v", "a3v", "cf", "cp")   # the families it acts on


def minimum_stable_size(v, k):
    """m_dis,k of Eq. mdis (amendment 2026-11-03): the content of the basal platelet of radius R_min = 1 nm that the
    pyramid (one layer, the faulted loop's lambda_cf) or the bipyramid (two layers, the perfect loop's lambda_cp)
    holds."""
    platelet = {"sfp": "cf", "sfbp": "cp"}[k]
    return (MINIMUM_STABLE_RADIUS / v[f"lambda_{platelet}"]) ** 2


def collapse_rate(v, m, gate, temperature_k):
    """nu_t(m) of Eq. nu-col, 1/s: the prefactor nu_D 3 h / (s_tilde b_pi), the barrier 2 H_k - 2 sqrt(mu b_pi^2 h^3
    Delta g / 8 pi) with Delta g = gamma_pi (1 - sqrt(m*/m)) (Eq. dg), switched on above the gate."""
    if m <= gate:
        return 0.0
    dg = v["gamma_pi"] * (1.0 - math.sqrt(gate / m))
    barrier = v["kink_pair_energy"] - 2.0 * math.sqrt(v["shear_modulus"] * v["b_pi"] ** 2 * v["ledge_height"] ** 3 * dg / (8.0 * math.pi)) / EV
    return v["debye_frequency"] * 3.0 * v["ledge_height"] / (v["s_tilde"] * v["b_pi"]) * math.exp(-barrier / (KB * temperature_k))


def collapse_rate_at_gate(v, temperature_k):
    """The constant of Eq. basal-chain: nu_t at the gate (barrier 2 H_k)."""
    return v["debye_frequency"] * 3.0 * v["ledge_height"] / (v["s_tilde"] * v["b_pi"]) * math.exp(-v["kink_pair_energy"] / (KB * temperature_k))


def single_cluster_emission_rate(v, k, m, z_kv, d_v, kt):
    """alpha_k(m) = sigma_k(m) Z_{k,v} Dbar^v exp(-E^b_k(m) / k_B T) (Eq. emission), 1/s."""
    return single_cluster_strength(v, k, m) * z_kv * d_v * math.exp(-basal_binding_energy_ev(v, k, m) / kt)


def gauss_hermite_average(g, mu, s2, nodes=GAUSS_HERMITE_NODES):
    """<g(n)> over the log-normal (mu, s): (1 / sqrt pi) sum_i w_i g(exp(mu + sqrt2 s x_i)) (Eq. S-em-moments)."""
    x, w = hermgauss(nodes)
    s = math.sqrt(s2)
    return sum(wi * g(math.exp(mu + math.sqrt(2.0) * s * xi)) for xi, wi in zip(x, w)) / math.sqrt(math.pi)


def basal_family_emission(v, k, mu, s2, z_kv, d_v, kt, nodes=GAUSS_HERMITE_NODES) -> dict:
    """<alpha_k>, <n alpha_k> and the effective equilibrium concentration <alpha_k> / (Delta^{-1/8} sigma_k(m_bar) Z D)
    of a pyramid or bipyramid family (Eqs. emission, S-em-moments)."""
    alpha = lambda n: single_cluster_emission_rate(v, k, n, z_kv, d_v, kt)   # noqa: E731
    mean = gauss_hermite_average(alpha, mu, s2, nodes)
    weighted = gauss_hermite_average(lambda n: n * alpha(n), mu, s2, nodes)
    mbar, delta = math.exp(mu + 0.5 * s2), math.exp(s2)
    return {"mean_rate": mean, "size_weighted_rate": weighted,
            "equilibrium_vacancy": mean / (delta ** -0.125 * single_cluster_strength(v, k, mbar) * z_kv * d_v)}


# ── transport: Eqs. Emsplit, pm, Deff, Dtensor, Dten ───────────────────────────────────────────────────────────────
def diffusion_tensor(d0, e_eff, split, temperature_k, rotation=None):
    """D = D_0 diag(e^{-E_22/kT}, e^{-E_22/kT}, e^{-E_33/kT}) with E_22 = E_eff - Delta E / 3, E_33 = E_eff + 2 Delta E / 3,
    rotated by R: R D R^T."""
    kt = KB * temperature_k
    d = np.diag([d0 * math.exp(-(e_eff - split / 3.0) / kt)] * 2 + [d0 * math.exp(-(e_eff + 2.0 * split / 3.0) / kt)])
    R = np.eye(3) if rotation is None else np.asarray(rotation, float)
    return R @ d @ R.T


# ── the closure, from Eqs. lognormal, frac-moments, gate, lognormal-shape ────────────────────────────────────────────
def log_normal(n, c, q):
    """(m_bar, Delta, mu, s^2) of Eq. lognormal."""
    mbar = c / n
    delta = q * n / c ** 2
    s2 = math.log(delta)
    return mbar, delta, math.log(mbar) - 0.5 * s2, s2


def gate_above(mu, s2, threshold, j):
    """Theta^(j)(m_theta) of Eq. gate."""
    return 0.5 * math.erfc((math.log(threshold) - mu - j * s2) / math.sqrt(2.0 * s2))


def gate_below(mu, s2, threshold, j):
    """1 - Theta^(j)(m_theta) of Eq. gate-removal, as erfc(-z) / 2 so that a small fraction below keeps its digits."""
    return 0.5 * math.erfc(-(math.log(threshold) - mu - j * s2) / math.sqrt(2.0 * s2))


def density(mu, s2, size):
    """phi(n) of Eq. lognormal-shape."""
    return math.exp(-(math.log(size) - mu) ** 2 / (2.0 * s2)) / (size * math.sqrt(2.0 * math.pi * s2))


# ── the kernels, from the manuscript ────────────────────────────────────────────────────────────────────────────────
def orientation_factor(habit, p):
    """A_a(p) = (p + p^-2) / 2, A_c(p) = p (Eq. Zsk)."""
    return 0.5 * (p + p ** -2) if habit == "prismatic" else p


def mobile_quantities(v: dict, cond: dict) -> dict:
    """Dbar^m (Eq. Deff), p^m (Eq. pm), r^m and beta^{m,m'} (Eq. rates), alpha^+_j (Eq. dissoc), c^v_th (Eq. bc)."""
    kt = KB * cond["temperature_k"]
    omega, a = v["omega"], v["lattice_a"]
    D = {s: v["d0"] * math.exp(-v[f"migration_energy_{s}"] / kt) for s in SPECIES}
    p = {s: math.exp(-v[f"migration_split_{s}"] / (6.0 * kt)) for s in SPECIES}
    r = {s: (3.0 * omega / (4.0 * math.pi)) ** (1.0 / 3.0) if abs(SIGNED_CONTENT[s]) == 1
         else math.sqrt(abs(SIGNED_CONTENT[s]) * omega / (math.pi * a)) for s in SPECIES}

    def beta(a_mm, s1, s2):
        return 4.0 * math.pi * a_mm / omega * (D[s1] + D[s2]) * (r[s1] + r[s2])

    betas = {("v", "i"): beta(v["a_v_i"], "v", "i"), ("v", "2i"): beta(v["a_v_2i"], "v", "2i"),
             ("v", "3i"): beta(v["a_v_3i"], "v", "3i"), ("i", "i"): beta(v["a_i_i"], "i", "i"),
             ("i", "2i"): beta(v["a_i_2i"], "i", "2i"), ("i", "3i"): beta(v["a_i_3i"], "i", "3i"),
             ("2i", "2i"): beta(v["a_2i_2i"], "2i", "2i"), ("2i", "3i"): beta(v["a_2i_3i"], "2i", "3i")}
    alpha = {"2i": 8.0 * math.pi * v["a_i_i"] / omega * r["i"] * D["i"] * math.exp(-v["e_b_2i"] / kt),
             "3i": 8.0 * math.pi * v["a_i_2i"] / omega * r["i"] * D["i"] * math.exp(-v["e_b_3i"] / kt)}
    return {"kt": kt, "D": D, "p": p, "r": r, "beta": betas, "alpha": alpha, "c_th": math.exp(-v["e_f_v"] / kt),
            "network_factor": {s: (1.0 if s == "v" else v["z_n"]) * orientation_factor("prismatic", p[s]) for s in SPECIES}}


def capture_efficiency(v, k, s, p):
    """Z_{k,m} = Z^0_m A_h(p^m) X (Eq. Zsk, chi): X = sqrt(chi) for a species of the family's character; for the six
    prismatic families eq:nature-bias, X_iI = sqrt(chi) beta_IV on an interstitial loop and X_vV = sqrt(chi) / beta_IV
    on a vacancy loop (beta_IV = 1, or absent, is eq:chi)."""
    z0 = v["z0_v"] if s == "v" else v["z0_i"]
    x = math.sqrt(v["chi"]) if CHARACTER[s] == FAMILY_CHARACTER[k] else 1.0
    beta = v.get("nature_asymmetry", 1.0)
    if HABIT[k] == "prismatic" and CHARACTER[s] == FAMILY_CHARACTER[k]:
        x = x * beta if FAMILY_CHARACTER[k] == "i" else x / beta
    return z0 * orientation_factor(HABIT[k], p[s]) * x


def single_cluster_strength(v, k, m):
    """sigma_k(m): 2 pi lambda sqrt(m) / Omega for a loop, 4 pi C lambda sqrt(m) / Omega for the pyramid and bipyramid
    (Eqs. emission, S-Jmin, sinkdensity)."""
    lam = v[f"lambda_{k}"]
    if k in LOOPS:
        return 2.0 * math.pi * lam * math.sqrt(m) / v["omega"]
    c = v["c_sfp"] if k == "sfp" else v["c_sfbp"]
    return 4.0 * math.pi * c * lam * math.sqrt(m) / v["omega"]


def self_energy_slope(v, k, mbar):
    """epsilon_k of Eq. eps-loop at R_k = lambda_k sqrt(m_bar) for a loop (gamma_k Omega / (b.n)_k + the line term);
    for the pyramid and bipyramid Eq. S-eps-chain at the mean size (the family-level emission is the Gauss-Hermite
    average, basal_family_emission)."""
    if k not in LOOPS:
        return basal_self_energy_slope_ev(v, k, mbar)
    lam, b = v[f"lambda_{k}"], v[f"burgers_{k}"]
    R = lam * math.sqrt(mbar)
    fault = v[f"fault_energy_{k}"] * v["omega"] / v[f"edge_component_{k}"]
    line = v["line_energy_prefactor"] * b ** 2 * lam ** 2 / (4.0 * R) * (1.0 + math.log(8.0 * R / (E2 * b)))
    return (fault + line) / EV


def family_quantities(v, k, state, M, cond, options):
    """Everything of one family the edges read, from the manuscript's equations."""
    n, c, q = (state[idx(f"{m}_{k}")] for m in ("n", "c", "q"))
    mbar, delta, mu, s2 = log_normal(n, c, q)
    lam = v[f"lambda_{k}"]
    R = lam * math.sqrt(mbar)
    N = n / v["omega"]
    S = delta ** -0.125 * single_cluster_strength(v, k, mbar) * n                      # Eq. sinkdensity
    Z = {s: capture_efficiency(v, k, s, M["p"]) for s in SPECIES}
    emission_on = options.get("thermal_emission", "on") == "on"
    gauss_hermite = k not in LOOPS and options.get("binding_energy", {}).get(k, {}).get("kind", "basal_gauss_hermite") == "basal_gauss_hermite"
    if gauss_hermite and emission_on:
        # the pyramid and bipyramid: Eqs. emission and S-em-moments averaged by Gauss-Hermite quadrature
        e = basal_family_emission(v, k, mu, s2, Z["v"], M["D"]["v"], M["kt"], options.get("gauss_hermite_nodes", GAUSS_HERMITE_NODES))
        c_eq, emission, emission_size = e["equilibrium_vacancy"], n * e["mean_rate"], e["size_weighted_rate"] / e["mean_rate"]
    else:
        slope = options.get("binding_energy", {}).get(k, {}).get("self_energy_slope_ev", None) if options.get("binding_energy", {}).get(k, {}).get("kind") == "constant_slope" else None
        c_eq = math.exp(-(v["e_f_v"] + FAMILY_POLARITY[k] * (self_energy_slope(v, k, mbar) if slope is None else slope)) / M["kt"]) if emission_on else 0.0
        emission, emission_size = S * Z["v"] * M["D"]["v"] * c_eq, mbar * math.sqrt(delta)
    net = gross = traffic = 0.0
    for s in SPECIES:                                                               # Eq. S-sigmas, vabs
        size = abs(SIGNED_CONTENT[s])
        sign = +1 if CHARACTER[s] == FAMILY_CHARACTER[k] else -1
        emitted = c_eq if s == "v" else 0.0
        zd = Z[s] * M["D"][s]
        net += sign * size * zd * (state[idx(f"c_{s}")] - emitted)
        gross += size ** 2 * zd * (state[idx(f"c_{s}")] + emitted)
        traffic += size * zd * (state[idx(f"c_{s}")] + emitted)
    out = {"n": n, "c": c, "q": q, "mbar": mbar, "delta": delta, "mu": mu, "s2": s2, "R": R, "N": N, "S": S, "Z": Z,
           "c_eq": c_eq, "net": net, "gross": gross, "drift": mbar * math.sqrt(delta), "emission": emission,
           "emission_size": emission_size}
    if k in LOOPS:
        rho = state[idx("rho_N")]
        v_ex = delta ** -0.125 / v[f"edge_component_{k}"] * traffic                      # Eq. vabs
        R_ll = min(R, N ** (-1.0 / 3.0))
        # Eq. avrami, 1 - e^{-x} written as -expm1(-x) so that the dilute limit keeps its digits
        phi_ll = -math.expm1(-v["kappa_ll"] * 4.0 / 3.0 * math.pi * R_ll ** 3 * N)
        nu_ll = v[f"c_ll_{k}"] * v_ex * N ** (1.0 / 3.0)
        R_ln = min(R, rho ** -0.5)
        phi_ln = -math.expm1(-v["kappa_ln"] * math.pi * R_ln ** 2 * rho)
        nu_ln = v[f"c_ln_{k}"] * v_ex * math.sqrt(rho)
        x = v["kappa_ln"] * math.pi * R ** 2 * rho
        p_ln = x / math.expm1(x) if R < rho ** -0.5 else 0.0                               # Eq. coal, S-pLN
        out.update({"v_ex": v_ex, "R_ll": R_ll, "A": nu_ll * phi_ll, "B": nu_ln * phi_ln, "p_ln": p_ln})
    return out


def reference_contributions(state, values: dict, cond: dict, options: dict) -> dict[str, np.ndarray]:
    """The contribution of each process class to dc/dt (a 43-vector per label), written edge by edge from Table
    tab:reduced-walk and the explicit equations A-cv to A-c3i and S-ode-*."""
    v = values
    state = np.asarray(state, float)
    M = mobile_quantities(v, cond)
    G, kt = cond["displacement_rate_dpa_s"], M["kt"]
    cm = {s: state[idx(f"c_{s}")] for s in SPECIES}
    rho = state[idx("rho_N")]
    fam = {k: family_quantities(v, k, state, M, cond, options) for k in FAMILIES}
    out = {p: np.zeros(layout.STATE_SIZE) for p in PROCESSES}

    def add(p, entry, amount):
        out[p][idx(entry)] += amount

    # P1 (Eq. rates; A-cv to A-c3i): v + i -> 0, v + 2i -> i, v + 3i -> 2i; both recombination accumulators advance.
    for partner, survivor in (("i", None), ("2i", "i"), ("3i", "2i")):
        r = M["beta"][("v", partner)] * cm["v"] * cm[partner]
        add("P1", "c_v", -r)
        add("P1", f"c_{partner}", -r)
        if survivor:
            add("P1", f"c_{survivor}", r)
        add("P1", "recombination_v", r)
        add("P1", "recombination_i", r)
    # P2: i + i at 1/2 beta (c^i)^2, two removed; i + 2i.
    r = 0.5 * M["beta"][("i", "i")] * cm["i"] ** 2
    add("P2", "c_i", -2.0 * r)
    add("P2", "c_2i", r)
    r = M["beta"][("i", "2i")] * cm["i"] * cm["2i"]
    add("P2", "c_i", -r)
    add("P2", "c_2i", -r)
    add("P2", "c_3i", r)
    # P3 (Eq. dissoc).
    r = M["alpha"]["2i"] * cm["2i"]
    add("P3", "c_2i", -r)
    add("P3", "c_i", 2.0 * r)
    r = M["alpha"]["3i"] * cm["3i"]
    add("P3", "c_3i", -r)
    add("P3", "c_i", r)
    add("P3", "c_2i", r)
    # P4: G epsilon f_m (Eq. master-c).
    for s in SPECIES:
        r = G * v["epsilon"] * v[f"cascade_share_{s}"]
        add("P4", f"c_{s}", r)
        add("P4", f"production_{CHARACTER[s]}", abs(SIGNED_CONTENT[s]) * r)
    # P5 (Eq. nuc), and with trap sites eq:trap-nucleation: the interstitial prismatic families nucleate at the pinned
    # fraction P_t of eq:trap-gate, and the content of the cascade clusters no site pins joins the monomer i (it is
    # produced all the same, so the production accumulator is that of Eq. nuc).
    pinned = trap_gate(state, v, cond, options, M=M, fam=fam)["pinned_fraction"] if trap_nucleation_on(options) else None
    # The material's prismatic route (eq:cascade-fraction-specimen, eq:nucleus-size-material) where the conditions give
    # it; the shadow of the family's own loops: the Avrami factor of eq:nuc-shadow on all three rows (content_removed,
    # the default), or the free fraction of eq:shadow-free-fraction on the number with the shadowed clusters joining the
    # family's loops (content_kept, eq:nuc-shadow-kept), each joining a loop drawn with equal probability among the
    # family's loops (the equal share per loop: the rise of n^2 is 2 m^nuc m_bar + (m^nuc)^2, exact, no closure).
    kept = options.get("cascade_shadow", "content_removed") == "content_kept"
    for k in CASCADE_FED:
        m_nuc = nucleation_size(v, k, cond)
        r = G * material_cascade_partition_at(v, k, cond) / m_nuc
        F = fam[k]
        if pinned is not None and k in TRAP_FAMILIES:
            add("P5", "c_i", (1.0 - pinned) * r * m_nuc)
            add("P5", "production_i", (1.0 - pinned) * r * m_nuc)
            r = pinned * r
        if kept:
            f = free_fraction(v, F)
            joined = (1.0 - f) * r
            add("P5", f"c_{k}", joined * m_nuc)
            if F["n"] > 0.0:
                add("P5", f"q_{k}", joined * (2.0 * m_nuc * F["mbar"] + m_nuc ** 2))
            add("P5", f"production_{FAMILY_CHARACTER[k]}", joined * m_nuc)
            r = f * r
        else:
            r = avrami_factor(v, F) * r
        add("P5", f"n_{k}", r)
        add("P5", f"c_{k}", r * m_nuc)
        add("P5", f"q_{k}", r * m_nuc ** 2)
        add("P5", f"production_{FAMILY_CHARACTER[k]}", r * m_nuc)
    # P6 (Eqs. Rnuc, homnuc): R_{1,3}, R_{2,2}, R_{2,3} with the share w_k.
    R13 = M["beta"][("i", "3i")] * cm["i"] * cm["3i"]
    R22 = 0.5 * M["beta"][("2i", "2i")] * cm["2i"] ** 2
    R23 = M["beta"][("2i", "3i")] * cm["2i"] * cm["3i"]
    for k in ("a1", "a2", "a3"):
        w = v[f"homogeneous_share_{k}"]
        add("P6", f"n_{k}", w * (R13 + R22 + R23))
        add("P6", f"c_{k}", w * (4 * R13 + 4 * R22 + 5 * R23))
        add("P6", f"q_{k}", w * (16 * R13 + 16 * R22 + 25 * R23))
        add("P6", "c_i", -w * R13)
        add("P6", "c_3i", -w * (R13 + R23))
        add("P6", "c_2i", -w * (2 * R22 + R23))
    # P7 (Eq. growth, q-FP; Table tab:reduced-walk): S_k Z_{k,m} Dbar^m c^m per species, one cluster captured.
    for k in FAMILIES:
        F = fam[k]
        for s in SPECIES:
            r = F["S"] * F["Z"][s] * M["D"][s] * cm[s]
            size = abs(SIGNED_CONTENT[s])
            sign = +1 if CHARACTER[s] == FAMILY_CHARACTER[k] else -1
            add("P7", f"c_{s}", -r)
            add("P7", f"c_{k}", sign * size * r)
            add("P7", f"q_{k}", (2.0 * sign * size * F["drift"] + size ** 2) * r)
            if sign < 0:
                add("P7", "recombination_v", size * r)
                add("P7", "recombination_i", size * r)
    # P8 (Eqs. ceq, SvL): S_k Z_{k,v} Dbar^v c^{v,eq}_k emitting at the drift size for the loops; for the pyramid and
    # bipyramid the Gauss-Hermite averages n_k <alpha_k> and n_k <(2n - 1) alpha_k> of Eq. S-em-moments.
    for k in FAMILIES:
        F = fam[k]
        r = F["emission"]
        chi_k = FAMILY_POLARITY[k]
        add("P8", f"c_{k}", chi_k * r)
        add("P8", f"q_{k}", (2.0 * chi_k * F["emission_size"] + 1.0) * r)
        add("P8", "c_v", r)
        if chi_k > 0:
            add("P8", "recombination_v", -r)
            add("P8", "recombination_i", -r)
    # omega_c (Eq. omega-c) from the faulted loops.
    omega_c = min(1.0, v["lattice_c"] / (2.0 * fam["cf"]["R_ll"])) / 6.0
    basal_on = options.get("basal_chain", "on") == "on"
    # P9 (Eqs. avrami, coal, S-LL): A_k n_k; the faulted loops keep 1 - omega_c of their merges.
    for k in LOOPS:
        F = fam[k]
        r = F["A"] * F["n"] * ((1.0 - omega_c) if k == "cf" else 1.0)
        add("P9", f"n_{k}", -r)
        add("P9", f"q_{k}", r * F["delta"] * F["mbar"] ** 2)
    # P10 (Eqs. coal, S-LN, rhoN, S-perim) and the recovery.
    for k in LOOPS:
        F = fam[k]
        r = F["B"] * F["n"]
        content = F["mbar"] * F["delta"] ** F["p_ln"]
        add("P10", f"n_{k}", -r)
        add("P10", f"c_{k}", -r * content)
        add("P10", f"q_{k}", -r * F["delta"] * F["mbar"] ** 2 * F["delta"] ** (2 * F["p_ln"]))
        add("P10", "rho_N", r * v["c_rho_n"] * 2.0 * math.pi * F["R"] * F["delta"] ** (0.5 * F["p_ln"] - 0.125) / v["omega"])
        add("P10", f"sink_{FAMILY_CHARACTER[k]}", r * content)
    add("P10", "rho_N", -v["k_rec_rho_n"] * (rho - grown_in_density(v, cond["temperature_k"])))
    exchange_speed = sum(abs(SIGNED_CONTENT[s]) * M["network_factor"][s] * M["D"][s]
                         * (cm[s] + (M["c_th"] if s == "v" else 0.0)) for s in SPECIES) / v["lattice_a"]
    add("P10", "rho_N", -v["y_rho_n"] * rho ** 2 * exchange_speed)
    # P11 (Eqs. KL, SvL): the network.
    for s in SPECIES:
        r = M["network_factor"][s] * rho * M["D"][s] * cm[s]
        add("P11", f"c_{s}", -r)
        add("P11", f"sink_{CHARACTER[s]}", abs(SIGNED_CONTENT[s]) * r)
    if options.get("thermal_emission", "on") == "on":
        r = M["network_factor"]["v"] * rho * M["D"]["v"] * M["c_th"]
        add("P11", "c_v", r)
        add("P11", "sink_v", -r)
    # P12 (Eqs. basal-chain, coal-cp): the gates of Eq. mstar (by Brent's method here), the rate of Eq. nu-col at the gate.
    if basal_on:
        bounds = lower_bounds(v)
        nu = collapse_rate_at_gate(v, cond["temperature_k"])
        for donor, receiver, gate in (("sfp", "cf", bounds["cf"]), ("sfbp", "cp", collapse_gate_by_brent(v, "bcol"))):
            F = fam[donor]
            for j, moment in enumerate(("n", "c", "q")):
                gamma = nu * gate_above(F["mu"], F["s2"], gate, j) * F[moment]
                add("P12", f"{moment}_{donor}", -gamma)
                add("P12", f"{moment}_{receiver}", gamma)
        F = fam["cf"]
        r = omega_c * F["A"] * F["n"]
        add("P12", "n_cf", -2.0 * r)
        add("P12", "c_cf", -2.0 * F["mbar"] * r)
        add("P12", "q_cf", -2.0 * F["q"] / F["n"] * r)
        add("P12", "n_cp", r)
        add("P12", "c_cp", 2.0 * F["mbar"] * r)
        add("P12", "q_cp", (2.0 * F["q"] / F["n"] + 2.0 * F["mbar"] ** 2) * r)
    # P13 (sec:surrogate): Dbar^m k^2_gb c^m and the faces' emission.
    if options.get("grain_boundary_sink", "off") == "on":
        k2 = cond["grain_boundary_sink_strength_m2"]
        for s in SPECIES:
            r = M["D"][s] * k2 * cm[s]
            add("P13", f"c_{s}", -r)
            add("P13", f"sink_{CHARACTER[s]}", abs(SIGNED_CONTENT[s]) * r)
        if options.get("thermal_emission", "on") == "on":
            r = M["D"]["v"] * k2 * M["c_th"]
            add("P13", "c_v", r)
            add("P13", "sink_v", -r)
    # P14 (Eq. gate-removal): nu_gb = v_ex,k / R_k, gated at m_gb = (d / lambda_k)^2.
    if options.get("boundary_loop_removal", "off") == "on":
        for k in LOOPS:
            F = fam[k]
            nu_gb = F["v_ex"] / F["R"]
            m_gb = (cond["boundary_distance_m"] / v[f"lambda_{k}"]) ** 2
            for j, moment in enumerate(("n", "c", "q")):
                add("P14", f"{moment}_{k}", -nu_gb * gate_above(F["mu"], F["s2"], m_gb, j) * F[moment])
            add("P14", f"boundary_loops_{FAMILY_CHARACTER[k]}", nu_gb * gate_above(F["mu"], F["s2"], m_gb, 1) * F["c"])
    # P15 (Eq. gate-removal): nu_van [1 - Theta^(j)(m_van)].
    for k in LOOPS:
        F = fam[k]
        for j, moment in enumerate(("n", "c", "q")):
            add("P15", f"{moment}_{k}", -v["nu_van"] * gate_below(F["mu"], F["s2"], v["m_van"], j) * F[moment])
        monomer = "c_v" if FAMILY_CHARACTER[k] == "v" else "c_i"
        add("P15", monomer, v["nu_van"] * gate_below(F["mu"], F["s2"], v["m_van"], 1) * F["c"])
    # P15 on the pyramid and the bipyramid (amendment 2026-11-03, Eqs. gate-dissolution-basal and mdis): the fraction
    # below m_dis,k = (R_min / lambda_k')^2 (k' the loop the family collapses onto) leaves at the net shrinkage rate of a
    # cluster of that size, max[0, -sigma_k(m_dis,k) Sigma^net_k], its content back to v_1.
    for k in ("sfp", "sfbp"):
        F = fam[k]
        m_dis = minimum_stable_size(v, k)
        nu_dis = max(0.0, -single_cluster_strength(v, k, m_dis) * F["net"])
        for j, moment in enumerate(("n", "c", "q")):
            add("P15", f"{moment}_{k}", -nu_dis * gate_below(F["mu"], F["s2"], m_dis, j) * F[moment])
        add("P15", "c_v", nu_dis * gate_below(F["mu"], F["s2"], m_dis, 1) * F["c"])
    # P15's removal of the vacancy loops below m_rem = 2 (amendment 2026-11-03 (2), Eq. gate-removal-vacancy-loops): a
    # loop of one or two vacancies is not a loop; the fraction 1 - Theta^(j)(m_rem) of each moment leaves at the excess
    # max[0, nu_rem,k - nu_van] of nu_rem,k = max[0, -sigma_k(m_rem) Sigma^net_k] over P15's nu_van, its content to v_1.
    for k in VACANCY_LOOPS:
        F = fam[k]
        nu_rem = max(0.0, -single_cluster_strength(v, k, MINIMUM_LOOP_SIZE) * F["net"])
        excess = max(0.0, nu_rem - v["nu_van"])
        for j, moment in enumerate(("n", "c", "q")):
            add("P15", f"{moment}_{k}", -excess * gate_below(F["mu"], F["s2"], MINIMUM_LOOP_SIZE, j) * F[moment])
        add("P15", "c_v", excess * gate_below(F["mu"], F["s2"], MINIMUM_LOOP_SIZE, 1) * F["c"])
    # P16: complete dispersal or one smaller loop. Both events return only the lost content to the monomer.
    rate_factor = G * arrhenius(v, v["activation_energy_k_dis"], cond["temperature_k"])
    renucleated, retained = v["renucleated_fraction"], v["retained_content_fraction"]
    for k in LOOPS:
        rate = rate_factor * v[f"k_dis_{k}"]
        dispersed = rate * (1.0 - renucleated)
        knocked = rate * renucleated
        n, c, q = (fam[k][moment] for moment in ("n", "c", "q"))
        lost_content = (dispersed + knocked * (1.0 - retained)) * c
        add("P16", f"n_{k}", -dispersed * n)
        add("P16", f"c_{k}", -lost_content)
        add("P16", f"q_{k}", -(dispersed + knocked * (1.0 - retained ** 2)) * q)
        add("P16", f"c_{FAMILY_CHARACTER[k]}", lost_content)
    # J^min (Eq. S-Jmin): n_k phi_k(m_min) max[0, -sigma_k(m_min) Sigma^net_k], the content back to the monomer.
    m_min_of = lower_bounds(v)
    for k in FAMILIES:
        F = fam[k]
        m_min = m_min_of[k]
        J = F["n"] * density(F["mu"], F["s2"], m_min) * max(0.0, -single_cluster_strength(v, k, m_min) * F["net"])
        add("Jmin", f"n_{k}", -J)
        add("Jmin", f"c_{k}", -m_min * J)
        add("Jmin", f"q_{k}", -m_min ** 2 * J)
        monomer = "c_v" if FAMILY_CHARACTER[k] == "v" else "c_i"
        add("Jmin", monomer, m_min * J)
    return out


def sink_strengths(state, values, cond, options) -> dict[str, float]:
    """k_m^2 = sum_k Z_{k,m} S_k + Z_{N,m} A_N(p^m) rho_N (Eq. KL) per species, and its two parts."""
    M = mobile_quantities(values, cond)
    out = {}
    for s in SPECIES:
        loops = sum(family_quantities(values, k, np.asarray(state, float), M, cond, options)["S"] *
                    capture_efficiency(values, k, s, M["p"]) for k in FAMILIES)
        network = M["network_factor"][s] * state[idx("rho_N")]
        out[s] = {"total": loops + network, "families": loops, "network": network, "D": M["D"][s]}
    return out


# ── trap-site nucleation (manuscript sec:A-trap-nucleation): eq:trap-sites, trap-free, trap-sink, trap-gate ──────────
TRAP_FAMILIES = ("a1", "a2", "a3")       # the interstitial prismatic families: the loops a site pins and holds


def trap_nucleation_on(options: dict) -> bool:
    return options.get("trap_nucleation", "off") == "cascade_pinning"


def trap_gate(state, values, cond, options, M=None, fam=None) -> dict:
    """The gate of the cascade route at a state, from the manuscript's equations: the site fraction x_t = C_t Omega
    (eq:trap-sites), the free sites c^t_0 = max{0, x_t - (n_a1 + n_a2 + n_a3)} (eq:trap-free), the sink strengths
    k_t^2 = 4 pi r_t c^t_0 / Omega and k_c^2 = sum_k Z_{k,3i} S_k + Z_{N,3i} A_N(p^3i) rho_N [+ k^2_gb where the
    surrogate's boundary sink is on] (eq:trap-sink), and P_t = k_t^2 / (k_t^2 + k_c^2), 0 where no site is free
    (eq:trap-gate). Every family is taken to be populated, as in the admissible states of this module."""
    v = values
    state = np.asarray(state, float)
    M = mobile_quantities(v, cond) if M is None else M
    fam = {k: family_quantities(v, k, state, M, cond, options) for k in FAMILIES} if fam is None else fam
    site_fraction = cond.get("trap_site_density_m3", 0.0) * v["omega"]
    taken = sum(state[idx(f"n_{k}")] for k in TRAP_FAMILIES)
    free = max(0.0, site_fraction - taken)
    rho = state[idx("rho_N")]
    competing = sum(fam[k]["Z"]["3i"] * fam[k]["S"] for k in FAMILIES)
    if rho > 0.0:
        competing += M["network_factor"]["3i"] * rho
    if options.get("grain_boundary_sink", "off") == "on":
        competing += cond.get("grain_boundary_sink_strength_m2", 0.0)
    site = 4.0 * math.pi * v["r_trap"] * free / v["omega"]
    pinned = site / (site + competing) if site > 0.0 else 0.0
    return {"site_fraction": site_fraction, "taken_sites": taken, "free_sites": free, "site_sink_strength_m2": site,
            "competing_sink_strength_m2": competing, "pinned_fraction": pinned}


def saturation_dose(n, site_fraction, half_pinning_fraction, partition, nucleation_size):
    """eq:trap-saturation solved for the dose: Phi = (m^nuc_a / epsilon_a) [n - x_c ln(1 - n / x_t)], the dose at which
    the loop concentration n is reached with no loop lost, a constant k_c^2 and x_c = Omega k_c^2 / (4 pi r_t)."""
    return nucleation_size / partition * (n - half_pinning_fraction * math.log1p(-n / site_fraction))


def saturating_density_implicit(dose, site_fraction, half_pinning_fraction, partition, nucleation_size):
    """eq:trap-saturation solved for n at a dose, by Brent's method on (0, x_t): the left side increases from 0 without
    bound as n -> x_t, so the root is the only one."""
    upper = site_fraction * (1.0 - 1e-16)
    if saturation_dose(upper, site_fraction, half_pinning_fraction, partition, nucleation_size) <= dose:
        return upper
    return brentq(lambda n: saturation_dose(n, site_fraction, half_pinning_fraction, partition, nucleation_size) - dose,
                  0.0, upper, xtol=1e-18 * site_fraction, rtol=4.0 * np.finfo(float).eps)


def saturating_density(dose, site_fraction, half_pinning_fraction, partition, nucleation_size, loss_per_dose=0.0):
    """eq:trap-dose and eq:trap-loss, the few-site limit x_t << x_c: n = x_t / (1 + lambda t_0) {1 - exp[-(1 + lambda
    t_0) Phi / Phi_0]} with Phi_0 = m^nuc_a x_c / epsilon_a; ``loss_per_dose`` is lambda / G, so lambda t_0 =
    loss_per_dose Phi_0. Without a loss it is x_t [1 - exp(-Phi / Phi_0)]."""
    dose_0 = nucleation_size * half_pinning_fraction / partition
    factor = 1.0 + loss_per_dose * dose_0
    return site_fraction / factor * -math.expm1(-factor * dose / dose_0)


# ── the random admissible states of B06 ──────────────────────────────────────────────────────────────────────────────
def admissible_state(rng: np.random.Generator, values: dict, width_range=(1.05, 3.0), mobile_range=(1e-16, 1e-8),
                     number_range=(1e-12, 1e-7), size_max=1e4, network_range=(1e12, 1e15)) -> np.ndarray:
    """A random state with positive moments and Delta in ``width_range`` (admissible, and away from the monodisperse
    limit where no difference quotient is a derivative), every family present, mean sizes above the family's lower
    bound, mobile concentrations and the network density log-uniform in their ranges, the ledgers zero."""
    state = np.zeros(layout.STATE_SIZE)
    for s in SPECIES:
        state[idx(f"c_{s}")] = 10 ** rng.uniform(math.log10(mobile_range[0]), math.log10(mobile_range[1]))
    m_min = lower_bounds(values)
    for k in FAMILIES:
        n = 10 ** rng.uniform(math.log10(number_range[0]), math.log10(number_range[1]))
        low = m_min[k] + 1.0
        mbar = 10 ** rng.uniform(math.log10(low), math.log10(size_max))
        delta = rng.uniform(*width_range)
        c = n * mbar
        state[idx(f"n_{k}")], state[idx(f"c_{k}")], state[idx(f"q_{k}")] = n, c, delta * c * c / n
    state[idx("rho_N")] = 10 ** rng.uniform(math.log10(network_range[0]), math.log10(network_range[1]))
    return state


def dissolving_compact_state(rng: np.random.Generator, values: dict, size_range=(0.3, 3.0), width_range=(1.05, 2.0),
                             vacancy_range=(1e-16, 1e-12)) -> np.ndarray:
    """An admissible state (``admissible_state``) in which the pyramid and the bipyramid sit around their minimum stable
    sizes m_dis,k (mean sizes ``size_range`` x m_dis,k, log-uniform) and the vacancy concentration is low enough that
    they shrink (Sigma^net_k < 0), so that the dissolution of Eq. gate-dissolution-basal fires (amendment 2026-11-03)."""
    state = admissible_state(rng, values)
    state[idx("c_v")] = 10 ** rng.uniform(math.log10(vacancy_range[0]), math.log10(vacancy_range[1]))
    for k in ("sfp", "sfbp"):
        n = state[idx(f"n_{k}")]
        mbar = minimum_stable_size(values, k) * 10 ** rng.uniform(math.log10(size_range[0]), math.log10(size_range[1]))
        delta = rng.uniform(*width_range)
        c = n * mbar
        state[idx(f"c_{k}")], state[idx(f"q_{k}")] = c, delta * c * c / n
    return state


def small_vacancy_loop_state(rng: np.random.Generator, values: dict, size_range=(1.2, 8.0), width_range=(1.05, 30.0),
                             vacancy_range=(1e-16, 1e-12), interstitial_range=(3e-10, 3e-8)) -> np.ndarray:
    """An admissible state (``admissible_state``) in which the five vacancy loop families sit near the removal size
    m_rem = 2 (mean sizes in ``size_range``, log-uniform; widths up to 30, so that the fraction below m_rem is anywhere
    between its tail and most of the family), the vacancy concentration low and the interstitial one high enough that
    they shrink (Sigma^net_k < 0) faster than the trial nu_van, so that the removal of Eq. gate-removal-vacancy-loops
    fires on all five (amendment 2026-11-03 (2)). The interstitial range was 1e-11 to 1e-9 at the trial E^m_i,eff of
    0.55 eV; amendment 4 moved the trial value to 0.7 eV, which slows the interstitial by exp(0.15 eV / k_B T), a factor
    of about 21 at 573 K, and the removal then fired on all five in 294 of B12's 300 states: the range is raised by 30,
    so that it fires in all of them again (measured, 300 of 300 for B12 and B06)."""
    state = admissible_state(rng, values)
    state[idx("c_v")] = 10 ** rng.uniform(math.log10(vacancy_range[0]), math.log10(vacancy_range[1]))
    state[idx("c_i")] = 10 ** rng.uniform(math.log10(interstitial_range[0]), math.log10(interstitial_range[1]))
    for k in VACANCY_LOOPS:
        n = state[idx(f"n_{k}")]
        mbar = 10 ** rng.uniform(math.log10(size_range[0]), math.log10(size_range[1]))
        delta = 10 ** rng.uniform(math.log10(width_range[0]), math.log10(width_range[1]))
        c = n * mbar
        state[idx(f"c_{k}")], state[idx(f"q_{k}")] = c, delta * c * c / n
    return state
