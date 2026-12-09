#!/usr/bin/env python3
# Copied verbatim (but for this header) from the zircaloy SRCD manuscript's figures/basal_energies.py, Overleaf commit
# ea6fe45: the energies of the basal states, the critical sizes, the binding energies and the stability table (manuscript eq:Ebasal to eq:nu-col, eq:Evc, eq:S-Eb, tab:S-novc; fig:basal-energies, fig:basal-binding).
# The author's own script; declared in include/SRCD/COPIED_FROM_AIMMS.md. validate_pr.py (PR 4) runs it to redraw
# the figures and compares what it prints with the manuscript's figures/basal_energies_output.txt.
"""
basal_energies.py
=================

Self-energies of the basal vacancy states of alpha-Zr used in the
spatially resolved cluster dynamics (SRCD) model, evaluated with
atomistic input from the literature.

States (paper notation); the basal chain begins at the pyramid (no compact
vacancy cluster is carried, see the appendix "Why the basal chain begins at
the pyramid"); a compact cavity is kept here only as a reference:
    vc    compact cavity (reference)          E = A_v m^(2/3)
    sfp   stacking-fault pyramid (c_sfp)      E = f m + sqrt(m) Lambda(m)
    sfbp  stacking-fault bipyramid (c_sfbp)   E = f m + sqrt(m) Lambda(m)
    cf    faulted basal loop, b = 1/6<20-23>
    cp    perfect basal loop, b = [0001]

The script reproduces Eqs. (Ebasal), (fbasal), (Lbasal), (Evc),
(dEbasal), (mstar), (dg) and (nu-col) of the manuscript and writes

    fig_basal_energies.png   E_k(m)/m for the five states, with the
                             atomistic reference curves of Varvenne et al.
    fig_basal_dE.png         energy differences Delta E_s(m) and
                             Delta E_col, Delta E_bcol, with gates
    fig_basal_rates.png      vacancy emission rate per cluster, Eq. (emission),
                             and the ledge-collapse rate of Eq. (nu-col)

and prints a table of the derived quantities.

Atomistic sources (all DFT values are PBE, PWSCF):
  [V14] C. Varvenne, O. Mackain, E. Clouet, Acta Mater. 78 (2014) 65-77,
        doi:10.1016/j.actamat.2014.06.012
        gamma_I1 = 147 mJ/m^2, gamma_E = 274 mJ/m^2 (DFT);
        cavity surface energy sigma = 1690 mJ/m^2 (DFT);
        loop fit E = pi R1^2 gamma n + 2 pi f R1 Kbar sqrt(n) ln(R1 sqrt(n)/rc),
        basal I1 loop: rc = 0.32 a, f = 1.13, Kbar = 0.25 eV/A (DFT).
  [C14] N. Chaari, E. Clouet, D. Rodney, Phys. Rev. Lett. 112 (2014) 075504,
        doi:10.1103/PhysRevLett.112.075504
        pyramidal pi1 stable fault gamma_pi = 163 mJ/m^2 (DFT).
  [L20] S.-M. Liu, I.J. Beyerlein, W.-Z. Han, Nat. Commun. 11 (2020) 5766,
        doi:10.1038/s41467-020-19629-5
        mu = 34 GPa, nu = 0.33 used for basal loop energies.
  [C19] B. Christiaen et al., Acta Mater. 179 (2019) 93-106,
        doi:10.1016/j.actamat.2019.07.030
        SFP -> <c> loop transition near 400 vacancies (MD).

Quantities NOT taken from atomistics (marked ASSUMED below): the Burgers
vectors of the pyramid partials (fcc stacking-fault-tetrahedron analogy
scaled to the Frank vector c/2), isotropic edge prefactors
Kbar = mu/(1-nu), the ledge height h, and the Debye frequency.

CALIBRATION PARAMETER (low fidelity): one factor kappa_p multiplying the line
coefficients Lambda of the pyramid and bipyramid. Its physical bounds,
0.31 <= kappa_p <= 0.62, are those that keep the pyramid collapse gate m*_col
between 200 and 1000 vacancies, the range of the atomistic estimates [V14, C19,
H21]. The figures are drawn at the reference value kappa_p = 0.535, which places
m*_col at the 400-vacancy MD estimate [C19]; it is not a fitted value
(--recalibrate solves m*_col = 400 again). The script also writes
fig_basal_gates.png, the gates m*_col and m*_bcol as functions of kappa_p, and
fig_basal_binding.png (log axis, m = 10..1e4) and fig_basal_binding_lin.png
(linear axis, m = 10..1500), the binding energy of a vacancy E^b_k(m) = E_f - dE_k/dm
along the basal chain, with the DFT data of [V14] and the gates as dashed lines.

Usage:  python3 basal_energies.py [--T 573] [--outdir .] [--recalibrate]
"""

import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- constants
eV = 1.602176634e-19          # J
kB = 8.617333262e-5           # eV/K
nm = 1e-9

# lattice (Table 1 of the manuscript)
a = 0.3232 * nm
c = 0.5147 * nm
Omega = np.sqrt(3) / 4 * a**2 * c                      # m^3 per atom

# ------------------------------------------------------------ atomistic input
gamma_b  = 0.147      # J/m^2, basal I1 fault bounded by 1/6<20-23> [V14]
gamma_E  = 0.274      # J/m^2, basal E fault (reference only)      [V14]
gamma_pi = 0.163      # J/m^2, pyramidal pi1 stable fault          [C14]
gamma_s  = 1.690      # J/m^2, effective cavity surface energy     [V14]
mu       = 34e9       # Pa, effective shear modulus                [L20]
nu_P     = 0.33       # Poisson ratio                              [L20]

# vacancy formation energy: model value (Table S-mobile of the manuscript) and
# DFT value of [V14] (2.07 eV; experiment, positron annihilation: >= 1.5 eV)
E_F_V_MODEL = 1.6     # eV
E_F_V_DFT   = 2.07    # eV                                         [V14]
# DFT total binding energy of the most stable trivacancy (configuration 2),
# E_b(V3) = 3 E_f(V1) - E_f(V3) = 0.55 eV                         [V14]
EB_V3_DFT   = 0.55    # eV

# Varvenne et al. fit for the basal I1 vacancy loop (reference curve) [V14]
V14_rc   = 0.32 * a
V14_f    = 1.13
V14_Kbar = 0.25 * eV / 1e-10   # eV/A -> J/m (line-energy prefactor)

# ------------------------------------------------------------- geometry
ca = c / a
s_t = np.sqrt(ca**2 / 9 + 1 / 12)     # slant-height factor, Eq. (sfp-shape)
l_t = np.sqrt(ca**2 / 9 + 1 / 3)      # inclined-edge factor

lam = {
    "sfp":  np.sqrt(2) * a,                          # L = lam sqrt(m), Eq. (Rsfp)
    "sfbp": a,                                       # Eq. (Rsfbp)
    "cf":   np.sqrt(Omega / (np.pi * c / 2)),        # R = lam sqrt(m), b.n = c/2
    "cp":   np.sqrt(Omega / (np.pi * c)),            # b.n = c
}

# Burgers vectors
b_cf = np.sqrt(a**2 / 3 + c**2 / 4)   # |1/6<20-23>|
b_cp = c                              # |[0001]|
# ASSUMED: fcc SFT analogy, |Shockley|/|Frank| = 1/sqrt2, |stair-rod|/|Frank| = 1/sqrt6
b_F  = c / 2
b_pi = b_F / np.sqrt(2)               # Shockley partial on a pyramidal face
b_b  = b_F / np.sqrt(6)               # stair-rod on the base edges
b_e  = b_pi                           # equatorial partials of the bipyramid

# ASSUMED: isotropic edge prefactor
Kbar = mu / (1 - nu_P)

# ASSUMED: kinetics of the ledge collapse
d_pi = 1 / np.sqrt(4 / (3 * a**2) + 1 / c**2)   # {10-11} interplanar spacing
h    = Omega / (a * d_pi)                       # row spacing on the face
nu_D = 6.06e12                                  # Debye frequency (theta_D = 291 K)

# CALIBRATION PARAMETER: partial line-energy factor kappa_p multiplying the
# line coefficients of the pyramid and bipyramid, Eq. (Lbasal). Reference value
# 0.535 places m*_col at the MD transition near 400 vacancies [C19]; physical
# bounds [KAPPA_LO, KAPPA_HI] keep m*_col within M_COL_RANGE.
# kappa_p = 1 recovers the isotropic elastic estimate (no gate, m*_col = 0).
M_MD_COL = 400.0
M_COL_RANGE = (200.0, 1000.0)
KAPPA_P  = 0.535
KAPPA_LO, KAPPA_HI = 0.31, 0.62


# ------------------------------------------------------------- energies
def f_fault(k):
    """Fault energy per vacancy, Eq. (fbasal), in J."""
    return {
        "sfp":  a**2 * (np.sqrt(3) / 2 * gamma_b + 3 * s_t * gamma_pi),
        "sfbp": 3 * s_t * a**2 * gamma_pi,
        "cf":   np.sqrt(3) / 2 * a**2 * gamma_b,
        "cp":   0.0,
    }[k]


def Lam(k, m):
    """Line coefficient Lambda_k(m), Eq. (Lbasal), in J."""
    m = np.asarray(m, float)
    L = lam[k] * np.sqrt(m)
    if k == "sfp":
        return KAPPA_P * 3 * lam[k] / (4 * np.pi) * (
            1.0 * Kbar * b_b**2 * np.log(L / b_b)
            + l_t * Kbar * b_pi**2 * np.log(L / b_pi))
    if k == "sfbp":
        return KAPPA_P * 3 * lam[k] / (4 * np.pi) * (
            Kbar * b_e**2 * np.log(L / b_e)
            + 2 * l_t * Kbar * b_pi**2 * np.log(L / b_pi))
    bk = b_cf if k == "cf" else b_cp
    return Kbar * bk**2 * lam[k] / 2 * np.log(8 * L / (np.e**2 * bk))


def E(k, m):
    """Self-energy E_k(m) in eV, Eqs. (Evc) and (Ebasal)."""
    m = np.asarray(m, float)
    if k == "vc":
        A_v = (36 * np.pi) ** (1 / 3) * Omega ** (2 / 3) * gamma_s
        return A_v * m ** (2 / 3) / eV
    return (f_fault(k) * m + np.sqrt(m) * Lam(k, m)) / eV


def eps(k, m):
    """Emission energy eps_k(m) = dE_k/dm in eV (analytic derivative)."""
    m = np.asarray(m, float)
    if k == "vc":
        A_v = (36 * np.pi) ** (1 / 3) * Omega ** (2 / 3) * gamma_s
        return (2 / 3) * A_v * m ** (-1 / 3) / eV
    L = lam[k] * np.sqrt(m)
    if k == "sfp":
        line = KAPPA_P * 3 * lam[k] / (8 * np.pi * np.sqrt(m)) * (
            Kbar * b_b**2 * (1 + np.log(L / b_b))
            + l_t * Kbar * b_pi**2 * (1 + np.log(L / b_pi)))
    elif k == "sfbp":
        line = KAPPA_P * 3 * lam[k] / (8 * np.pi * np.sqrt(m)) * (
            Kbar * b_e**2 * (1 + np.log(L / b_e))
            + 2 * l_t * Kbar * b_pi**2 * (1 + np.log(L / b_pi)))
    else:
        bk = b_cf if k == "cf" else b_cp
        line = Kbar * bk**2 * lam[k] / (4 * np.sqrt(m)) * (
            1 + np.log(8 * L / (np.e**2 * bk)))
    return (f_fault(k) + line) / eV


def Ebind(k, m, Ef=E_F_V_MODEL):
    """Binding energy of a vacancy to a cluster of size m, E_f - eps_k(m), eV."""
    return Ef - eps(k, m)


def eps_V14_loop(m):
    """eps from the DFT fit of Varvenne et al. for the basal I1 vacancy loop."""
    R1 = a * np.sqrt(np.sqrt(3) / (2 * np.pi))
    m = np.asarray(m, float)
    return (np.pi * R1**2 * gamma_b
            + np.pi * V14_f * R1 * V14_Kbar / np.sqrt(m)
            * (np.log(R1 * np.sqrt(m) / V14_rc) + 1)) / eV


def eps_V14_cavity(m):
    """eps from the DFT cavity energy of Varvenne et al. (f = 1.03)."""
    return (2 / 3) * E_V14_cavity(m) / np.asarray(m, float)


def E_V14_loop(m):
    """Varvenne et al. (2014) DFT fit for the faulted basal I1 vacancy loop, eV."""
    R1 = a * np.sqrt(np.sqrt(3) / (2 * np.pi))
    m = np.asarray(m, float)
    return (np.pi * R1**2 * gamma_b * m
            + 2 * np.pi * V14_f * R1 * V14_Kbar * np.sqrt(m)
            * np.log(R1 * np.sqrt(m) / V14_rc)) / eV


def E_V14_cavity(m):
    """Varvenne et al. (2014) cavity energy, DFT surface energy, f = 1.03, eV."""
    return (4 * np.pi * (a**2 * c * 3 * np.sqrt(3) / (16 * np.pi)) ** (2 / 3)
            * 1.03 * gamma_s * np.asarray(m, float) ** (2 / 3)) / eV


def gate(dE_fn, mgrid):
    """Gate of Eq. (mstar): largest m at which Delta E_t(m) changes sign from
    positive (uphill) to negative (downhill). Returns 0 if Delta E_t < 0 on the
    whole grid (reaction downhill at every size), as stated below Eq. (mstar)."""
    d = np.array([dE_fn(x) for x in mgrid])
    if np.all(d < 0):
        return 0.0
    idx = np.where((d[:-1] > 0) & (d[1:] <= 0))[0]
    if len(idx) == 0:
        return np.inf
    i = idx[-1]
    return mgrid[i] - d[i] * (mgrid[i + 1] - mgrid[i]) / (d[i + 1] - d[i])


def crossover(k, mgrid):
    """Smallest m at which E_k(m) - E_vc(m) changes sign (Delta E_s = 0)."""
    d = E(k, mgrid) - E("vc", mgrid)
    idx = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    return mgrid[i] - d[i] * (mgrid[i + 1] - mgrid[i]) / (d[i + 1] - d[i])


def collapse_barrier(m, mstar, twoHk):
    """Kink-pair barrier and rate of Eq. (nu-col), eV and 1/s."""
    m = np.asarray(m, float)
    dg = gamma_pi * np.clip(1 - np.sqrt(mstar / m), 0, None)
    Eb = twoHk - 2 * np.sqrt(mu * b_pi**2 * h**3 * dg / (8 * np.pi)) / eV
    return Eb, dg


def calibrate_kappa(mgrid, target=M_MD_COL):
    """Solve m*_col(kappa_p) = target by bisection; returns kappa_p."""
    global KAPPA_P
    lo, hi = 0.2, 0.6          # m*_col decreases with kappa_p on this bracket
    for _ in range(60):
        KAPPA_P = 0.5 * (lo + hi)
        mc = gate(lambda x: E("cf", x) - E("sfp", x), mgrid)
        if mc > target:
            lo = KAPPA_P
        else:
            hi = KAPPA_P
    return KAPPA_P


def calibrate_kappa_range(mgrid, target):
    """kappa_p at which m*_col = target, on the wide bracket [0.15, 0.7];
    the global KAPPA_P is restored afterward."""
    global KAPPA_P
    k0 = KAPPA_P
    lo, hi = 0.15, 0.7
    for _ in range(60):
        KAPPA_P = 0.5 * (lo + hi)
        mc = gate(lambda x: E("cf", x) - E("sfp", x), mgrid)
        if mc > target:
            lo = KAPPA_P
        else:
            hi = KAPPA_P
    kb = KAPPA_P
    KAPPA_P = k0
    return kb


def gate_scan(mgrid, kappas):
    """Gates m*_col and m*_bcol as functions of kappa_p (for the figure)."""
    global KAPPA_P
    k0 = KAPPA_P
    out = []
    for k in kappas:
        KAPPA_P = k
        out.append((gate(lambda x: E("cf", x) - E("sfp", x), mgrid),
                    gate(lambda x: E("cp", x) - E("sfbp", x), mgrid)))
    KAPPA_P = k0
    return np.array(out)


# ------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=float, default=573.0, help="temperature (K)")
    ap.add_argument("--outdir", default=".", help="output folder for figures")
    ap.add_argument("--recalibrate", action="store_true",
                    help="re-fit kappa_p to m*_col = 400 instead of using 0.535")
    args = ap.parse_args()
    T = args.T

    global KAPPA_P
    m = np.logspace(np.log10(5), 5, 3000)
    if args.recalibrate:
        calibrate_kappa(m)
    print(f"  reference kappa_p = {KAPPA_P:.3f} (m*_col = {M_MD_COL:.0f}, MD [C19]); not a fitted value")
    for mt in M_COL_RANGE:
        kb = calibrate_kappa_range(m, mt)
        print(f"  kappa_p giving m*_col = {mt:.0f}: {kb:.3f}")
    scan_k = np.linspace(0.2, 1.0, 161)
    scan = gate_scan(m, scan_k)

    # gates, Eq. (mstar)
    m_col = gate(lambda x: E("cf", x) - E("sfp", x), m)
    m_bcol = gate(lambda x: E("cp", x) - E("sfbp", x), m)
    m_coal = gate(lambda x: E("cp", 2 * x) - 2 * E("cf", x), m)
    mx_sfp = crossover("sfp", m)
    mx_sfbp = crossover("sfbp", m)

    print("alpha-Zr basal states: derived quantities")
    print(f"  Omega = {Omega*1e30:.3f} A^3,  s~ = {s_t:.3f},  l~ = {l_t:.3f}")
    print(f"  lambda_sfp = {lam['sfp']/nm:.3f} nm, lambda_sfbp = {lam['sfbp']/nm:.3f} nm,"
          f" lambda_cf = {lam['cf']/nm:.3f} nm, lambda_cp = {lam['cp']/nm:.3f} nm")
    print(f"  b_cf = {b_cf/nm:.3f} nm, b_pi = {b_pi/nm:.3f} nm, b_b = {b_b/nm:.3f} nm,"
          f" h = {h/nm:.3f} nm")
    print(f"  Kbar b_cf^2/4pi = {Kbar*b_cf**2/(4*np.pi)/eV*1e-10:.3f} eV/A"
          f"  (V14 DFT f*Kbar = {V14_f*0.25:.3f} eV/A)")
    for k in ("sfp", "sfbp", "cf", "cp"):
        print(f"  f_{k:5s} = {f_fault(k)/eV*1e3:7.1f} meV/vacancy")
    A_v = (36 * np.pi) ** (1 / 3) * Omega ** (2 / 3) * gamma_s / eV
    print(f"  A_v = {A_v:.3f} eV")
    print(f"  crossover m_x(sfp)  = {mx_sfp:8.1f}")
    print(f"  crossover m_x(sfbp) = {mx_sfbp:8.1f}")
    print(f"  gate m*_col  = {m_col:8.1f}  (R_cf = {lam['cf']*np.sqrt(m_col)/nm:.2f} nm)")
    print(f"  gate m*_bcol = {m_bcol:8.1f}")
    print(f"  gate m*_coal = {m_coal:8.1f}")
    Emax = 2 * np.sqrt(mu * b_pi**2 * h**3 * gamma_pi / (8 * np.pi)) / eV
    print(f"  max barrier reduction 2(mu b^2 h^3 gamma_pi/8pi)^1/2 = {Emax:.3f} eV")
    print(f"  rate prefactor nu_D 3h/(s~ b_pi) = {nu_D*3*h/(s_t*b_pi):.3e} 1/s")

    plt.rcParams.update({"font.size": 10, "axes.linewidth": 0.8})
    col = {"vc": "#444444", "sfp": "#1f77b4", "sfbp": "#2ca02c",
           "cf": "#9467bd", "cp": "#d62728"}
    lab = {"vc": r"cavity (reference, not carried)", "sfp": r"$c_{\mathrm{sfp}}$",
           "sfbp": r"$c_{\mathrm{sfbp}}$", "cf": r"$c_f$", "cp": r"$c_p$"}

    # ---- Fig. 1: E/m
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for k in ("vc", "sfp", "sfbp", "cf", "cp"):
        ax.plot(m, E(k, m) / m, color=col[k], lw=1.8, label=lab[k])
    ax.plot(m, E_V14_cavity(m) / m, "o", ms=3, mfc="none", color=col["vc"],
            markevery=200, label="cavity, DFT [V14]")
    ax.plot(m, E_V14_loop(m) / m, "s", ms=3, mfc="none", color=col["cf"],
            markevery=200, label=r"basal I$_1$ loop, DFT fit [V14]")
    ax.axvline(400, color="k", ls=":", lw=0.8)
    ax.text(420, 0.08, "SFP$\\to\\langle c\\rangle$\nMD [C19]", fontsize=8)
    m_R1 = (1 * nm / lam["cf"]) ** 2      # faulted loop of radius 1 nm
    ax.axvspan(5, m_R1, color="0.9", zorder=0)
    ax.text(13, 2.3, "loop radius\n< 1 nm", fontsize=8, color="0.35")
    ax.set_xscale("log")
    ax.set_xlim(5, 1e5)
    ax.set_ylim(0, 2.5)
    ax.set_xlabel("vacancies per cluster, $m$")
    ax.set_ylabel(r"$E_k(m)/m$ (eV per vacancy)")
    ax.legend(fontsize=8, ncol=2, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/fig_basal_energies.png", dpi=250)
    plt.close(fig)

    # ---- Fig. 2: energy differences
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.plot(m, (E("sfp", m) - E("vc", m)) / m, color=col["sfp"], lw=1.2, ls="-.",
            label=r"$E_{\mathrm{sfp}}-E_{\mathrm{cav}}$ (reference)")
    ax.plot(m, (E("sfbp", m) - E("vc", m)) / m, color=col["sfbp"], lw=1.2, ls="-.",
            label=r"$E_{\mathrm{sfbp}}-E_{\mathrm{cav}}$ (reference)")
    ax.plot(m, (E("cf", m) - E("sfp", m)) / m, color=col["cf"], lw=1.4, ls="--",
            label=r"$\Delta E_{\mathrm{col}}=E_{c_f}-E_{\mathrm{sfp}}$")
    ax.plot(m, (E("cp", m) - E("sfbp", m)) / m, color=col["cp"], lw=1.4, ls="--",
            label=r"$\Delta E_{\mathrm{bcol}}=E_{c_p}-E_{\mathrm{sfbp}}$")
    ax.axhline(0, color="k", lw=0.6)
    for mm, cc in ((m_col, col["cf"]), (m_bcol, col["cp"])):
        if np.isfinite(mm) and mm > 0:
            ax.axvline(mm, color=cc, ls=":", lw=0.9)
    ax.axvline(400, color="k", ls=":", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlim(5, 1e5)
    ax.set_ylim(-0.6, 0.6)
    ax.set_xlabel("vacancies per cluster, $m$")
    ax.set_ylabel(r"$\Delta E/m$ (eV per vacancy)")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/fig_basal_dE.png", dpi=250)
    plt.close(fig)

    # ---- Fig. 3: probabilities and collapse kinetics
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.4))
    # (a) emission rate per cluster, Eq. (emission), at T, with Z = 1
    D_v = 1.46e-17                      # m^2/s at 573 K (Table S-mobile)
    mm_a = np.logspace(1, 4, 400)
    sig = {"vc": 4 * np.pi * (3 * Omega / (4 * np.pi)) ** (1 / 3) * mm_a ** (1 / 3) / Omega,
           "sfp": 4 * np.pi * 0.315 * lam["sfp"] * np.sqrt(mm_a) / Omega,
           "sfbp": 4 * np.pi * 0.367 * lam["sfbp"] * np.sqrt(mm_a) / Omega,
           "cf": 2 * np.pi * lam["cf"] * np.sqrt(mm_a) / Omega,
           "cp": 2 * np.pi * lam["cp"] * np.sqrt(mm_a) / Omega}
    for k in ("vc", "sfp", "sfbp", "cf", "cp"):
        alpha = sig[k] * D_v * np.exp(-Ebind(k, mm_a) / (kB * T))
        a1.plot(mm_a, alpha, color=col[k], lw=1.6 if k != "vc" else 1.3,
                ls="--" if k == "vc" else "-", label=lab[k])
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_xlim(10, 1e4)
    a1.set_xlabel("$m$")
    a1.set_ylabel(r"$\alpha_k$ (s$^{-1}$)")
    a1.set_title(f"(a) vacancy emission per cluster, T = {T:.0f} K", fontsize=9)
    a1.legend(fontsize=7, frameon=False)

    TT = np.linspace(450, 750, 200)
    pref = nu_D * 3 * h / (s_t * b_pi)
    for twoHk, cc in ((0.4, "#1f77b4"), (0.5, "#ff7f0e"), (0.6, "#2ca02c")):
        for frac, ls in ((1.0, "-"), (0.25, "--")):
            # Delta g = frac * gamma_pi, i.e. m/m* = 1/(1-frac)^2 above the gate
            Eb = twoHk - 2 * np.sqrt(mu * b_pi**2 * h**3 * frac * gamma_pi
                                     / (8 * np.pi)) / eV
            a2.plot(TT, pref * np.exp(-Eb / (kB * TT)), color=cc, ls=ls, lw=1.4,
                    label=(rf"$2H_k={twoHk}$ eV" if frac == 1.0 else None))
    a2.plot([], [], "k-", lw=1, label=r"$\Delta g_t=\gamma_\pi$")
    a2.plot([], [], "k--", lw=1, label=r"$\Delta g_t=\gamma_\pi/4$")
    a2.set_yscale("log")
    a2.set_xlabel("$T$ (K)")
    a2.set_ylabel(r"$\nu_t$ (s$^{-1}$)")
    a2.set_title("(b) Eq. (nu-col), ledge collapse rate", fontsize=9)
    a2.legend(fontsize=7, frameon=False, ncol=2)
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/fig_basal_rates.png", dpi=250)
    plt.close(fig)

    # ---- Fig. 4: gates versus kappa_p, with the admissible band
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    ax.axvspan(KAPPA_LO, KAPPA_HI, color="0.88", zorder=0)
    ax.axhspan(*M_COL_RANGE, color="0.80", alpha=0.35, zorder=0)
    ax.text(KAPPA_LO + 0.01, 62, "admissible range of $\\kappa_p$", fontsize=7.5)
    g1 = np.where(scan[:, 0] > 0, scan[:, 0], np.nan)
    g2 = np.where(scan[:, 1] > 0, scan[:, 1], np.nan)
    ax.plot(scan_k, g1, color=col["sfp"], lw=1.8,
            label=r"$m^{*}_{\mathrm{col}}$ (pyramid $\to c_f$)")
    ax.plot(scan_k, g2, color=col["sfbp"], lw=1.8,
            label=r"$m^{*}_{\mathrm{bcol}}$ (bipyramid $\to c_p$)")
    ax.axhline(M_MD_COL, color="k", ls=":", lw=0.9)
    ax.text(0.66, M_MD_COL * 1.12, "MD, pyramid $\\to\\langle c\\rangle$ [C19]", fontsize=8)
    ax.axvline(KAPPA_P, color="0.4", ls="--", lw=0.9)
    ax.text(KAPPA_P + 0.01, 3e3, rf"reference $\kappa_p={KAPPA_P:.3f}$", fontsize=8)
    ax.set_yscale("log")
    ax.set_xlim(0.2, 1.0)
    ax.set_ylim(50, 1e4)
    ax.set_xlabel(r"partial line-energy factor $\kappa_p$")
    ax.set_ylabel("collapse gate (vacancies)")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/fig_basal_gates.png", dpi=250)
    plt.close(fig)

    # ---- Fig. 5: vacancy binding energy along the basal chain
    m_col_g = gate(lambda x: E("cf", x) - E("sfp", x), m)
    m_bcol_g = gate(lambda x: E("cp", x) - E("sfbp", x), m)
    # two versions: logarithmic axis 10..1e4 and linear axis 10..1500
    for fname, xscale, (x0, x1) in (("fig_basal_binding.png", "log", (10, 1e4)),
                                    ("fig_basal_binding_lin.png", "linear", (10, 1500))):
        mm = (np.logspace(np.log10(x0), np.log10(x1), 1500) if xscale == "log"
              else np.linspace(x0, x1, 1500))
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        for k in ("vc", "sfp", "sfbp", "cf", "cp"):
            ax.plot(mm, Ebind(k, mm), color=col[k], lw=0.9, ls=":", alpha=0.8)
        # path of the chain: sfp up to the gate then c_f; sfbp up to the gate then c_p
        s1 = mm <= m_col_g
        s2 = mm <= m_bcol_g
        ax.plot(mm[s1], Ebind("sfp", mm[s1]), color=col["sfp"], lw=2.2,
                label=r"$c_{\mathrm{sfp}}$ (pyramid)")
        ax.plot(mm[~s1], Ebind("cf", mm[~s1]), color=col["cf"], lw=2.2,
                label=r"$c_f$ (faulted loop)")
        ax.plot(mm[s2], Ebind("sfbp", mm[s2]), color=col["sfbp"], lw=2.2,
                label=r"$c_{\mathrm{sfbp}}$ (bipyramid)")
        ax.plot(mm[~s2], Ebind("cp", mm[~s2]), color=col["cp"], lw=2.2,
                label=r"$c_p$ (perfect loop)")
        ax.plot(mm, Ebind("vc", mm), color=col["vc"], lw=1.6, ls="--",
                label=r"cavity (reference, not carried)")
        # atomistic references (DFT, Varvenne et al. 2014)
        ax.plot(mm, E_F_V_MODEL - eps_V14_cavity(mm), "o", ms=3, mfc="none",
                color=col["vc"], markevery=75, label="cavity, DFT [V14]")
        ax.plot(mm, E_F_V_MODEL - eps_V14_loop(mm), "s", ms=3, mfc="none",
                color=col["cf"], markevery=75,
                label=r"basal I$_1$ loop, DFT fit [V14]")
        ax.axhline(E_F_V_MODEL, color="0.5", lw=0.8)
        ax.text(x0 * 1.05 if xscale == "log" else x0 + 15, E_F_V_MODEL + 0.02,
                r"$E^{f}_{v}$ (model)", fontsize=8, color="0.4")
        for g, cc, lab, yt in ((m_col_g, col["sfp"], r"$m^{*}_{\mathrm{col}}$", 1.64),
                               (m_bcol_g, col["sfbp"], r"$m^{*}_{\mathrm{bcol}}$", 1.51)):
            ax.axvline(g, color=cc, ls="--", lw=1.1)
            ax.text(g * 1.05 if xscale == "log" else g + 15, yt,
                    lab + f"$={g:.0f}$", fontsize=8, color=cc)
        ax.set_xscale(xscale)
        ax.set_xlim(x0, x1)
        ax.set_ylim(0.2, 1.7)
        ax.set_xlabel("vacancies per cluster, $m$")
        ax.set_ylabel(r"binding energy of a vacancy, $E^{b}_k(m)$ (eV)")
        ax.legend(fontsize=7, frameon=True, framealpha=0.9, edgecolor="none",
                  loc="lower right", ncol=1)
        fig.tight_layout()
        fig.savefig(f"{args.outdir}/{fname}", dpi=250)
        plt.close(fig)

    # stability of a compact cavity versus the pyramid (table in sec:S-novc)
    from scipy.optimize import brentq
    kT = kB * T
    print("  stability at T = %.0f K (Z = 1, D_v = 1.46e-17 m^2/s):" % T)
    for mv in (10, 30, 100):
        s_c = 4 * np.pi * (3 * Omega / (4 * np.pi)) ** (1 / 3) * mv ** (1 / 3) / Omega
        s_p = 4 * np.pi * 0.315 * lam["sfp"] * np.sqrt(mv) / Omega
        print("   m=%4d  cavity Eb %.2f alpha %.2e   sfp Eb %.2f alpha %.2e" % (
            mv, Ebind("vc", mv), s_c * 1.46e-17 * np.exp(-Ebind("vc", mv) / kT),
            Ebind("sfp", mv), s_p * 1.46e-17 * np.exp(-Ebind("sfp", mv) / kT)))
    for cv in (1e-8, 1e-6, 1e-4):
        Ec = -kT * np.log(cv)
        out = []
        for k in ("vc", "sfp"):
            try:
                out.append("%.0f" % brentq(lambda x: Ebind(k, x) - Ec, 1.5, 1e6))
            except ValueError:
                out.append("stable")
        print("   c_v=%.0e  critical size: cavity %s, pyramid %s" % (cv, out[0], out[1]))
    print("  binding energies (E_f = %.2f eV):" % E_F_V_MODEL)
    for mv in (10, 50, 100, 400, 1000, 1e4):
        print("   m=%7.0f  vc %6.3f  sfp %6.3f  sfbp %6.3f  cf %6.3f  cp %6.3f" % (
            mv, Ebind("vc", mv), Ebind("sfp", mv), Ebind("sfbp", mv), Ebind("cf", mv), Ebind("cp", mv)))
    print("   large-m limits: E_f - f_sfp = %.3f, E_f - f_sfbp = %.3f eV" % (
        E_F_V_MODEL - f_fault("sfp") / eV, E_F_V_MODEL - f_fault("sfbp") / eV))


if __name__ == "__main__":
    main()
