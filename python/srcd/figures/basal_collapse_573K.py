#!/usr/bin/env python3
# Copied verbatim (but for this header) from the zircaloy SRCD manuscript's figures/basal_collapse_573K.py, Overleaf commit
# ea6fe45: the kink-pair barrier and the ledge-collapse rate at 573 K (manuscript eq:nu-col; fig:collapse-573K).
# The author's own script; declared in include/SRCD/COPIED_FROM_AIMMS.md. validate_pr.py (PR 4) runs it to redraw
# fig:collapse-573K.
"""Barrier E^ddagger_t(m) and ledge collapse rate nu_t(m) of Eq. (28)
(eq:nu-col) of the Zr SRCD paper, at T = 573 K, with the atomistic data
of Table tab:basal-atomistic (same values as figures/basal_energies.py).
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

eV = 1.602176634e-19   # J
kB = 8.617333262e-5    # eV/K
nm = 1e-9

# ---- atomistic input (paper's Table tab:basal-atomistic and S-basal-data) ----
mu       = 34e9          # Pa, shear modulus [Liu et al. 2020]
gamma_pi = 0.163         # J/m^2, pi_1 {10-11} fault, DFT [Chaari et al. 2014]
b_pi     = 0.182 * nm    # m, Shockley partial on the face, (c/2)/sqrt(2)
h        = 0.293 * nm    # m, ledge height on {10-11}
s_tilde  = 0.605         # slant-height factor
nu_D     = 6.06e12       # 1/s, Debye frequency (theta_D = 291 K) [Kittel]
twoHk_def = 0.5          # eV, default kink-pair formation energy
twoHk_lo, twoHk_hi = 0.4, 0.6   # eV range [Wang et al. 2011, SFT]
m_col  = 400             # gate, pyramid -> c_f   (kappa_p = 0.535; MD [Christiaen 2019])
m_bcol = 891             # gate, bipyramid -> c_p (kappa_p = 0.535)
T = 573.0                # K

dE_max = 2.0 * np.sqrt(mu * b_pi**2 * h**3 * gamma_pi / (8*np.pi)) / eV
pref = nu_D * 3.0 * h / (s_tilde * b_pi)
print(f"max barrier reduction 2*sqrt(mu b^2 h^3 gamma/8pi) = {dE_max:.4f} eV")
print(f"prefactor nu_D*3h/(s~ b_pi) = {pref:.3e} 1/s")

def Edd(m, mstar, twoHk):
    red = dE_max * np.sqrt(np.clip(1.0 - np.sqrt(mstar/m), 0.0, None))
    return twoHk - red

def nu_t(m, mstar, twoHk):
    return pref * np.exp(-Edd(m, mstar, twoHk) / (kB*T)) * (m > mstar)

# quoted numbers for the commentary
for twoHk in (0.4, 0.5, 0.6):
    nug  = pref*np.exp(-twoHk/(kB*T))
    nuinf = pref*np.exp(-(twoHk-dE_max)/(kB*T))
    print(f"2Hk={twoHk}: nu(gate)={nug:.2e}  nu(m->inf)={nuinf:.2e}  "
          f"E(inf)={twoHk-dE_max:.3f} eV")
print(f"nu_col(2*gate,0.5eV) = {nu_t(np.array([800.]), m_col, 0.5)[0]:.2e}")

plt.rcParams.update({"font.size": 10, "axes.linewidth": 0.8})
col = {"col": "#1f77b4", "bcol": "#2ca02c"}

m = np.logspace(np.log10(150), np.log10(10000), 1200)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.8, 3.0))

for t, mstar, lab in (("col", m_col, r"$t=\mathrm{col}$ (pyramid$\,\to c_f$)"),
                      ("bcol", m_bcol, r"$t=\mathrm{bcol}$ (bipyramid$\,\to c_p$)")):
    mm = m[m >= mstar]
    a1.fill_between(mm, Edd(mm, mstar, twoHk_lo), Edd(mm, mstar, twoHk_hi),
                    color=col[t], alpha=0.15, lw=0)
    a1.plot(mm, Edd(mm, mstar, twoHk_def), color=col[t], lw=1.8, label=lab)
    a1.plot([mstar], [twoHk_def], "o", ms=4, color=col[t], mfc="white", zorder=5)
for twoHk in (twoHk_lo, twoHk_hi):
    a1.axhline(twoHk, color="0.6", ls=":", lw=0.7)
a1.axhline(twoHk_def, color="0.6", ls=":", lw=0.7)
a1.set_xscale("log")
a1.set_xlim(150, 10000)
a1.set_ylim(0.2, 0.65)
a1.set_xlabel(r"$m$ (vacancies)")
a1.set_ylabel(r"$E^{\ddagger}_t$ (eV)")
a1.set_title(r"(a) kink-pair barrier", fontsize=9)
a1.legend(fontsize=7, frameon=False, loc="lower left")
a1.text(160, 0.615, r"$2H_k=0.6$ eV", fontsize=7, color="0.4", va="bottom")
a1.text(160, 0.515, r"$0.5$", fontsize=7, color="0.4", va="bottom")
a1.text(160, 0.415, r"$0.4$", fontsize=7, color="0.4", va="bottom")

for t, mstar in (("col", m_col), ("bcol", m_bcol)):
    mm = m[m >= mstar]
    a2.fill_between(mm, nu_t(mm, mstar, twoHk_hi), nu_t(mm, mstar, twoHk_lo),
                    color=col[t], alpha=0.15, lw=0)
    a2.plot(mm, nu_t(mm, mstar, twoHk_def), color=col[t], lw=1.8)
    a2.axvline(mstar, color=col[t], ls=":", lw=0.8)
a2.text(m_col*1.04, 2.3e6, r"$m^{*}_{\mathrm{col}}$", fontsize=7,
        color=col["col"], rotation=90, va="bottom")
a2.text(m_bcol*1.04, 2.3e6, r"$m^{*}_{\mathrm{bcol}}$", fontsize=7,
        color=col["bcol"], rotation=90, va="bottom")
a2.axhline(1e8, color="k", ls="--", lw=0.7)
a2.text(2300, 1.4e8, r"$10^{8}$ s$^{-1}$", fontsize=7)
a2.set_xscale("log")
a2.set_yscale("log")
a2.set_xlim(150, 10000)
a2.set_ylim(1e6, 1e12)
a2.set_xlabel(r"$m$ (vacancies)")
a2.set_ylabel(r"$\nu_t$ (s$^{-1}$)")
a2.set_title(r"(b) collapse rate, $T=573$ K", fontsize=9)

fig.tight_layout()
fig.savefig("fig_basal_collapse_573K.png", dpi=250)
print("saved fig_basal_collapse_573K.png")
