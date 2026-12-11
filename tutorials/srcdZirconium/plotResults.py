"""The tutorial's figures, from output/ (runSimulation.py), into figures/:

  visible_loops.png        the visible densities and diameters of the <a> and <c> loops against the dose
                           (tab:zry2-crystal-size's entries: the nodal mixture over the crystal at the 2 nm cut)
  size_distributions.png   the size distribution of each loop family at the final dose (eq:mixture), whole crystal
  realized_loops.png       one realization of the loops in the cube (sec:loop-realization)

Needs NumPy and Matplotlib; the figures are drawn on Matplotlib's Agg canvas.
"""
import csv
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

tutorial = Path(__file__).resolve().parent
output, figures = tutorial / "output", tutorial / "figures"
figures.mkdir(exist_ok=True)


def save(figure: Figure, name: str) -> None:
    FigureCanvasAgg(figure)
    figure.savefig(figures / name, dpi=150, bbox_inches="tight")
    print(f"wrote {figures / name}")


# --- the march: per snapshot its dose and the visible entries N_a [1/m^3], d_a [m], N_c, d_c
doses, visible = [], []
for line in (output / "march.txt").read_text(encoding="utf-8").splitlines():
    w = line.split()
    if w and w[0] == "snapshot":
        doses.append(float(w[2]))
    elif w and w[0] == "visible":
        visible.append([float(x) for x in w[1:5]])
doses, visible = np.array(doses), np.array(visible)

figure = Figure(figsize=(9.0, 3.6))
left, right = figure.subplots(1, 2)
left.loglog(doses, visible[:, 0], "o-", label=r"$\langle a\rangle$ loops")
left.loglog(doses, visible[:, 2], "s-", label=r"$\langle c\rangle$ loops")
left.set_xlabel("dose (dpa)")
left.set_ylabel(r"visible density (m$^{-3}$)")
left.legend()
right.semilogx(doses, 1e9 * visible[:, 1], "o-", label=r"$\langle a\rangle$ loops")
right.semilogx(doses, 1e9 * visible[:, 3], "s-", label=r"$\langle c\rangle$ loops")
right.set_xlabel("dose (dpa)")
right.set_ylabel("visible mean diameter (nm)")
right.legend()
figure.suptitle("Zircaloy-2, 573 K, 100 nm cube: loops visible at the 2 nm cut")
save(figure, "visible_loops.png")

# --- the measures: eq:mixture of each family over the whole crystal at the final dose
mixtures, current = {}, None
for line in (output / "analysis.txt").read_text(encoding="utf-8").splitlines():
    w = line.split()
    if w and w[0] == "mixture":
        current = mixtures[(w[1], w[2])] = {"total": float(w[3])} if w[1] == "whole_crystal" else None
    elif w and w[0].startswith("mixture_") and current is not None:
        current[w[0][len("mixture_"):]] = np.array([float(x) for x in w[1:]])
families = [k[1] for k in mixtures if k[0] == "whole_crystal" and mixtures[k]["total"] > 0.0]
figure = Figure(figsize=(9.0, 6.0))
axes = figure.subplots(2, (len(families) + 1) // 2, squeeze=False).ravel()
for axis, family in zip(axes, families):
    D = mixtures[("whole_crystal", family)]
    edges = 1e9 * D["edges"]
    width = np.diff(edges)
    axis.bar(edges[:-1], D["density"] / width, width=width, align="edge")
    cumulative = np.cumsum(D["density"]) / max(D["density"].sum(), 1e-300)
    axis.set_xlim(0.0, edges[1 + int(np.searchsorted(cumulative, 0.999))])  # the 99.9th percentile
    axis.set_title(family)
    axis.set_xlabel("diameter (nm)")
    axis.set_ylabel(r"m$^{-3}$ nm$^{-1}$")
for axis in axes[len(families):]:
    axis.set_visible(False)
figure.suptitle(f"Size distributions at {doses[-1]:g} dpa (eq:mixture, whole crystal; the narrow peak is the "
                "absorbing faces' nodes)")
figure.tight_layout()
save(figure, "size_distributions.png")

# --- the realized loops: centers and radii by family
with open(output / "analysis_realization_loops.csv", newline="", encoding="utf-8") as handle:
    loops = list(csv.DictReader(handle))
figure = Figure(figsize=(6.0, 5.5))
axis = figure.add_subplot(projection="3d")
for family in sorted({r["family"] for r in loops}):
    rows = [r for r in loops if r["family"] == family]
    x = np.array([[float(r["x_m"]), float(r["y_m"]), float(r["z_m"])] for r in rows]) * 1e9
    radius = np.array([float(r["radius_m"]) for r in rows]) * 1e9
    axis.scatter(x[:, 0], x[:, 1], x[:, 2], s=4.0 * radius, label=f"{family} ({len(rows)})")
axis.set_xlabel("x (nm)")
axis.set_ylabel("y (nm)")
axis.set_zlabel("z (nm)")
axis.legend(loc="upper left", fontsize="small")
axis.set_title(f"One realization of the loops at {doses[-1]:g} dpa")
save(figure, "realized_loops.png")
