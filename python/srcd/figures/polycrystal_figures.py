"""The seven figures of sec:results-polycrystal (Zr_SRCD_v7.tex) drawn from MoDELib's polycrystal run.

fig:pc-mesh (the cell's faces colored by grain), fig:pc-cut-ci (c_i on the mid-plane cuts normal to y and z at 1e-4,
1e-2, 1 and 30 dpa), fig:pc-cut-a (number density of a1, cf and cp on the same cuts at 1e-2, 1 and 30 dpa),
fig:pc-gb-1 and fig:pc-gb-2 (density and basal diameter against the distance to the nearest grain boundary, the
march's 40-bin profiles), fig:pc-sizedist (the interior eq:mixture of a1, a1v, cf and cp at 1e-2, 0.1, 1 and 30 dpa) and
fig:pc-loops (the loops realized at 30 dpa). The arithmetic is that of AIMMS's manuscript_results_figures.py and
boundary_profiles.py (densities n / Omega clipped at zero; a diameter 2 lambda sqrt(c / n) of binned moments); the
drawing is new (matplotlib's Figure on the Agg canvas, never pyplot). Called by validate_pr.validate_pr12 at the full
level, or by hand:

    python polycrystal_figures.py MARCH_FOLDER MEASURES_FOLDER REALIZE_FOLDER MESH.msh NODES.nodes BUNDLE OUT
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.tri import Triangulation
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

FIELD_DOSES = (1e-4, 1e-2, 1.0, 30.0)
SIZE_DOSES = (1e-2, 0.1, 1.0, 30.0)
DOSE_COLORS = ("#4c72b0", "#55a868", "#dd8452", "#c44e52")
LABEL = {"a1": "a-loop (i)", "a1v": "a-loop (v)", "sfp": "pyramid", "sfbp": "bipyramid", "cf": "c-loop (faulted)",
         "cp": "c-loop (perfect)"}
FAMILY_NAMES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "cf", "cp")
FONT = 13


def _save(fig: Figure, path: Path, drawn: list) -> None:
    FigureCanvasAgg(fig)
    fig.savefig(path, dpi=150)
    drawn.append(path)


def _figure(width=7.0, height=5.6) -> Figure:
    return Figure(figsize=(width, height))


def read_mesh(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A Gmsh 2.2 ASCII mesh: coordinates by node id, the tetrahedra (corner ids) and their elementary tag (the grain)."""
    text = path.read_text(encoding="utf-8").split("\n")
    i = text.index("$Nodes")
    n = int(text[i + 1])
    rows = np.array([line.split() for line in text[i + 2:i + 2 + n]], dtype=float)
    coordinates = np.zeros((int(rows[:, 0].max()) + 1, 3))
    coordinates[rows[:, 0].astype(np.int64)] = rows[:, 1:4]
    j = text.index("$Elements")
    tets, grains = [], []
    for line in text[j + 2:j + 2 + int(text[j + 1])]:
        w = line.split()
        if w[1] in ("4", "11"):
            k = int(w[2])
            tets.append([int(x) for x in w[3 + k:3 + k + 4]])
            grains.append(int(w[4]) if k > 1 else int(w[3]))
    return coordinates, np.array(tets, dtype=np.int64), np.array(grains, dtype=np.int64)


def read_state(path: Path) -> np.ndarray:
    return np.fromfile(path, dtype=np.dtype([("key", "<u8", 2), ("value", "<f8", 43)]))["value"]


def read_profiles(march_txt: Path) -> list[dict]:
    snaps = []
    for line in march_txt.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "snapshot":
            snaps.append({"dose": float(w[2]), "raw": {}, "clipped": {}})
        elif w[0] == "profile_edges":
            snaps[-1]["edges"] = np.array([float(x) for x in w[1:]])
        elif w[0] in ("profile_raw", "profile_clipped"):
            snaps[-1][w[0][8:]][int(w[1])] = np.array([float(x) for x in w[2:]])
    return snaps


def _nearest(snaps: list, dose: float) -> dict:
    # the march's snapshot 0 is the initial state (dose 0), which no figure's dose asks for
    return min((s for s in snaps if s["dose"] > 0.0), key=lambda s: abs(np.log10(s["dose"]) - np.log10(dose)))


def mesh_figure(coordinates, tets, grains, out: Path, drawn: list) -> None:
    """fig:pc-mesh: the three faces x, y, z = max of the periodic cell, each boundary triangle colored by its grain."""
    fig = _figure(7.0, 7.0)
    ax = fig.add_subplot(111, projection="3d")
    top = coordinates[np.unique(tets)].max(axis=0)
    cmap = matplotlib.colormaps["tab20"]
    for axis in range(3):
        on = np.isclose(coordinates[:, axis], top[axis], rtol=0, atol=1e-9 * top[axis])
        for drop in range(4):
            face = np.delete(tets, drop, axis=1)
            keep = on[face].all(axis=1)
            if not keep.any():
                continue
            polys = coordinates[face[keep]]
            ax.add_collection3d(Poly3DCollection(polys, facecolors=[cmap(g % 20) for g in grains[keep]],
                                                 edgecolors="none"))
    ax.set_xlim(0, top[0]); ax.set_ylim(0, top[1]); ax.set_zlim(0, top[2])
    ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_zlabel("z (nm)")
    ax.set_title(f"16 grains, {len(tets)} tetrahedra")
    _save(fig, out / "pc_mesh.png", drawn)


def cut_figures(positions, states: dict, values: dict, out: Path, drawn: list) -> None:
    """fig:pc-cut-ci and fig:pc-cut-a: the nodes within half a facet size of the mid-planes normal to y and z,
    triangulated in their plane; one logarithmic color scale per quantity for its doses; gray where zero."""
    L = positions.max(axis=0)
    slab = 2.5e-9
    mobile_i = values["mobile_index"]["i"]
    omega = float(values["omega"])
    quantities = [("c_i", lambda y: y[:, mobile_i], FIELD_DOSES, "c_i (per atom)")]
    for f in ("a1", "cf", "cp"):
        n = values["moment_index"][f]["n"]
        quantities.append((f"N_{f}", lambda y, n=n: np.maximum(y[:, n], 0.0) / omega, FIELD_DOSES[1:],
                           f"{LABEL[f]} density (m$^{{-3}}$)"))
    for slug, field, doses, label in quantities:
        fields = {d: field(states[d]) for d in doses if d in states}
        if not fields:
            continue
        positive = np.concatenate([v[v > 0] for v in fields.values()])
        if positive.size == 0:
            continue
        lo, hi = np.log10(np.percentile(positive, 1)), np.log10(positive.max())
        for letter, d in zip("abcd" if slug == "c_i" else "bcd", doses):
            if d not in fields:
                continue
            fig = _figure(10.0, 4.8)
            for col, (normal, (u, v)) in enumerate(((1, (0, 2)), (2, (0, 1)))):
                ax = fig.add_subplot(1, 2, col + 1)
                near = np.abs(positions[:, normal] - 0.5 * L[normal]) <= slab
                p, q = positions[near][:, u] * 1e9, positions[near][:, v] * 1e9
                value = fields[d][near]
                logged = np.where(value > 0, np.log10(np.maximum(value, 1e-300)), np.nan)
                tri = Triangulation(p, q)
                ax.set_facecolor("#bbbbbb")
                masked = np.isnan(logged)[tri.triangles].any(axis=1)
                tri.set_mask(masked)
                image = ax.tripcolor(tri, np.nan_to_num(logged, nan=lo), vmin=lo, vmax=hi, cmap="viridis",
                                     shading="gouraud")
                ax.set_aspect("equal")
                ax.set_xlabel(f"{'xyz'[u]} (nm)"); ax.set_ylabel(f"{'xyz'[v]} (nm)")
                ax.set_title(f"cut normal to {'xyz'[normal]}")
            fig.colorbar(image, ax=fig.axes, label=f"log10 {label}")
            fig.suptitle(f"{d:g} dpa")
            _save(fig, out / f"pc_cut_{slug}_{letter}.png", drawn)


def profile_figures(snaps: list, values: dict, out: Path, drawn: list) -> None:
    """fig:pc-gb-1 and fig:pc-gb-2: the binned densities (clipped means / Omega) and the basal diameters of the binned
    moments against the distance to the nearest grain boundary, at the four field doses."""
    omega, floor = float(values["omega"]), float(values["family_floor"])
    pyramids = set(values["pyramid_families"])
    for kind, families in (("N", ("a1", "a1v", "sfp", "sfbp", "cf", "cp")), ("d", ("cf", "cp"))):
        for f in families:
            fig = _figure(); ax = fig.add_subplot(111)
            n_e, c_e = values["moment_index"][f]["n"], values["moment_index"][f]["c"]
            for color, d in zip(DOSE_COLORS, FIELD_DOSES):
                s = _nearest(snaps, d)
                x = 0.5 * (s["edges"][:-1] + s["edges"][1:]) * 1e9
                if kind == "N":
                    y = s["clipped"][n_e] / omega
                else:
                    n, c = s["raw"][n_e], s["raw"][c_e]
                    ok = (n >= floor) & (c >= n)
                    y = np.where(ok, (1.0 if f in pyramids else 2.0) * values["lambda"][f]
                                 * np.sqrt(np.where(ok, c / np.where(ok, n, 1.0), np.nan)) * 1e9, np.nan)
                good = np.isfinite(y) & ((y > 0) if kind == "N" else True)
                ax.plot(x[good], y[good], color=color, lw=2.4, label=f"{s['dose']:g} dpa")
            if kind == "N":
                ax.set_yscale("log")
            ax.set_xlabel("distance to the nearest grain boundary (nm)", fontsize=FONT)
            ax.set_ylabel(f"{LABEL[f]} {'density (m$^{-3}$)' if kind == 'N' else 'diameter (nm)'}", fontsize=FONT)
            ax.legend(frameon=False)
            _save(fig, out / f"pc_gb_{kind}_{f}.png", drawn)


def size_figures(measures_txt: Path, out: Path, drawn: list) -> None:
    """fig:pc-sizedist: the interior eq:mixture per nm of diameter at the four size doses."""
    data, dose, current = {}, None, None
    for line in measures_txt.read_text(encoding="utf-8").splitlines():
        w = line.split()
        if not w:
            continue
        if w[0] == "snapshot":
            dose = float(w[2])
        elif w[0] == "mixture":
            current = (dose, w[1], w[2])
            data[current] = {}
        elif w[0] in ("mixture_edges", "mixture_density") and current is not None:
            data[current][w[0][8:]] = np.array([float(x) for x in w[1:]])
    for f in ("a1", "a1v", "cf", "cp"):
        fig = _figure(); ax = fig.add_subplot(111)
        for color, d in zip(DOSE_COLORS, SIZE_DOSES):
            e = next((v for (dd, region, fam), v in data.items() if region == "interior" and fam == f
                      and abs(dd - d) <= 1e-9 * d), None)
            if e is None or "edges" not in e:
                continue
            edges = e["edges"] * 1e9
            per_nm = e["density"] / np.diff(edges)
            x = 0.5 * (edges[:-1] + edges[1:])
            good = per_nm > 0
            ax.plot(x[good], per_nm[good], color=color, lw=2.4, label=f"{d:g} dpa")
        ax.set_yscale("log")
        ax.set_xlabel("diameter (nm)", fontsize=FONT)
        ax.set_ylabel(f"{LABEL[f]} (m$^{{-3}}$ nm$^{{-1}}$)", fontsize=FONT)
        ax.legend(frameon=False)
        _save(fig, out / f"pc_size_{f}_lin.png", drawn)


def loop_figures(loops_csv: Path, top: np.ndarray, out: Path, drawn: list) -> None:
    """fig:pc-loops: the realized loops at their centers in the periodic cell, the marker's area the loop's."""
    import csv
    with open(loops_csv, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    family = np.array([r["family"] for r in rows])
    center = np.array([[float(r[k]) for k in ("x_m", "y_m", "z_m")] for r in rows]).reshape(-1, 3) * 1e9
    radius = np.array([float(r["radius_m"]) for r in rows]) * 1e9
    groups = (("a_i", ("a1", "a2", "a3"), "#c44e52"), ("cf", ("cf",), "#4c72b0"), ("cp", ("cp",), "#8172b3"),
              ("all", FAMILY_NAMES, None))
    colors = {"a1": "#c44e52", "a2": "#c44e52", "a3": "#c44e52", "a1v": "#55a868", "a2v": "#55a868", "a3v": "#55a868",
              "cf": "#4c72b0", "cp": "#8172b3"}
    for name, members, color in groups:
        fig = _figure(7.0, 7.0)
        ax = fig.add_subplot(111, projection="3d")
        pick = np.isin(family, members)
        if pick.any():
            ax.scatter(*center[pick].T, s=np.clip((radius[pick] / 2.0) ** 2, 1.0, 400.0), alpha=0.6,
                       c=[color or colors[f] for f in family[pick]], edgecolors="none")
        for corner in np.array(np.meshgrid([0, 1], [0, 1], [0, 1])).T.reshape(-1, 3):
            for axis in range(3):
                if corner[axis] == 0:
                    end = corner.copy(); end[axis] = 1
                    ax.plot(*(np.array([corner, end]) * top * 1e9).T, color="#dd8452", lw=1.2)
        ax.set_xlim(0, top[0] * 1e9); ax.set_ylim(0, top[1] * 1e9); ax.set_zlim(0, top[2] * 1e9)
        ax.set_xlabel("x (nm)"); ax.set_ylabel("y (nm)"); ax.set_zlabel("z (nm)")
        ax.set_title(f"{int(pick.sum())} loops")
        _save(fig, out / f"pc_loops_{name}.png", drawn)


def draw_all(march_folder: Path, measures_folder: Path, realize_folder: Path, mesh: Path, nodes_dump: Path,
             values: dict, out: Path) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    drawn: list[Path] = []
    coordinates, tets, grains = read_mesh(mesh)
    mesh_figure(coordinates, tets, grains, out, drawn)
    positions = np.fromfile(nodes_dump, dtype=np.dtype([("key", "<u8", 2), ("x", "<f8", 3)]))["x"]
    snaps = read_profiles(march_folder / "march.txt")
    states = {}
    for d in FIELD_DOSES:
        s = _nearest(snaps, d)
        k = snaps.index(s) + 1
        path = march_folder / f"march_polycrystal_{k}.state"
        if path.exists():
            states[d] = read_state(path)
    cut_figures(positions, states, values, out, drawn)
    profile_figures(snaps, values, out, drawn)
    size_figures(measures_folder / "measures.txt", out, drawn)
    loop_figures(realize_folder / "realize_polycrystal_loops.csv", positions.max(axis=0), out, drawn)
    (out / "figures.json").write_text(json.dumps({"files": [p.name for p in drawn], "march": str(march_folder),
                                                  "measures": str(measures_folder), "realize": str(realize_folder),
                                                  "mesh": str(mesh)}, indent=1) + "\n", encoding="utf-8")
    return drawn


if __name__ == "__main__":
    a = [Path(x) for x in sys.argv[1:8]]
    values = json.loads((a[5] / "values.json").read_text(encoding="utf-8"))
    print("\n".join(str(p) for p in draw_all(a[0], a[1], a[2], a[3], a[4], values, a[6])))
