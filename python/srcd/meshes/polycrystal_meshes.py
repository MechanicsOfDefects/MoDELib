"""The polycrystal's mesh (the manuscript's sec:S-mesh, fig:pc-mesh), written anew for MoDELib's SRCD module.

A periodic cell of whole grains: the grains are the cells of a periodic Laguerre (power) diagram of seeds with weights
(the grown polycrystal's, read from its record), each placed once at the image of its cell nearest the box, so that no
grain is cut and every face of a grain, inner or outer, is a grain boundary (absorbing, eq:bc). The outer faces come
in pairs one lattice translation apart, and Gmsh meshes each pair node for node (setPeriodic).

The steps (each with the arithmetic of the generator of the reported mesh, so that one platform with one Gmsh version
gives the same mesh):

1. the power diagram: the seeds and their periodic copies near the cell, lifted to z = |x|^2 - w; the lower facets of
   the lifted hull (Qhull through SciPy) are the diagram's vertices (power centres); its faces are the rings of facets
   about each pair of neighbouring seeds;
2. regularization: every edge shorter than the feature tolerance (5 nm) is collapsed (union-find; a cluster moves to
   its mean), a face left with fewer than three vertices is removed, a face no longer planar (to 1e-8 of the cell) is
   split into a fan about its mean;
3. placement: each face is placed on the grain whose cell it bounds, as the diagram unwrapped that cell, and a face of
   two grains whose placed copies do not touch becomes two outer faces one translation apart;
4. Gmsh's built-in kernel: points, lines, plane surfaces shared by key, one volume per grain; the sizes of eq:mesh-size
   at the distance to the grain boundaries (a Distance field and a MathEval field, floored at h_f), asked over the
   delivered edge ratio, starting at 1.22 and measured on each mesh until the delivered h_f holds to 3 % (at most
   three meshes); Delaunay, Mesh.RandomSeed 0, one thread.

The file is Gmsh 2.2 ASCII: the triangles of the grain boundaries (physical 1) and of the outer grain boundaries (2),
then the tetrahedra with their grain as region.

    python polycrystal_meshes.py --record RECORD.json --out DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph  # noqa: F401
from scipy.spatial import ConvexHull, cKDTree

EXTERIOR = -1
PLANAR_TOLERANCE = 1e-8
FIRST_RATIO, ATTEMPTS, FACE_SIZE_TOLERANCE = 1.22, 3, 0.03
GRAIN_BOUNDARY_TAG, OUTER_GRAIN_BOUNDARY_TAG = 1, 2
OUTER_FACE_TAGS = {"x_min": 11, "x_max": 12, "y_min": 13, "y_max": 14, "z_min": 15, "z_max": 16}


# ── 1. the periodic power diagram ──────────────────────────────────────────────────────────────────────────────────
def power_diagram(seeds, weights, cell, merge_tolerance: float = 1e-9) -> dict:
    """The periodic power diagram in [0, cell]: its vertices (wrapped), faces (vertex cycles), face grains (the face's
    normal points from the first to the second), the grains' volumes and their unwrapped vertex clouds."""
    seeds, weights, cell = (np.asarray(a, dtype=float) for a in (seeds, weights, cell))
    d = 3
    margin = min(1.0, 8.0 / len(seeds) ** (1.0 / d))
    points, owner, kind = [seeds], [np.arange(len(seeds))], [np.zeros(len(seeds), np.int64)]
    for shift in np.array(np.meshgrid(*([(-1, 0, 1)] * d), indexing="ij")).reshape(d, -1).T:
        if not shift.any():
            continue
        moved = seeds + shift * cell
        keep = np.all((moved > -margin * cell) & (moved < (1 + margin) * cell), axis=1)
        points.append(moved[keep]); owner.append(np.flatnonzero(keep)); kind.append(np.ones(keep.sum(), np.int64))
    lifted_weights = np.concatenate([weights] + [weights[o] for o in owner[1:]])
    points, owner, kind = np.concatenate(points), np.concatenate(owner), np.concatenate(kind)
    lifted = np.column_stack((points, np.einsum("ij,ij->i", points, points) - lifted_weights))
    hull = ConvexHull(lifted)
    normal_z = hull.equations[:, -2]
    lower = normal_z < -1e-12
    centers = -hull.equations[lower, :-2] / (2.0 * normal_z[lower, None])
    simplices = hull.simplices[lower]
    original = kind == 0
    relevant = original[simplices].any(axis=1)
    simplices, centers = simplices[relevant], centers[relevant]
    # merge the centres that coincide in the periodic cell
    wrapped = np.mod(centers, cell)
    wrapped[wrapped >= cell] -= cell[np.nonzero(wrapped >= cell)[1]]
    pairs = cKDTree(wrapped, boxsize=cell).query_pairs(merge_tolerance * float(cell.max()), output_type="ndarray")
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(centers),) * 2)
    _, labels = sp.csgraph.connected_components(graph, directed=False)
    first = np.full(labels.max() + 1, -1)
    order = np.arange(len(labels))
    first[labels[::-1]] = order[::-1]
    merged = wrapped[first]
    present = np.unique(simplices[original[simplices]])
    if len(present) != len(seeds):
        raise RuntimeError("a seed of the record has an empty cell")
    grain_of_seed = np.arange(len(seeds))
    incident = [[] for _ in range(len(points))]
    for s, simplex in enumerate(simplices):
        for p in simplex:
            if original[p]:
                incident[p].append(s)
    face_keys, faces, face_grains = {}, [], []
    measures, clouds = np.zeros(len(present)), []
    for grain, seed in enumerate(present):
        around = {}
        for s in incident[seed]:
            for q in simplices[s]:
                if q != seed:
                    around.setdefault(q, []).append(s)
        volume, cloud = 0.0, []
        for neighbor, tets in around.items():
            links = {}
            for s in tets:
                a, b = [p for p in simplices[s] if p not in (seed, neighbor)]
                links.setdefault(a, []).append((b, s)); links.setdefault(b, []).append((a, s))
            if any(len(v) != 2 for v in links.values()):
                raise RuntimeError(f"the tetrahedra around the edge ({seed}, {neighbor}) do not close")
            start = next(iter(links))
            ring, previous, current = [], None, start
            for _ in range(len(tets)):
                (n1, s1), (n2, s2) = links[current]
                nxt, s = (n1, s1) if n1 != previous else (n2, s2)
                ring.append(s)
                previous, current = current, nxt
            polygon = centers[ring]
            axis = points[neighbor] - points[seed]
            normal = np.cross(polygon - polygon.mean(0), np.roll(polygon, -1, 0) - polygon.mean(0)).sum(0)
            if normal @ axis < 0:
                ring, polygon = ring[::-1], polygon[::-1]
            for k in range(1, len(polygon) - 1):
                volume += np.linalg.det(np.stack((polygon[0], polygon[k], polygon[k + 1])) - points[seed]) / 6.0
            cloud.append(polygon)
            cycle = [labels[s] for s in ring]
            cycle = [v for k, v in enumerate(cycle) if v != cycle[k - 1]]
            if len(cycle) < 3:
                continue
            other = int(grain_of_seed[owner[neighbor]])
            key = (frozenset(cycle), *sorted((grain, other)))
            if key in face_keys:
                continue
            face_keys[key] = len(faces)
            faces.append(np.array(cycle, dtype=np.int64)); face_grains.append((grain, other))
        measures[grain] = volume
        clouds.append(np.concatenate(cloud))
    used = np.unique(np.concatenate(faces))
    remap = np.full(len(merged), -1, np.int64)
    remap[used] = np.arange(len(used))
    faces = [remap[f] for f in faces]
    edge_index, edges = {}, []
    for cycle in faces:
        for k in range(len(cycle)):
            a, b = int(cycle[k]), int(cycle[(k + 1) % len(cycle)])
            key = (min(a, b), max(a, b))
            if key not in edge_index:
                edge_index[key] = len(edges); edges.append(key)
    return {"cell": cell, "vertices": merged[used], "edges": np.array(edges, dtype=np.int64), "faces": faces,
            "face_grains": np.array(face_grains, dtype=np.int64), "measures": measures, "clouds": clouds,
            "grains": len(present)}


def _image(d, cell):
    return d - cell * np.round(d / cell)


# ── 2. regularization ─────────────────────────────────────────────────────────────────────────────────────────────
def regularize(t: dict, tolerance: float) -> dict:
    cell, x, edges = t["cell"], np.asarray(t["vertices"], float), t["edges"]
    length = np.linalg.norm(_image(x[edges[:, 1]] - x[edges[:, 0]], cell), axis=1)
    parent = np.arange(len(x))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    short = np.flatnonzero(length < tolerance)
    for e in short:
        a, b = root(edges[e, 0]), root(edges[e, 1])
        if a != b:
            parent[max(a, b)] = min(a, b)
    roots = np.array([root(i) for i in range(len(x))])
    positions = x.copy()
    clusters = {}
    for i, r in enumerate(roots):
        clusters.setdefault(int(r), []).append(i)
    merged_clusters = 0
    for r, members in clusters.items():
        if len(members) == 1:
            continue
        offsets = _image(x[members] - x[r], cell)
        positions[r] = np.mod(x[r] + offsets.mean(axis=0), cell)
        merged_clusters += 1
    faces, originals, grains, removed = [], [], [], 0
    for f, cycle in enumerate(t["faces"]):
        keep = [k for k in range(len(cycle)) if roots[cycle[k]] != roots[cycle[k - 1]]]
        c = [int(roots[cycle[k]]) for k in keep]
        if len(set(c)) < 3:
            removed += 1
            continue
        faces.append(np.array(c, np.int64))
        originals.append(np.array([int(cycle[k]) for k in keep], np.int64))
        grains.append(tuple(int(g) for g in t["face_grains"][f]))
    return {"positions": positions, "faces": faces, "original_faces": originals, "face_grains": np.array(grains, np.int64),
            "report": {"edges_collapsed": int(len(short)), "vertex_clusters_merged": merged_clusters,
                       "faces_removed": int(removed), "faces": len(faces)}}


# ── 3. whole grains ───────────────────────────────────────────────────────────────────────────────────────────────
def _newell(p):
    q = np.roll(p, -1, axis=0)
    return np.array([np.sum((p[:, 1] - q[:, 1]) * (p[:, 2] + q[:, 2])), np.sum((p[:, 2] - q[:, 2]) * (p[:, 0] + q[:, 0])),
                     np.sum((p[:, 0] - q[:, 0]) * (p[:, 1] + q[:, 1]))])


def _signed_volume(polygons):
    v = 0.0
    for p in polygons:
        for k in range(1, len(p) - 1):
            v += np.linalg.det(np.stack((p[0], p[k], p[k + 1]))) / 6.0
    return v


def grain_polyhedra(t: dict, regular: dict) -> dict:
    """Every grain's closed surface in its placement: the surfaces (a face of two touching grains once, an outer face
    once per grain with its partner one translation away), each grain's surfaces with their orientation, the volumes."""
    cell = t["cell"]
    x, faces, face_grains = regular["positions"], regular["faces"], regular["face_grains"]
    G = t["grains"]
    x0 = np.asarray(t["vertices"], float)
    span = float(cell.max())
    scale = 1e-7 * span
    candidates = []
    for c in t["clouds"]:
        table = {}
        for q in np.asarray(c, float):
            table.setdefault(tuple(np.round(np.mod(q, cell) / scale).astype(np.int64)), []).append(q)
        candidates.append(table)
    lattice = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float) * cell
    clouds = [np.asarray(c, float) for c in t["clouds"]]
    surfaces, grain_surfaces = [], [[] for _ in range(G)]

    def images(v, g):
        base = np.round(np.mod(v, cell) / scale).astype(np.int64)
        for d in np.ndindex(3, 3, 3):
            found = candidates[g].get(tuple(base + np.array(d) - 1))
            if found:
                return found
        raise RuntimeError(f"a vertex of grain {g} is not in its cell's vertex cloud")

    def bulge(polygon, g, outward: float):
        n = outward * _newell(polygon)
        n = n / np.linalg.norm(n)
        return float(np.max((clouds[g] - polygon.mean(axis=0)) @ n))

    def placed(original, merged, g):
        best = None
        for first in images(x0[original[0]], g):
            p = [np.asarray(first)]
            for v in original[1:]:
                options = np.asarray(images(x0[v], g))
                p.append(options[int(np.argmin(np.linalg.norm(options - p[-1], axis=1)))])
            p = np.array(p)
            cost = (bulge(p, g, 1.0), float(np.linalg.norm(p - np.roll(p, -1, axis=0), axis=1).sum()))
            if best is None or cost < best[0]:
                best = (cost, p)
        return best[1] + _image(x[merged] - x0[original], cell)

    def shift_onto(polygon, g, nonzero: bool):
        tree = cKDTree(clouds[g])
        best = None
        for shift in lattice:
            if nonzero and not np.any(shift):
                continue
            q = polygon - shift
            cost = (round(float(tree.query(q)[0].max()) / (1e-6 * span)), bulge(q, g, -1.0))
            if best is None or cost < best[0]:
                best = (cost, shift)
        return best[1]

    for f, cycle in enumerate(faces):
        a, b = int(face_grains[f, 0]), int(face_grains[f, 1])
        pa = placed(regular["original_faces"][f], cycle, a)
        n = _newell(pa)
        planar = bool(np.abs((pa - pa.mean(axis=0)) @ (n / np.linalg.norm(n))).max() <= PLANAR_TOLERANCE * span)
        if planar:
            pieces = [pa]
        else:
            c = pa.mean(axis=0)
            pieces = [np.stack((c, pa[k], pa[(k + 1) % len(pa)])) for k in range(len(pa))]
        shift = shift_onto(pa, b, a == b)
        if a != b and not np.any(shift):
            for q in pieces:
                surfaces.append({"polygon": q, "partner": None, "shift": np.zeros(3)})
                grain_surfaces[a].append((len(surfaces) - 1, 1))
                grain_surfaces[b].append((len(surfaces) - 1, -1))
            continue
        for q in pieces:
            ia = len(surfaces)
            surfaces.append({"polygon": q, "partner": ia + 1, "shift": shift})
            surfaces.append({"polygon": q - shift, "partner": ia, "shift": -shift})
            grain_surfaces[a].append((ia, 1))
            grain_surfaces[b].append((ia + 1, -1))
    volumes = np.array([sum(sign * _signed_volume([surfaces[i]["polygon"]]) for i, sign in grain_surfaces[g])
                        for g in range(G)])
    if not np.all(volumes > 0.0):
        raise RuntimeError("a placed grain has no volume")
    return {"surfaces": surfaces, "grain_surfaces": grain_surfaces, "volumes": volumes}


# ── 4. Gmsh ───────────────────────────────────────────────────────────────────────────────────────────────────────
def _point_triangle_distance(p, a, b, c):
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = np.einsum("ij,ij->i", ab, ap), np.einsum("ij,ij->i", ac, ap)
    bp = p - b
    d3, d4 = np.einsum("ij,ij->i", ab, bp), np.einsum("ij,ij->i", ac, bp)
    cp = p - c
    d5, d6 = np.einsum("ij,ij->i", ab, cp), np.einsum("ij,ij->i", ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    with np.errstate(divide="ignore", invalid="ignore"):
        denominator = 1.0 / (va + vb + vc)
        v, w = vb * denominator, vc * denominator
        q = a + ab * v[:, None] + ac * w[:, None]
        r1 = d1 / (d1 - d3)
        q = np.where(((vc <= 0) & (d1 >= 0) & (d3 <= 0))[:, None], a + r1[:, None] * ab, q)
        r2 = d2 / (d2 - d6)
        q = np.where(((vb <= 0) & (d2 >= 0) & (d6 <= 0))[:, None], a + r2[:, None] * ac, q)
        r3 = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        q = np.where(((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0))[:, None], b + r3[:, None] * (c - b), q)
    q = np.where(((d6 >= 0) & (d5 <= d6))[:, None], c, q)
    q = np.where(((d3 >= 0) & (d4 <= d3))[:, None], b, q)
    q = np.where(((d1 <= 0) & (d2 <= 0))[:, None], a, q)
    return np.linalg.norm(p - q, axis=1)


def point_triangle_distances(points, vertices, triangles, candidates: int = 24) -> np.ndarray:
    """The distance of each point to the nearest of the triangles whose centroids are nearest (a measure, not d(x))."""
    p = np.asarray(points, float)
    tri = np.asarray(vertices, float)[np.asarray(triangles, np.int64)]
    k = min(int(candidates), len(tri))
    _, index = cKDTree(tri.mean(axis=1)).query(p, k=k)
    index = index.reshape(len(p), k)
    best = np.full(len(p), np.inf)
    for column in range(k):
        t = tri[index[:, column]]
        best = np.minimum(best, _point_triangle_distance(p, t[:, 0], t[:, 1], t[:, 2]))
    return best


def _gmsh_polycrystal(law: dict, polyhedra: dict, cell, ratio: float):
    import gmsh
    started_here = not gmsh.isInitialized()
    if started_here:
        gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.RandomSeed", float(law["mesh_seed"]))
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.model.add("polycrystal")
        scale = 1e-9 * float(np.max(cell))
        points, lines = {}, {}

        def point(v):
            key = tuple(np.round(v / scale).astype(np.int64))
            if key not in points:
                points[key] = gmsh.model.geo.addPoint(float(v[0]), float(v[1]), float(v[2]))
            return points[key]

        def line(a, b):
            if (a, b) in lines:
                return lines[(a, b)]
            if (b, a) in lines:
                return -lines[(b, a)]
            lines[(a, b)] = gmsh.model.geo.addLine(a, b)
            return lines[(a, b)]

        surface_tags = []
        for s in polyhedra["surfaces"]:
            p = [point(v) for v in s["polygon"]]
            loop = gmsh.model.geo.addCurveLoop([line(p[k], p[(k + 1) % len(p)]) for k in range(len(p))])
            surface_tags.append(gmsh.model.geo.addPlaneSurface([loop]))
        volume_tags = []
        for items in polyhedra["grain_surfaces"]:
            volume_tags.append(gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop([surface_tags[i] for i, _ in items])]))
        gmsh.model.geo.synchronize()
        # eq:mesh-size at the distance to the grain boundaries, over the delivered edge ratio, floored at h_f
        hf, hinf = float(law["face_size_nm"]) / ratio, float(law["far_size_nm"]) / ratio
        plateau = float(law["layer_elements"]) * float(law["face_size_nm"])
        lam = float(law["lambda_multiple"]) * float(law["boundary_layer_nm"])
        diameter = float(np.max((6.0 * polyhedra["volumes"] / math.pi) ** (1.0 / 3.0)))
        sampling = int(min(200, max(20, math.ceil(4.0 * diameter / float(law["face_size_nm"])))))
        distance = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(distance, "SurfacesList", list(surface_tags))
        gmsh.model.mesh.field.setNumber(distance, "Sampling", sampling)
        size = gmsh.model.mesh.field.add("MathEval")
        gmsh.model.mesh.field.setString(size, "F", f"{hf!r} + ({hinf!r} - {hf!r}) * (1 - Exp(-(F{distance} - {plateau!r}) / {lam!r}))")
        floor = gmsh.model.mesh.field.add("MathEval")
        gmsh.model.mesh.field.setString(floor, "F", f"{hf!r}")
        largest = gmsh.model.mesh.field.add("Max")
        gmsh.model.mesh.field.setNumbers(largest, "FieldsList", [size, floor])
        gmsh.model.mesh.field.setAsBackgroundMesh(largest)
        for option, value in (("MeshSizeExtendFromBoundary", 0), ("MeshSizeFromPoints", 0), ("MeshSizeFromCurvature", 0),
                              ("MeshSizeMin", hf), ("MeshSizeMax", hinf)):
            gmsh.option.setNumber("Mesh." + option, value)
        for i, s in enumerate(polyhedra["surfaces"]):
            j = s["partner"]
            if j is None or j < i:
                continue
            shift = -np.asarray(s["shift"], float)
            affine = [1.0, 0.0, 0.0, shift[0], 0.0, 1.0, 0.0, shift[1], 0.0, 0.0, 1.0, shift[2], 0.0, 0.0, 0.0, 1.0]
            gmsh.model.mesh.setPeriodic(2, [surface_tags[j]], [surface_tags[i]], affine)
        gmsh.model.mesh.generate(3)
        node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
        tets, regions = [], []
        for g, volume in enumerate(volume_tags):
            element_tags, element_nodes = gmsh.model.mesh.getElementsByType(4, volume)
            tets.append(np.asarray(element_nodes, dtype=np.int64).reshape(-1, 4))
            regions.append(np.full(len(element_tags), g + 1, dtype=np.int64))
        triangles = {}
        for i, s in enumerate(polyhedra["surfaces"]):
            kind = "grain_boundary" if s["partner"] is None else "outer_grain_boundary"
            _, element_nodes = gmsh.model.mesh.getElementsByType(2, surface_tags[i])
            triangles.setdefault(kind, []).append(np.asarray(element_nodes, dtype=np.int64).reshape(-1, 3))
        version = gmsh.__version__
    finally:
        gmsh.model.remove()
        if started_here:
            gmsh.finalize()
    return (np.asarray(node_tags, dtype=np.int64), np.asarray(coordinates, dtype=float).reshape(-1, 3),
            np.concatenate(tets), np.concatenate(regions), {k: np.concatenate(v) for k, v in triangles.items()}, version)


def _delivered_face_size(face_size_nm, tags, coordinates, tets, triangles) -> float:
    """The median mean edge of the tetrahedra whose centroid lies within h_f / 2 of a grain boundary (50,000 drawn)."""
    index = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    index[tags] = np.arange(len(tags))
    corners = coordinates[index[tets]]
    edges = np.mean([np.linalg.norm(corners[:, a] - corners[:, b], axis=1)
                     for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))], axis=0)
    boundary = np.concatenate([index[t] for kind, t in triangles.items()
                               if kind in ("grain_boundary", "outer_grain_boundary")])
    centroids = corners.mean(axis=1)
    pick = np.random.default_rng(0).choice(len(centroids), size=min(len(centroids), 50_000), replace=False)
    d = point_triangle_distances(centroids[pick], coordinates, boundary)
    return float(np.median(edges[pick][d < 0.5 * float(face_size_nm)]))


def polycrystal_mesh(record: dict) -> dict:
    """The mesh of a grown polycrystal's record (its tessellation's seeds and weights and its size law)."""
    spec, tess = record["spec"], record["tessellation"]
    if not record.get("periodic") or tess["boundary"] != "periodic":
        raise ValueError("this script meshes the periodic cell of whole grains")
    law = {"face_size_nm": spec["element_size_nm"], "layer_elements": spec["layer_elements"],
           "far_size_nm": spec["far_size_nm"], "boundary_layer_nm": spec["boundary_layer_nm"],
           "lambda_multiple": spec["lambda_multiple"], "mesh_seed": spec["mesh_seed"]}
    t = power_diagram(tess["seeds"], tess["weights"], tess["cell"])
    regular = regularize(t, float(spec["feature_tolerance_nm"]))
    polyhedra = grain_polyhedra(t, regular)
    ratio, attempts = FIRST_RATIO, []
    for _ in range(ATTEMPTS):
        tags, coordinates, tets, regions, triangles, version = _gmsh_polycrystal(law, polyhedra, t["cell"], ratio)
        delivered = _delivered_face_size(law["face_size_nm"], tags, coordinates, tets, triangles)
        attempts.append({"ratio_asked": float(ratio), "face_delivered_nm": delivered, "tetrahedra": int(len(tets))})
        if abs(delivered / float(law["face_size_nm"]) - 1.0) <= FACE_SIZE_TOLERANCE:
            break
        ratio *= delivered / float(law["face_size_nm"])
    index = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    index[tags] = np.arange(len(tags))
    tets = index[tets]
    used = np.unique(tets)
    renumber = np.full(len(coordinates), -1, dtype=np.int64)
    renumber[used] = np.arange(len(used))
    vertices, tets = coordinates[used], renumber[tets]
    inverted = np.linalg.det(vertices[tets[:, 1:]] - vertices[tets[:, :1]]) < 0.0
    tets[inverted, 2], tets[inverted, 3] = tets[inverted, 3], tets[inverted, 2].copy()
    faces = {kind: np.sort(renumber[index[tri]], axis=1) for kind, tri in triangles.items()}
    return {"vertices": vertices, "tetrahedra": tets, "regions": regions, "faces": faces, "attempts": attempts,
            "gmsh_version": version, "regularization": regular["report"], "volumes": polyhedra["volumes"]}


def write_polycrystal_gmsh(path, result: dict) -> Path:
    """Gmsh 2.2 ASCII: the physical names, the grain boundaries' triangles (1, 2), the tetrahedra by grain."""
    path = Path(path)
    grains = sorted(set(result["regions"].tolist()))
    names = [(2, GRAIN_BOUNDARY_TAG, "grain_boundary"), (2, OUTER_GRAIN_BOUNDARY_TAG, "outer_grain_boundary")]
    names += [(2, t, n) for n, t in OUTER_FACE_TAGS.items()] + [(3, g, f"grain_{g}") for g in grains]
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(names))]
    lines += [f'{d} {t} "{n}"' for d, t, n in names]
    lines += ["$EndPhysicalNames", "$Nodes", str(len(result["vertices"]))]
    lines += [f"{i + 1} {x!r} {y!r} {z!r}" for i, (x, y, z) in enumerate(result["vertices"].tolist())]
    tag_of = {"grain_boundary": GRAIN_BOUNDARY_TAG, "outer_grain_boundary": OUTER_GRAIN_BOUNDARY_TAG, **OUTER_FACE_TAGS}
    triangles = [(tag_of[kind], tri) for kind, tri in sorted(result["faces"].items())]
    lines += ["$EndNodes", "$Elements", str(sum(len(tri) for _, tri in triangles) + len(result["tetrahedra"]))]
    k = 0
    for tag, tri in triangles:
        for a, b, c in tri.tolist():
            k += 1
            lines.append(f"{k} 2 2 {tag} {tag} {a + 1} {b + 1} {c + 1}")
    for (a, b, c, d), region in zip(result["tetrahedra"].tolist(), result["regions"].tolist()):
        k += 1
        lines.append(f"{k} 4 2 {region} {region} {a + 1} {b + 1} {c + 1} {d + 1}")
    lines += ["$EndElements", ""]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    return path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--record", required=True, help="the grown polycrystal's mesh record (its JSON)")
    parser.add_argument("--out", required=True)
    a = parser.parse_args(argv)
    record = json.loads(Path(a.record).read_text(encoding="utf-8"))
    result = polycrystal_mesh(record)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    name = Path(a.record).stem
    path = write_polycrystal_gmsh(out / f"{name}.msh", result)
    from crystal_meshes import ten_node_count
    summary = {"name": name, "vertices": int(len(result["vertices"])), "tetrahedra": int(len(result["tetrahedra"])),
               "nodes_quadratic": ten_node_count(result["tetrahedra"]), "attempts": result["attempts"],
               "regularization": result["regularization"], "gmsh_version": result["gmsh_version"],
               "generator": "python/srcd/meshes/polycrystal_meshes.py", "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    (out / f"{name}.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("vertices", "tetrahedra", "nodes_quadratic")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
