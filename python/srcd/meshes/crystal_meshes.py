"""Meshes of a single crystal (the manuscript's sec:S-mesh, eq:mesh-size), written anew for MoDELib's SRCD module.

Two gradings of a cube [0, L]^3, the crystals of the reported runs (tab:zry2-crystal-size, sec:results-single-crystal):

* ``graded``: Gmsh (its Python wheel, run as a script, never linked) meshes the cube with first-order tetrahedra whose
  size is eq:mesh-size at the distance d to the nearest face, h_f out to n h_f, then saturating to h_inf over
  lambda = k delta:

      h(d) = h_f                                                (d <= n h_f)
      h(d) = h_f + (h_inf - h_f) (1 - exp(-(d - n h_f) / lambda))   (d > n h_f).

  d is exact (the minimum over the face planes), and the size is given to Gmsh by a callback. Gmsh delivers edges
  longer than the sizes asked, so the sizes are asked over a ratio r, starting at 1.32, and the delivered face size
  (the median mean edge of the tetrahedra whose centroid lies within h_f / 2 of a face) is measured; the cube is meshed
  again with r times the measured over h_f until the delivered h_f holds to 3 % (the manuscript), at most four meshes.
  Delaunay, Mesh.RandomSeed 0, one thread: reproducible on one platform with one Gmsh version (the pinned 4.15.2).

* ``tensor``: no Gmsh. Each axis has ``layer_elements`` spacings of h_f from each face, then spacings growing by the
  factor r up to h_inf while the two graded ends leave room for one more step between them; the middle is filled by
  the fewest equal spacings of at most min(r h_last, h_inf). Each box of the tensor grid is cut into six tetrahedra
  about its main diagonal (Kuhn's, conforming between boxes). The manuscript's 1500 nm cube: two spacings of 10 nm,
  the factor 1.35 up to 100 nm.

``write_gmsh`` writes the Gmsh 2.2 ASCII file that MoDELib's GmshReader reads (the region as both tags), and
``ten_node_count`` counts the vertices and unique edges (the nodes of the quadratic space).

    python crystal_meshes.py graded --size 100 --face 10 --layers 1 --far 28 --boundary-layer 33 --multiple 0.25 --out DIR
    python crystal_meshes.py tensor --size 1500 --face 10 --layers 2 --growth 1.35 --far 100 --out DIR
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

FIRST_RATIO = 1.32           # the delivered edge over the size asked, measured on Gmsh 4.15.2's Delaunay meshes
FACE_SIZE_TOLERANCE = 0.03   # the delivered h_f to 3 % (sec:S-mesh)
ATTEMPTS = 4
EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
#: Kuhn's six tetrahedra of a box about its main diagonal, corners numbered i + 2 j + 4 k.
KUHN = ((0, 1, 3, 7), (0, 3, 2, 7), (0, 2, 6, 7), (0, 6, 4, 7), (0, 4, 5, 7), (0, 5, 1, 7))


@dataclass(frozen=True)
class GradedCube:
    """eq:mesh-size on a cube of edge ``size_nm``."""
    size_nm: float
    face_size_nm: float = 10.0
    layer_elements: int = 4
    far_size_nm: float = 50.0
    boundary_layer_nm: float = 33.0
    lambda_multiple: float = 1.0
    mesh_seed: int = 0

    @property
    def plateau_nm(self) -> float:
        return float(self.layer_elements) * float(self.face_size_nm)

    @property
    def lambda_nm(self) -> float:
        return float(self.lambda_multiple) * float(self.boundary_layer_nm)

    def name(self) -> str:
        return (f"crystal_cube_{self.size_nm:g}nm_f{self.face_size_nm:g}_n{int(self.layer_elements)}_far"
                f"{self.far_size_nm:g}_d{self.boundary_layer_nm:g}_k{self.lambda_multiple:g}_seed{int(self.mesh_seed)}")


@dataclass(frozen=True)
class TensorCube:
    """The tensor grading of a cube of edge ``size_nm``."""
    size_nm: float
    face_size_nm: float = 10.0
    layer_elements: int = 2
    growth_factor: float = 1.35
    far_size_nm: float = 100.0

    def name(self) -> str:
        return (f"crystal_cube_{self.size_nm:g}nm_tensor_f{self.face_size_nm:g}_n{int(self.layer_elements)}_r"
                f"{self.growth_factor:g}_far{self.far_size_nm:g}_seed0")


def size_law(distance, cube: GradedCube) -> np.ndarray:
    """eq:mesh-size: the element size (nm) at the distance (nm) to the nearest face."""
    d = np.asarray(distance, dtype=float)
    hf = float(cube.face_size_nm)
    return hf + (float(cube.far_size_nm) - hf) * -np.expm1(-np.maximum(d - cube.plateau_nm, 0.0) / cube.lambda_nm)


def cube_faces(edge: float) -> list[np.ndarray]:
    """The cube's six faces, each with its normal (right-hand rule) pointing out."""
    L = float(edge)
    c = np.array([[0, 0, 0], [L, 0, 0], [L, L, 0], [0, L, 0], [0, 0, L], [L, 0, L], [L, L, L], [0, L, L]], dtype=float)
    return [c[list(f)] for f in ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (1, 2, 6, 5), (0, 4, 7, 3))]


def newell_normal(polygon: np.ndarray) -> np.ndarray:
    p, q = polygon, np.roll(polygon, -1, axis=0)
    return np.array([np.sum((p[:, 1] - q[:, 1]) * (p[:, 2] + q[:, 2])),
                     np.sum((p[:, 2] - q[:, 2]) * (p[:, 0] + q[:, 0])),
                     np.sum((p[:, 0] - q[:, 0]) * (p[:, 1] + q[:, 1]))])


def face_planes(faces) -> tuple[np.ndarray, np.ndarray]:
    """(unit outward normals, offsets): a point x lies inside when offsets - normals @ x >= 0."""
    normals, offsets = [], []
    for p in faces:
        n = newell_normal(np.asarray(p, dtype=float))
        n = n / np.linalg.norm(n)
        normals.append(n)
        offsets.append(float(np.dot(n, np.asarray(p, dtype=float).mean(axis=0))))
    return np.asarray(normals), np.asarray(offsets)


def face_distance(points, planes) -> np.ndarray:
    normals, offsets = planes
    return np.min(offsets[None, :] - np.asarray(points, dtype=float) @ normals.T, axis=1)


def ten_node_count(tetrahedra: np.ndarray) -> int:
    """The vertices and the unique edges of a first-order tetrahedral mesh: the nodes of the quadratic space."""
    pairs = np.sort(tetrahedra[:, [list(e) for e in EDGES]].reshape(-1, 2), axis=1)
    return int(len(np.unique(tetrahedra)) + len(np.unique(pairs, axis=0)))


def mean_edges(vertices, tetrahedra) -> np.ndarray:
    return np.mean([np.linalg.norm(vertices[tetrahedra[:, a]] - vertices[tetrahedra[:, b]], axis=1) for a, b in EDGES],
                   axis=0)


def delivered_face_size(vertices, tetrahedra, planes, face_size_nm: float) -> float:
    """The median mean edge of the tetrahedra whose centroid lies within h_f / 2 of a face."""
    distance = face_distance(vertices[tetrahedra].mean(axis=1), planes)
    return float(np.median(mean_edges(vertices, tetrahedra)[distance < 0.5 * face_size_nm]))


# ── the graded cube (Gmsh) ─────────────────────────────────────────────────────────────────────────────────────────
def _gmsh_graded(cube: GradedCube, faces, planes, ratio: float):
    """One Gmsh mesh with the sizes h(d) / ratio; returns (vertices, tetrahedra, Gmsh's version)."""
    import gmsh
    normals, offsets = planes
    hf, hinf = float(cube.face_size_nm), float(cube.far_size_nm)

    def callback(dim, tag, x, y, z, lc):
        d = float(np.min(offsets - normals @ np.array((x, y, z))))
        return float(size_law(max(d, 0.0), cube)) / ratio

    started_here = not gmsh.isInitialized()
    if started_here:
        gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)                 # Delaunay
        gmsh.option.setNumber("Mesh.RandomSeed", float(cube.mesh_seed))
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.model.add("crystal")
        scale = 1e-9 * float(np.ptp(np.concatenate(faces), axis=0).max())
        points, lines = {}, {}

        def point(v):
            key = tuple(np.round(np.asarray(v) / scale).astype(np.int64))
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

        surfaces = []
        for p in faces:
            tags = [point(v) for v in p]
            loop = gmsh.model.geo.addCurveLoop([line(tags[k], tags[(k + 1) % len(tags)]) for k in range(len(tags))])
            surfaces.append(gmsh.model.geo.addPlaneSurface([loop]))
        gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop(surfaces)])
        gmsh.model.geo.synchronize()
        for option, value in (("MeshSizeExtendFromBoundary", 0), ("MeshSizeFromPoints", 0), ("MeshSizeFromCurvature", 0),
                              ("MeshSizeMin", hf / ratio), ("MeshSizeMax", hinf / ratio)):
            gmsh.option.setNumber("Mesh." + option, value)
        gmsh.model.mesh.setSizeCallback(callback)
        gmsh.model.mesh.generate(3)
        tags, coordinates, _ = gmsh.model.mesh.getNodes()
        _, element_nodes = gmsh.model.mesh.getElementsByType(4)
        version = gmsh.__version__
    finally:
        gmsh.model.remove()
        if started_here:
            gmsh.finalize()
    tags = np.asarray(tags, dtype=np.int64)
    coordinates = np.asarray(coordinates, dtype=float).reshape(-1, 3)
    raw = np.asarray(element_nodes, dtype=np.int64).reshape(-1, 4)
    used = np.unique(raw)
    index = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    index[tags] = np.arange(len(tags))
    keep = index[used]
    renumber = np.full(len(tags), -1, dtype=np.int64)
    renumber[keep] = np.arange(len(keep))
    return coordinates[keep], renumber[index[raw]], version


def graded_cube_mesh(cube: GradedCube) -> dict:
    """The graded cube with its delivered face size held to 3 %: vertices, tetrahedra and the record of every mesh."""
    faces = cube_faces(cube.size_nm)
    planes = face_planes(faces)
    ratio, attempts = FIRST_RATIO, []
    for _ in range(ATTEMPTS):
        started = time.perf_counter()
        vertices, tetrahedra, version = _gmsh_graded(cube, faces, planes, ratio)
        delivered = delivered_face_size(vertices, tetrahedra, planes, cube.face_size_nm)
        attempts.append({"ratio_asked": float(ratio), "face_delivered_nm": delivered, "vertices": int(len(vertices)),
                         "tetrahedra": int(len(tetrahedra)), "wall_s": round(time.perf_counter() - started, 2)})
        if abs(delivered / cube.face_size_nm - 1.0) <= FACE_SIZE_TOLERANCE:
            break
        ratio = ratio * delivered / cube.face_size_nm
    return {"vertices": vertices, "tetrahedra": tetrahedra, "attempts": attempts, "gmsh_version": version,
            "face_delivered_nm": attempts[-1]["face_delivered_nm"]}


# ── the tensor cube ────────────────────────────────────────────────────────────────────────────────────────────────
def tensor_axis(cube: TensorCube) -> np.ndarray:
    """The node coordinates (nm) on each axis, symmetric about L / 2 (see the module docstring)."""
    L, hf, hinf, r = float(cube.size_nm), float(cube.face_size_nm), float(cube.far_size_nm), float(cube.growth_factor)
    steps = [hf] * int(cube.layer_elements)
    if 2.0 * sum(steps) > L:
        raise ValueError("the face layers of the tensor grading are thicker than the cube")
    while True:
        h = min(steps[-1] * r, hinf)
        if 2.0 * (sum(steps) + h) > L - min(h * r, hinf):
            break
        steps.append(h)
    end = np.concatenate([[0.0], np.cumsum(steps)])
    middle = L - 2.0 * end[-1]
    count = max(1, int(np.ceil(middle / min(steps[-1] * r, hinf) - 1e-9)))
    inner = end[-1] + middle * np.arange(1, count) / count
    return np.concatenate([end, inner, (L - end)[::-1]])


def tensor_cube_mesh(cube: TensorCube) -> dict:
    """The tensor grid, each box in Kuhn's six tetrahedra, each positively oriented."""
    axis = tensor_axis(cube)
    n = len(axis)
    x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
    vertices = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    index = np.arange(n ** 3).reshape(n, n, n)
    i, j, k = (a.ravel() for a in np.meshgrid(*(np.arange(n - 1),) * 3, indexing="ij"))
    corners = np.stack([index[i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1)] for c in range(8)], axis=1)
    tetrahedra = np.concatenate([corners[:, list(t)] for t in KUHN])
    a, b, c, d = (vertices[tetrahedra[:, m]] for m in range(4))
    flip = np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a)) < 0.0
    tetrahedra[flip] = tetrahedra[flip][:, [0, 2, 1, 3]]
    return {"vertices": vertices, "tetrahedra": tetrahedra.astype(np.int64), "axis": axis,
            "face_delivered_nm": float(np.diff(axis)[0])}


# ── files ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def write_gmsh(path, vertices, tetrahedra, regions=None) -> Path:
    """The Gmsh 2.2 ASCII file of a first-order tetrahedral mesh (the region as both tags; region 1 by default)."""
    path = Path(path)
    regions = np.ones(len(tetrahedra), dtype=np.int64) if regions is None else np.asarray(regions, dtype=np.int64)
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(len(vertices))]
    lines += [f"{i + 1} {x!r} {y!r} {z!r}" for i, (x, y, z) in enumerate(np.asarray(vertices, float).tolist())]
    lines += ["$EndNodes", "$Elements", str(len(tetrahedra))]
    lines += [f"{i + 1} 4 2 {r} {r} {a + 1} {b + 1} {c + 1} {d + 1}"
              for i, ((a, b, c, d), r) in enumerate(zip(np.asarray(tetrahedra).tolist(), regions.tolist()))]
    lines += ["$EndElements", ""]
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    return path


def write_mesh(result: dict, recipe, folder) -> Path:
    """The mesh file and its record (recipe, counts, delivered face size, every attempt, the file's SHA-256)."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    path = write_gmsh(folder / f"{recipe.name()}.msh", result["vertices"], result["tetrahedra"])
    record = {"name": recipe.name(), "kind": type(recipe).__name__, "recipe": asdict(recipe), "unit": "nm",
              "vertices": int(len(result["vertices"])), "tetrahedra": int(len(result["tetrahedra"])),
              "nodes_quadratic": ten_node_count(result["tetrahedra"]),
              "face_delivered_nm": result["face_delivered_nm"], "attempts": result.get("attempts"),
              "gmsh_version": result.get("gmsh_version", "none (tensor grid)"),
              "generator": "python/srcd/meshes/crystal_meshes.py",
              "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    (folder / f"{recipe.name()}.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    return path


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="grading", required=True)
    graded = sub.add_parser("graded")
    graded.add_argument("--size", type=float, required=True)
    graded.add_argument("--face", type=float, default=10.0)
    graded.add_argument("--layers", type=int, default=4)
    graded.add_argument("--far", type=float, default=50.0)
    graded.add_argument("--boundary-layer", type=float, default=33.0)
    graded.add_argument("--multiple", type=float, default=1.0)
    graded.add_argument("--seed", type=int, default=0)
    tensor = sub.add_parser("tensor")
    tensor.add_argument("--size", type=float, required=True)
    tensor.add_argument("--face", type=float, default=10.0)
    tensor.add_argument("--layers", type=int, default=2)
    tensor.add_argument("--growth", type=float, default=1.35)
    tensor.add_argument("--far", type=float, default=100.0)
    for p in (graded, tensor):
        p.add_argument("--out", required=True)
    a = parser.parse_args(argv)
    if a.grading == "graded":
        recipe = GradedCube(a.size, a.face, a.layers, a.far, a.boundary_layer, a.multiple, a.seed)
        result = graded_cube_mesh(recipe)
    else:
        recipe = TensorCube(a.size, a.face, a.layers, a.growth, a.far)
        result = tensor_cube_mesh(recipe)
    path = write_mesh(result, recipe, a.out)
    print(f"{path}: {len(result['vertices'])} vertices, {len(result['tetrahedra'])} tetrahedra, "
          f"{ten_node_count(result['tetrahedra'])} quadratic nodes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
