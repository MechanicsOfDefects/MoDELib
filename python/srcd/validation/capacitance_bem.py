#!/usr/bin/env python3
# Copied verbatim (but for this header) from the zircaloy SRCD manuscript's figures/capacitance_bem.py, as
# synced into AIMMS at commit 908940e (docs/development_plans/spatial_CD_for_zircaloy/source/figures/), the
# boundary-element computation of the capacitances C_sfp and C_sfbp (manuscript eq:Csfp, eq:Csfbp; AIMMS's B07).
# Declared in include/SRCD/COPIED_FROM_AIMMS.md. validate_pr.py (PR 3) imports its functions.
"""
capacitance_bem.py
==================

Electrostatic capacitance of the stacking-fault pyramid (SFP, c_sfp) and
stacking-fault bipyramid (SFBP, c_sfbp) of alpha-Zr, Eqs. (Csfp) and (Csfbp)
of the manuscript, by a boundary-element (BEM) solution of the first-kind
integral equation

    int_{dP} sigma(y) / |x - y| dA_y = 1      for x on the surface dP,

    C = int_{dP} sigma dA                      (units with 4 pi eps0 = 1),

so that C is a length and the diffusion-limited capture rate of a perfectly
absorbing body is 4 pi D C c_inf (see the text around Eq. (C.7)).

Discretization (as stated in the manuscript):
  * piecewise-constant sigma on flat triangles, obtained by uniform n x n
    subdivision of every face;
  * collocation at the triangle centroids;
  * analytic self-terms (exact integral of 1/r over a flat triangle for a
    point in its plane); off-diagonal terms by 7-point Gauss (Dunavant)
    quadrature;
  * the capacitance converges as C(n) = C_inf + A/n because sigma is singular
    along edges and at vertices, and C_inf is obtained by a linear fit of C
    against 1/n over the finest meshes.

Geometry (hcp, base edge L = 1):
  * SFP: equilateral base of edge L along <11-20>, three {10-11} faces inclined
    at tan(phi) = 2c/(sqrt3 a); apex at h = (c/3a) L above the base centroid.
  * SFBP: two such pyramids joined at the base (six faces, no base face).
Benchmarks: unit cube (C = 0.66068) and regular tetrahedron of unit edge,
for which reference BEM values are given by F.H. Read, COMPEL 23 (2004)
572-578, doi:10.1108/03321640410510758.

Usage:  python3 capacitance_bem.py [--ca 1.59251] [--nmax 32]
"""

import argparse
import numpy as np

# ------------------------------------------------------------------ quadrature
# Dunavant degree-5, 7-point rule on the reference triangle (barycentric)
_a1, _b1 = 0.059715871789770, 0.470142064105115
_a2, _b2 = 0.797426985353087, 0.101286507323456
QP = np.array([[1/3, 1/3, 1/3],
               [_a1, _b1, _b1], [_b1, _a1, _b1], [_b1, _b1, _a1],
               [_a2, _b2, _b2], [_b2, _a2, _b2], [_b2, _b2, _a2]])
QW = np.array([0.225,
               0.132394152788506, 0.132394152788506, 0.132394152788506,
               0.125939180544827, 0.125939180544827, 0.125939180544827])


# ------------------------------------------------------------------ geometry
def subdivide(tri, n):
    """Split triangle (3x3 array of vertices) into n*n congruent triangles."""
    A, B, C = tri
    P = lambda i, j: A + (B - A) * i / n + (C - A) * j / n
    out = []
    for i in range(n):
        for j in range(n - i):
            out.append([P(i, j), P(i + 1, j), P(i, j + 1)])
            if i + j < n - 1:
                out.append([P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)])
    return out


def pyramid_faces(ca, double=False):
    """Faces of the SFP (or SFBP if double) with base edge 1."""
    A = np.array([0.0, 0.0, 0.0])
    B = np.array([1.0, 0.0, 0.0])
    C = np.array([0.5, np.sqrt(3) / 2, 0.0])
    G = (A + B + C) / 3
    h = ca / 3.0                         # apex height h = (c/3a) L
    P = G + [0, 0, h]
    faces = [[A, B, P], [B, C, P], [C, A, P]]
    if double:
        Q = G - [0, 0, h]
        faces += [[B, A, Q], [C, B, Q], [A, C, Q]]
    else:
        faces += [[A, C, B]]             # basal face
    return [np.array(f) for f in faces]


def tetra_faces():
    """Regular tetrahedron of unit edge."""
    A = np.array([0.0, 0.0, 0.0])
    B = np.array([1.0, 0.0, 0.0])
    C = np.array([0.5, np.sqrt(3) / 2, 0.0])
    P = np.array([0.5, np.sqrt(3) / 6, np.sqrt(2 / 3)])
    return [np.array(f) for f in ([A, B, P], [B, C, P], [C, A, P], [A, C, B])]


def cube_faces():
    """Unit cube, each square face split into two triangles."""
    v = np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float)
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1),
             (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    faces = []
    for a, b, c, d in quads:
        faces += [v[[a, b, c]], v[[a, c, d]]]
    return faces


def mesh(faces, n):
    return np.array([t for f in faces for t in subdivide(f, n)])


# ------------------------------------------------------------------ BEM
def self_integral(tri, P):
    """Exact int_T dA/|y-P| for P inside the plane of the flat triangle T."""
    total = 0.0
    for k in range(3):
        V1, V2 = tri[k], tri[(k + 1) % 3]
        e = V2 - V1
        le = np.linalg.norm(e)
        t = e / le
        s1 = np.dot(V1 - P, t)
        s2 = np.dot(V2 - P, t)
        d = np.linalg.norm((V1 - P) - s1 * t)   # distance from P to edge line
        R1 = np.linalg.norm(V1 - P)
        R2 = np.linalg.norm(V2 - P)
        if d > 1e-14:
            total += d * np.log((R2 + s2) / (R1 + s1))
    return total


def capacitance(tris):
    N = len(tris)
    cent = tris.mean(axis=1)
    e1 = tris[:, 1] - tris[:, 0]
    e2 = tris[:, 2] - tris[:, 0]
    area = 0.5 * np.linalg.norm(np.cross(e1, e2), axis=1)
    qpts = np.einsum("qk,nkd->nqd", QP, tris)            # (N, 7, 3)
    qw = area[:, None] * QW[None, :]                     # (N, 7)
    M = np.empty((N, N))
    chunk = max(1, 2_000_000 // (N * 7))
    for i0 in range(0, N, chunk):
        x = cent[i0:i0 + chunk]                          # (c, 3)
        r = np.linalg.norm(x[:, None, None, :] - qpts[None], axis=-1)
        with np.errstate(divide="ignore"):   # diagonal replaced below
            M[i0:i0 + chunk] = (qw[None] / r).sum(axis=-1)
    for i in range(N):                                   # analytic self-terms
        M[i, i] = self_integral(tris[i], cent[i])
    sigma = np.linalg.solve(M, np.ones(N))
    return float(sigma @ area)


def extrapolate(faces, ns, label):
    Cs = []
    for n in ns:
        tris = mesh(faces, n)
        Cs.append(capacitance(tris))
        print(f"  {label:12s} n = {n:3d}  N = {len(tris):5d}  C = {Cs[-1]:.5f}")
    x = 1.0 / np.array(ns[-3:], float)
    A, Cinf = np.polyfit(x, np.array(Cs[-3:]), 1)
    print(f"  {label:12s} extrapolated (linear in 1/n, finest 3): C = {Cinf:.4f}")
    return Cinf, Cs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ca", type=float, default=1.59251, help="c/a of the hcp lattice")
    ap.add_argument("--nmax", type=int, default=32, help="finest subdivision of a face")
    args = ap.parse_args()

    print("Benchmarks")
    ns = [n for n in (8, 12, 16, 20, 24, 28, 32) if n <= args.nmax]
    extrapolate(cube_faces(), [n for n in ns if n <= 20] or ns[:3], "cube")
    extrapolate(tetra_faces(), ns, "tetrahedron")

    print(f"Zr pyramid and bipyramid, c/a = {args.ca}")
    phi = np.degrees(np.arctan(2 * args.ca / np.sqrt(3)))
    print(f"  face angle phi = {phi:.2f} deg, apex height h/L = {args.ca/3:.4f}")
    Csfp, _ = extrapolate(pyramid_faces(args.ca), ns, "SFP")
    Csfbp, _ = extrapolate(pyramid_faces(args.ca, double=True),
                           [n for n in ns if n <= 28] or ns[:3], "SFBP")
    print(f"\n  C_sfp/L  = {Csfp:.3f}   ->  4 pi C/L = {4*np.pi*Csfp:.2f}")
    print(f"  C_sfbp/L = {Csfbp:.3f}   ->  4 pi C/L = {4*np.pi*Csfbp:.2f}")


if __name__ == "__main__":
    main()
