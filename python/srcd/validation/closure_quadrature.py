"""Quadrature of the log-normal, for benchmark B05 (the closure's closed forms against the distribution they close;
manuscript eq:lognormal-shape, eq:frac-moments, eq:gate). Written anew in NumPy for MoDELib (AIMMS's reference uses
SciPy's adaptive quadrature); nothing here reads MoDELib's or AIMMS's closure.

With x = ln n Gaussian of mean mu and standard deviation s, and z = (x - mu) / s standard normal,

    <n^a>             = int exp(a (mu + s z)) N(z) dz,
    Theta^(j)(m_theta) = int_{z_0}^inf exp(j s z) N(z) dz / int exp(j s z) N(z) dz,   z_0 = (ln m_theta - mu) / s,

each integrand as it stands (no closed form is used; the denominator of the gate is integrated too), by composite
Gauss-Legendre (20 nodes on each of 400 panels) over a window of 40 standard deviations about the weighted mean j s
(a s for the moments), outside which the integrand is below 1e-340 of its peak.
"""
from __future__ import annotations

import math

import numpy as np

NODES, WEIGHTS = np.polynomial.legendre.leggauss(20)
PANELS = 400
HALF_WINDOW = 40.0


def _integrate(function, lower: float, upper: float) -> float:
    if upper <= lower:
        return 0.0
    edges = np.linspace(lower, upper, PANELS + 1)
    half = 0.5 * (edges[1:] - edges[:-1])
    middle = 0.5 * (edges[1:] + edges[:-1])
    z = middle[:, None] + half[:, None] * NODES[None, :]
    return float(np.sum(half[:, None] * WEIGHTS[None, :] * function(z)))


def _normal(z):
    return np.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)


def parameters(mean_size: float, width: float) -> tuple[float, float]:
    """(mu, s) of the log-normal of mean size m_bar and width Delta = exp(s^2) (eq:lognormal)."""
    s2 = math.log(width)
    return math.log(mean_size) - 0.5 * s2, math.sqrt(s2)


def fractional_moment(mean_size: float, width: float, a: float) -> float:
    """<n^a>: the integrand exp(a (mu + s z)) N(z) integrated as it stands (no closed form used)."""
    mu, s = parameters(mean_size, width)
    centre = a * s       # where the integrand peaks: only the window is placed by it
    return _integrate(lambda z: np.exp(a * (mu + s * z)) * _normal(z), centre - HALF_WINDOW, centre + HALF_WINDOW)


def gate_above(mean_size: float, width: float, threshold: float, j: int) -> float:
    """Theta^(j): the j-th moment above the threshold over the whole j-th moment, both integrated as they stand."""
    mu, s = parameters(mean_size, width)
    centre = j * s
    z0 = (math.log(threshold) - mu) / s

    def weighted(z):
        return np.exp(j * s * z) * _normal(z)

    whole = _integrate(weighted, centre - HALF_WINDOW, centre + HALF_WINDOW)
    return _integrate(weighted, max(z0, centre - HALF_WINDOW), centre + HALF_WINDOW) / whole
