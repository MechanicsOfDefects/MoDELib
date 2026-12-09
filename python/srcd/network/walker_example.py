"""The graph walk of the manuscript's example (sec:S-walk, eq:walker-example-flux, eq:walker-example-rates).

Four vertices (v_1, v_2, i_1, i_2), five edges and two cascade sources. The rows of eq:walker are the sums of the
signed contributions nu_{e,x} J_e at each vertex (eq:walker); with u = (-1, -2, +1, +2), the internal edges e_1 to
e_3 have u^T nu_e = 0, and d/dt u^T c = G_i1 - G_v1 + J_4 - J_5. Both are computed here from the edges, and the
validation compares them with what the manuscript prints.
"""
from __future__ import annotations

from fractions import Fraction

VERTICES = ("v1", "v2", "i1", "i2")
WEIGHTS = {"v1": -1, "v2": -2, "i1": 1, "i2": 2}
#: label -> (tail, head, internal); a sink's head is the dislocation, which is no vertex.
EDGES = {
    "e1": (("v1", "i1"), (), True),   # recombination v_1 + i_1 -> nothing
    "e2": (("v1", "v1"), ("v2",), True),
    "e3": (("i1", "i1"), ("i2",), True),
    "e4": (("v1",), (), False),       # v_1 -> dislocation
    "e5": (("i1",), (), False),       # i_1 -> dislocation
}
SOURCES = {"G_v1": "v1", "G_i1": "i1"}


def stoichiometry() -> dict[str, dict[str, int]]:
    """nu_e: -1 per tail occurrence, +1 per head occurrence (eq:nu)."""
    nu = {}
    for label, (tail, head, _) in EDGES.items():
        column = {x: 0 for x in VERTICES}
        for x in tail:
            column[x] -= 1
        for x in head:
            column[x] += 1
        nu[label] = column
    return nu


def rows() -> dict[str, dict[str, int]]:
    """Each vertex's row of eq:walker: the coefficient of every J_e and G."""
    nu = stoichiometry()
    out = {}
    for x in VERTICES:
        row = {label: nu[label][x] for label in EDGES if nu[label][x]}
        for g, vertex in SOURCES.items():
            if vertex == x:
                row[g] = 1
        out[x] = row
    return out


def internal_balances() -> dict[str, int]:
    """u^T nu_e for each internal edge."""
    nu = stoichiometry()
    return {label: sum(WEIGHTS[x] * nu[label][x] for x in VERTICES) for label, (_, _, internal) in EDGES.items()
            if internal}


def content_rate() -> dict[str, Fraction]:
    """d/dt u^T c as coefficients of the J_e and G: sum_x u_x row_x."""
    total: dict[str, Fraction] = {}
    for x, row in rows().items():
        for term, coefficient in row.items():
            total[term] = total.get(term, 0) + WEIGHTS[x] * coefficient
    return {term: c for term, c in total.items() if c}


#: What eq:walker-example-rates and the sentence after it print.
PRINTED_ROWS = {"v1": {"G_v1": 1, "e1": -1, "e2": -2, "e4": -1}, "v2": {"e2": 1},
                "i1": {"G_i1": 1, "e1": -1, "e3": -2, "e5": -1}, "i2": {"e3": 1}}
PRINTED_CONTENT_RATE = {"G_i1": 1, "G_v1": -1, "e4": 1, "e5": -1}
