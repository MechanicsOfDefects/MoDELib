"""The reduced reaction graph of the zircaloy SRCD model, declared from the manuscript (migration plan, PR 2).

The graph is read from the manuscript's tables and nothing else of AIMMS: the vertices and the state of
``tab:S-state``, the process classes of ``tab:rag-processes`` (P1 to P15) and the deposits of
``tab:reduced-walk``. The edges of the mobile block (P1 to P4, P11, P13) are those of ``tab:rag-processes`` with the
mobile set of ``tab:S-mobile``; those of the immobile block (P5 to P10, P12, P14, P15, J^min) follow
``tab:reduced-walk``. A few edges are defined by an equation outside the two tables (the network's recovery,
``eq:rhoN`` and ``eq:rhoN-rad``; the thermal vacancy emission of the network, ``eq:SvL``, and of a grain boundary,
``eq:bc``): each is declared with that equation as its source and marked ``outside_tables``, so that the report can
say which edges the tables alone do not give.

An edge is a tail and a head (multisets of vertices) and its deposits per firing on the state's entries (the
stoichiometric column nu_e of ``eq:nu``). A deposit's amount is a linear combination of named amounts with integer
coefficients (``Amount``): ``one`` and the closure's symbols (``m_nuc[a]``, ``q_capture[a1,v]``,
``theta_n[sfp,col]``, ...), each named after the manuscript's quantity.

The ledger columns are not declared edge by edge: they follow from the inventories of ``eq:inventories``
(``sec:ledger``) by one rule, written in ``ledger_deposits``. The signed content of an edge is
u^T nu_e (``eq:walker``), with u the host weight; an edge between immobile and mobile vertices only (an internal edge)
conserves it, which ``check_internal_conservation`` tests (benchmark B03).
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction

#: The mobile species of tab:S-mobile with their signed content m^m (vacancy -1).
MOBILE = (("v", -1), ("i", 1), ("2i", 2), ("3i", 3))
#: The ten families of tab:cd-families, with their polarity pi_k (+1 interstitial, -1 vacancy).
FAMILIES = (("a1", 1), ("a2", 1), ("a3", 1), ("a1v", -1), ("a2v", -1), ("a3v", -1),
            ("sfp", -1), ("sfbp", -1), ("cf", -1), ("cp", -1))
#: F_L (eq:rhoN, line "of which F_L = F minus the pyramid and bipyramid are the eight loop families").
LOOP_FAMILIES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "cf", "cp")
#: F^v_L (eq:gate-removal-vacancy-loops).
VACANCY_LOOP_FAMILIES = ("a1v", "a2v", "a3v", "cf", "cp")
#: The families a cascade nucleates (tab:rag-general, class 9; eq:nuc): the prismatic loops of both characters and
#: the pyramid and bipyramid. The basal loops cf and cp form only through the basal chain (eq:basal-chain).
CASCADE_FAMILIES = ("a1", "a2", "a3", "a1v", "a2v", "a3v", "sfp", "sfbp")
#: The basal chain (eq:basal-chain, P12): collapse sfp -> cf, sfbp -> cp, and coalescence cf + cf -> cp.
COLLAPSES = (("sfp", "cf", "col"), ("sfbp", "cp", "bcol"))
#: The basal families' dissolution gate (eq:gate-dissolution-basal).
DISSOLVING_COMPACT = ("sfp", "sfbp")
#: The largest mobile cluster of each polarity, M_+ = 3 and M_- = 1 (tab:S-mobile).
LARGEST_MOBILE = {1: 3, -1: 1}
#: The reservoirs that are not state: the cascade (a source), the network and a grain boundary (sinks).
CASCADE, NETWORK, BOUNDARY = "cascade", "network", "boundary"
RESERVOIRS = (CASCADE, NETWORK, BOUNDARY)

POLARITY = dict(FAMILIES)
CONTENT = dict(MOBILE)
NAME_OF_CONTENT = {content: name for name, content in MOBILE}


def species_of_polarity(polarity: int) -> list[str]:
    return [name for name, content in MOBILE if (content > 0) == (polarity > 0)]


def monomer(polarity: int) -> str:
    return "i" if polarity > 0 else "v"


# ---------------------------------------------------------------------------------------------------------------------
# The state (tab:S-state; sec:ledger)
# ---------------------------------------------------------------------------------------------------------------------
ACCUMULATORS = ("production_v", "recombination_v", "sink_v", "production_i", "recombination_i", "sink_i")
BOUNDARY_LEDGERS = ("boundary_loops_v", "boundary_loops_i")


def state_entries() -> list[str]:
    """The 43 entries of tab:S-state, block by block, in the table's order."""
    family_names = [name for name, _ in FAMILIES]
    return ([f"c_{m}" for m, _ in MOBILE] + [f"n_{k}" for k in family_names] + [f"c_{k}" for k in family_names]
            + [f"q_{k}" for k in family_names] + ["rho_N"] + list(ACCUMULATORS) + list(BOUNDARY_LEDGERS))


def state_blocks() -> dict[str, tuple[int, int]]:
    """Each block of tab:S-state as [first, last) indices."""
    sizes = (("mobile_species", 4), ("number_of_clusters", 10), ("stored_defects", 10), ("second_moment", 10),
             ("network", 1), ("accumulators", 6), ("boundary_ledgers", 2))
    blocks, start = {}, 0
    for name, size in sizes:
        blocks[name] = (start, start + size)
        start += size
    return blocks


UNKNOWN_COUNT = 35   # eq:Neq: four mobile concentrations, 30 moments, one network density


def host_weights() -> dict[str, int]:
    """u of eq:walker on the state: the signed content of each entry (+ interstitial, - vacancy); 0 elsewhere."""
    weights = {entry: 0 for entry in state_entries()}
    for m, content in MOBILE:
        weights[f"c_{m}"] = content
    for k, polarity in FAMILIES:
        weights[f"c_{k}"] = polarity
    return weights


def ledger_weights() -> dict[str, dict[str, int]]:
    """The two inventories of eq:inventories written as rows that every edge must leave unchanged:
    I_tot - production_i + recombination_i + sink_i + boundary_loops_i, and the same for V."""
    rows = {}
    for polarity, x in ((-1, "v"), (1, "i")):
        row = {entry: 0 for entry in state_entries()}
        for m, content in MOBILE:
            if (content > 0) == (polarity > 0):
                row[f"c_{m}"] = abs(content)
        for k, p in FAMILIES:
            if p == polarity:
                row[f"c_{k}"] = 1
        row[f"production_{x}"] = -1
        row[f"recombination_{x}"] = 1
        row[f"sink_{x}"] = 1
        row[f"boundary_loops_{x}"] = 1
        rows[x] = row
    return rows


# ---------------------------------------------------------------------------------------------------------------------
# Amounts
# ---------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Amount:
    """A linear combination sum_s coefficient_s * s of named amounts, with integer (or rational) coefficients."""
    terms: tuple[tuple[str, Fraction], ...] = ()

    @staticmethod
    def of(symbol: str, coefficient=1) -> "Amount":
        return Amount(((symbol, Fraction(coefficient)),)) if coefficient else Amount()

    @staticmethod
    def from_dict(d: dict) -> "Amount":
        return Amount(tuple(sorted((s, Fraction(c)) for s, c in d.items() if c != 0)))

    def as_dict(self) -> dict[str, Fraction]:
        return dict(self.terms)

    def __add__(self, other: "Amount") -> "Amount":
        d = Counter(self.as_dict())
        for s, c in other.terms:
            d[s] = d.get(s, 0) + c
        return Amount.from_dict(dict(d))

    def __neg__(self) -> "Amount":
        return Amount(tuple((s, -c) for s, c in self.terms))

    def __sub__(self, other: "Amount") -> "Amount":
        return self + (-other)

    def scaled(self, factor) -> "Amount":
        return Amount.from_dict({s: c * Fraction(factor) for s, c in self.terms})

    def __bool__(self) -> bool:
        return bool(self.terms)

    def __str__(self) -> str:
        if not self.terms:
            return "0"
        return " ".join(f"{'+' if c > 0 else '-'}{'' if abs(c) == 1 else abs(c)}{s}" for s, c in self.terms)


ONE = "one"


def one(coefficient=1) -> Amount:
    return Amount.of(ONE, coefficient)


# ---------------------------------------------------------------------------------------------------------------------
# Edges
# ---------------------------------------------------------------------------------------------------------------------
@dataclass
class Edge:
    label: str
    process: str                    # P1 .. P15, J_min
    tail: tuple[str, ...]
    head: tuple[str, ...]
    deposits: dict[str, Amount]     # the physical entries only; the ledger columns are derived
    source: str                     # the manuscript label the edge is read from
    outside_tables: bool = False    # True when tab:rag-processes and tab:reduced-walk alone do not give it
    note: str = ""
    ledger: dict[str, Amount] = field(default_factory=dict)

    @property
    def role(self) -> str:
        """internal (no reservoir), source (a reservoir in the tail), sink (one in the head), auxiliary (a
        reservoir on both sides, the network's own evolution)."""
        in_tail = any(v in RESERVOIRS for v in self.tail)
        in_head = any(v in RESERVOIRS for v in self.head)
        if in_tail and in_head:
            return "auxiliary"
        return "source" if in_tail else "sink" if in_head else "internal"

    def column(self) -> dict[str, Amount]:
        """nu_e on every entry: the physical deposits and the ledger's."""
        column = dict(self.deposits)
        for entry, amount in self.ledger.items():
            column[entry] = column.get(entry, Amount()) + amount
        return {e: a for e, a in column.items() if a}


def _add(deposits: dict[str, Amount], entry: str, amount: Amount) -> None:
    deposits[entry] = deposits.get(entry, Amount()) + amount
    if not deposits[entry]:
        del deposits[entry]


def moments(k: str, n: Amount, c: Amount, q: Amount) -> dict[str, Amount]:
    d: dict[str, Amount] = {}
    for prefix, amount in (("n", n), ("c", c), ("q", q)):
        if amount:
            _add(d, f"{prefix}_{k}", amount)
    return d


def gated(k: str, gate: str, sign: int) -> dict[str, Amount]:
    """sign * Theta^(j)_k(m_gate) {n, c, q}_j (tab:reduced-walk, P12, P14, P15): the moment j of the family's part
    beyond (or below) the gate."""
    return moments(k, Amount.of(f"theta_n[{k},{gate}]", sign), Amount.of(f"theta_c[{k},{gate}]", sign),
                   Amount.of(f"theta_q[{k},{gate}]", sign))


def declare(p7_literal: bool = False) -> list[Edge]:
    """Every edge, process class by process class.

    ``p7_literal``: tab:reduced-walk prints P7's deposit on the captured species as "-|m^m| on m". Read as the
    concentration of m, a capture of 2i or 3i would remove two or three clusters for the |m^m| defects the family
    gains, and u^T nu_e would not vanish; the declaration therefore removes one cluster of m (|m^m| defects of
    content), and the literal reading is kept only to show the finding (``check_internal_conservation`` fails on it).
    """
    edges: list[Edge] = []
    family_names = [k for k, _ in FAMILIES]

    # P1: recombination i_1 + v_1 and cross-polarity annihilation i_j + v_j' among the mobile species
    # (tab:rag-processes); with M_- = 1 the partner is v_1, and the survivor keeps the larger partner's polarity.
    for m, content in MOBILE:
        if content > 0:
            head = () if content == 1 else (NAME_OF_CONTENT[content - 1],)
            d = {"c_v": one(-1), f"c_{m}": one(-1)}
            if head:
                _add(d, f"c_{head[0]}", one(1))
            edges.append(Edge(f"P1_v_{m}", "P1", ("v", m), head, d, "tab:rag-processes"))

    # P2: same-polarity clustering among the mobile species, j + j' <= M_pol (tab:rag-processes); M_- = 1 leaves
    # none for vacancies.
    for polarity in (1, -1):
        names = species_of_polarity(polarity)
        for a, m in enumerate(names):
            for m2 in names[a:]:
                total = abs(CONTENT[m]) + abs(CONTENT[m2])
                if total <= LARGEST_MOBILE[polarity]:
                    product = NAME_OF_CONTENT[polarity * total]
                    d: dict[str, Amount] = {}
                    _add(d, f"c_{m}", one(-1))
                    _add(d, f"c_{m2}", one(-1))
                    _add(d, f"c_{product}", one(1))
                    edges.append(Edge(f"P2_{m}_{m2}", "P2", (m, m2), (product,), d, "tab:rag-processes"))

    # P3: thermal dissociation of a mobile cluster into a monomer and the cluster one smaller (eq:dissoc).
    for m, content in MOBILE:
        if abs(content) >= 2:
            rest = NAME_OF_CONTENT[content - (1 if content > 0 else -1)]
            mono = monomer(content)
            d = {}
            _add(d, f"c_{m}", one(-1))
            _add(d, f"c_{mono}", one(1))
            _add(d, f"c_{rest}", one(1))
            edges.append(Edge(f"P3_{m}", "P3", (m,), tuple(sorted((mono, rest), key=lambda s: abs(CONTENT[s]))), d,
                              "tab:rag-processes"))

    # P4: cascade production into each mobile species (G epsilon f_m).
    for m, _ in MOBILE:
        edges.append(Edge(f"P4_cascade_{m}", "P4", (CASCADE,), (m,), {f"c_{m}": one(1)}, "tab:rag-processes"))

    # P5: cascade nucleation, deposit (1, m^nuc_k, (m^nuc_k)^2) (tab:reduced-walk, eq:nuc); the prismatic families
    # take m^nuc_a, the pyramid and bipyramid m^nuc_c.
    for k in CASCADE_FAMILIES:
        group = "c" if k in ("sfp", "sfbp") else "a"
        edges.append(Edge(f"P5_cascade_{k}", "P5", (CASCADE,), (k,),
                          moments(k, one(1), Amount.of(f"m_nuc[{group}]"), Amount.of(f"m_nuc_squared[{group}]")),
                          "tab:reduced-walk"))

    # P6: homogeneous loop nucleation {i_j, i_j'} -> a_k for j + j' > M_+ (tab:reduced-walk), deposit
    # (1, j + j', (j + j')^2) and -1 on each partner; the pair (3, 3) is omitted (text after eq:dissoc).
    interstitials = species_of_polarity(1)
    for a, m in enumerate(interstitials):
        for m2 in interstitials[a:]:
            total = CONTENT[m] + CONTENT[m2]
            if total > LARGEST_MOBILE[1] and not (m == "3i" and m2 == "3i"):
                for k in ("a1", "a2", "a3"):
                    # the partners, then the loop (the order of AIMMS's structure, in which the sums accumulate)
                    d: dict[str, Amount] = {}
                    _add(d, f"c_{m}", one(-1))
                    _add(d, f"c_{m2}", one(-1))
                    for entry, amount in moments(k, one(1), one(total), one(total * total)).items():
                        _add(d, entry, amount)
                    edges.append(Edge(f"P6_{m}_{m2}_{k}", "P6", (m, m2), (k,), d, "tab:reduced-walk"))

    # P7: capture of each mobile species m at each family k (tab:reduced-walk): (0, s_k(m)|m^m|, q_capture) on k,
    # -|m^m| on m; s_k(m) = +1 for a species of the family's character.
    for k, polarity in FAMILIES:
        for m, content in MOBILE:
            sign = 1 if (content > 0) == (polarity > 0) else -1
            # the captured species, then the family (AIMMS's order)
            d = {f"c_{m}": one(-abs(content) if p7_literal else -1)}
            for entry, amount in moments(k, Amount(), one(sign * abs(content)),
                                         Amount.of(f"q_capture[{k},{m}]")).items():
                _add(d, entry, amount)
            edges.append(Edge(f"P7_{k}_{m}", "P7", (m, k), (k,), d, "tab:reduced-walk",
                              note="" if p7_literal else "one cluster of m removed: -|m^m| read as content"))

    # P8: thermal vacancy emission k -> k + v_1 (tab:reduced-walk): (0, pi_k, q_emission) on k, +1 on v_1.
    for k, polarity in FAMILIES:
        d = moments(k, Amount(), one(polarity), Amount.of(f"q_emission[{k}]"))
        _add(d, "c_v", one(1))
        edges.append(Edge(f"P8_{k}", "P8", (k,), (k, "v"), d, "tab:reduced-walk"))

    # P9: loop-loop coalescence {k, k} -> k on F_L (tab:reduced-walk, eq:coal): (-1, 0, +Delta mbar^2).
    for k in LOOP_FAMILIES:
        edges.append(Edge(f"P9_{k}", "P9", (k, k), (k,), moments(k, one(-1), Amount(), Amount.of(f"q_over_n[{k}]")),
                          "tab:reduced-walk"))

    # P10: loop-network coalescence k -> rho_N on F_L (tab:reduced-walk, eq:coal, eq:rhoN).
    for k in LOOP_FAMILIES:
        d = moments(k, one(-1), Amount.of(f"content_LN[{k}]", -1), Amount.of(f"q_LN[{k}]", -1))
        _add(d, "rho_N", Amount.of(f"perimeter_LN[{k}]"))
        edges.append(Edge(f"P10_{k}", "P10", (k,), (NETWORK,), d, "tab:reduced-walk"))
    # ... and the network's recovery (eq:rhoN, thermal; eq:rhoN-rad, by irradiation), outside the tables.
    edges.append(Edge("P10_network_recovery", "P10", (NETWORK,), (NETWORK,),
                      {"rho_N": Amount.of("network_excess", -1)}, "eq:rhoN", True,
                      "k_rec (rho_N - rho_N^0)"))
    edges.append(Edge("P10_network_radiation_recovery", "P10", (NETWORK,), (NETWORK,),
                      {"rho_N": Amount.of("network_density_squared", -1)}, "eq:rhoN-rad", True,
                      "y_rho rho_N^2 v_ex,N"))

    # P11: absorption of each mobile species at the network (tab:rag-processes, eq:KL) ...
    for m, content in MOBILE:
        edges.append(Edge(f"P11_network_{m}", "P11", (m,), (NETWORK,), {f"c_{m}": one(-1)}, "tab:rag-processes"))
    # ... and its thermal vacancy emission (eq:SvL), outside the tables.
    edges.append(Edge("P11_network_vacancy_emission", "P11", (NETWORK,), ("v",), {"c_v": one(1)}, "eq:SvL", True,
                      "the network term of S_vL"))

    # P12: the basal chain (tab:reduced-walk, eq:basal-chain, eq:coal-cp).
    for k, k2, gate in COLLAPSES:
        # moment by moment, the tail's then the head's (AIMMS's order)
        tail, head = gated(k, gate, -1), gated(k2, gate, 1)
        d = {}
        for prefix in ("n", "c", "q"):
            _add(d, f"{prefix}_{k}", tail[f"{prefix}_{k}"])
            amount = head[f"{prefix}_{k2}"]
            _add(d, f"{prefix}_{k2}", Amount(tuple((s.replace(f"[{k2},", f"[{k},"), c) for s, c in amount.terms)))
        edges.append(Edge(f"P12_collapse_{k}_{k2}", "P12", (k,), (k2,), d, "tab:reduced-walk",
                          note="Theta^(j) of the tail moved to the head"))
    d = moments("cf", one(-2), Amount.of("mbar[cf]", -2), Amount.of("q_over_n[cf]", -2))
    for entry, amount in moments("cp", one(1), Amount.of("mbar[cf]", 2),
                                 Amount.of("q_over_n[cf]", 2) + Amount.of("mbar_squared[cf]", 2)).items():
        _add(d, entry, amount)
    edges.append(Edge("P12_coalescence_cf_cf_cp", "P12", ("cf", "cf"), ("cp",), d, "eq:coal-cp",
                      note="per firing at rate omega_c nu_LL phi_LL n_cf (tab:reduced-walk gives Theta for collapse "
                           "only; the coalescence's deposits are eq:coal-cp's)"))

    # P13: absorption of each mobile species at a grain boundary (tab:rag-processes; eq:bc) ...
    for m, content in MOBILE:
        edges.append(Edge(f"P13_boundary_{m}", "P13", (m,), (BOUNDARY,), {f"c_{m}": one(-1)}, "tab:rag-processes"))
    # ... and, in the mean field, its thermal vacancy emission: the boundary holds c^v at c^v_th (eq:bc).
    edges.append(Edge("P13_boundary_vacancy_emission", "P13", (BOUNDARY,), ("v",), {"c_v": one(1)}, "eq:bc", True,
                      "the mean-field reading of eq:bc's thermal vacancy fraction"))

    # P14: size-gated absorption of loops at a grain boundary on F_L (tab:reduced-walk, eq:gate-removal).
    for k in LOOP_FAMILIES:
        edges.append(Edge(f"P14_{k}", "P14", (k,), (BOUNDARY,), gated(k, "gb", -1), "tab:reduced-walk"))

    # P15: dissolution below m_van on F_L, of the pyramid and bipyramid below m_dis, and removal of vacancy loops
    # below m_rem (tab:reduced-walk): the content returns to the monomer of the family's polarity.
    def returned(k: str, gate: str) -> dict[str, Amount]:
        d = gated(k, gate, -1)
        _add(d, f"c_{monomer(POLARITY[k])}", Amount.of(f"theta_c[{k},{gate}]"))
        return d

    for k in LOOP_FAMILIES:
        edges.append(Edge(f"P15_{k}", "P15", (k,), (monomer(POLARITY[k]),), returned(k, "van"), "tab:reduced-walk",
                          note="'content returned to the mobile species', read as the monomer of its polarity"))
    for k in DISSOLVING_COMPACT:
        edges.append(Edge(f"P15_{k}", "P15", (k,), ("v",), returned(k, "dis"), "tab:reduced-walk"))
    for k in VACANCY_LOOP_FAMILIES:
        edges.append(Edge(f"P15_{k}_rem", "P15", (k,), ("v",), returned(k, "rem"), "tab:reduced-walk"))

    # J^min: the flux through each family's lower bound (tab:reduced-walk): (-1, -m_min, -m_min^2), the content to
    # the monomer of its polarity.
    for k in family_names:
        d = moments(k, one(-1), Amount.of(f"m_min[{k}]", -1), Amount.of(f"m_min_squared[{k}]", -1))
        _add(d, f"c_{monomer(POLARITY[k])}", Amount.of(f"m_min[{k}]"))
        edges.append(Edge(f"Jmin_{k}", "Jmin", (k,), (monomer(POLARITY[k]),), d, "tab:reduced-walk"))

    if not p7_literal:
        for edge in edges:
            edge.ledger = ledger_deposits(edge)
    return edges


# ---------------------------------------------------------------------------------------------------------------------
# The ledger rule (sec:ledger, eq:inventories) and the conservation law (eq:walker, B03)
# ---------------------------------------------------------------------------------------------------------------------
def inventory_changes(edge: Edge) -> tuple[Amount, Amount]:
    """(Delta I, Delta V): the change of the interstitial and vacancy inventories of eq:inventories in one firing."""
    weights = ledger_weights()
    changes = []
    for x in ("i", "v"):
        total = Amount()
        for entry, amount in edge.deposits.items():
            w = weights[x].get(entry, 0)
            if w and entry.startswith("c_"):
                total = total + amount.scaled(w)
        changes.append(total)
    return changes[0], changes[1]


def ledger_deposits(edge: Edge) -> dict[str, Amount]:
    """The ledger column of an edge, by the reservoir it crosses (sec:ledger):

    * from the cascade: production_x += Delta X;
    * at the network or a grain boundary: sink_x -= Delta X, except a loop family absorbed at a grain boundary (P14),
      whose content goes to boundary_loops_x (eq:gate-removal); the thermal emission of a sink is a negative sink;
    * internal: Delta I = Delta V (the edge conserves u^T c), and the pairs annihilated are booked as recombination
      of both polarities, -Delta I each.
    """
    delta_i, delta_v = inventory_changes(edge)
    ledger: dict[str, Amount] = {}
    role = edge.role
    if role == "internal":
        if delta_i != delta_v:
            raise ValueError(f"{edge.label}: an internal edge changes u^T c by {delta_i - delta_v}")
        if delta_i:
            ledger["recombination_i"] = -delta_i
            ledger["recombination_v"] = -delta_v
    elif role == "source" and CASCADE in edge.tail:
        for x, delta in (("i", delta_i), ("v", delta_v)):
            if delta:
                ledger[f"production_{x}"] = delta
    elif role in ("source", "sink"):
        boundary_loop = BOUNDARY in edge.head and any(v in POLARITY for v in edge.tail)
        for x, delta in (("i", delta_i), ("v", delta_v)):
            if delta:
                ledger[f"{'boundary_loops' if boundary_loop else 'sink'}_{x}"] = -delta
    elif delta_i or delta_v:
        raise ValueError(f"{edge.label}: an auxiliary edge changes an inventory")
    return ledger


def host_balance(edge: Edge) -> Amount:
    """u^T nu_e on the physical entries."""
    u = host_weights()
    total = Amount()
    for entry, amount in edge.deposits.items():
        if u.get(entry):
            total = total + amount.scaled(u[entry])
    return total


def ledger_balance(edge: Edge) -> dict[str, Amount]:
    """Each ledger row times the full column; zero when the edge closes the books."""
    column = edge.column()
    out = {}
    for x, row in ledger_weights().items():
        total = Amount()
        for entry, amount in column.items():
            if row.get(entry):
                total = total + amount.scaled(row[entry])
        out[x] = total
    return out


def check_internal_conservation(edges: list[Edge]) -> list[str]:
    """The internal edges whose u^T nu_e is not zero (B03); empty when the law holds."""
    return [e.label for e in edges if e.role == "internal" and host_balance(e)]


def counts_by_process(edges: list[Edge]) -> dict[str, int]:
    return dict(Counter(e.process for e in edges))
