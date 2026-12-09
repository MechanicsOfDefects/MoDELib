"""Writes include/SRCD/SRCDReactionGraph.h, the C++ table of the reduced reaction graph, from the declaration
(declaration.py, PR 2): every edge with the kind of its firing rate, every deposit as an integer coefficient times a
named amount on a state entry (the physical deposits and the ledger columns of sec:ledger), and every amount with what
it is. The right-hand side (include/SRCD/SRCDRightHandSide.h) assembles eq:walker-space from this table, so the C++
cannot drift from the declaration: the validation of PR 5 writes the header again and requires it unchanged.

    python python/srcd/network/write_reaction_graph.py [--check]

Standard library only. The order of the edges is the declaration's; within one entry of one edge the terms are in
the order their equation writes them (eq:coal-cp: 2 q/n + 2 m_bar^2), the only entry with two terms.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from network import declaration as d  # noqa: E402

ROOT = HERE.parents[2]
HEADER = ROOT / "include" / "SRCD" / "SRCDReactionGraph.h"

SPECIES = [m for m, _ in d.MOBILE]
FAMILIES = [k for k, _ in d.FAMILIES]
ENTRIES = d.state_entries()
PROCESSES = ["P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9", "P10", "P11", "P12", "P13", "P14", "P15", "Jmin"]
ROLES = ["internal", "source", "sink", "auxiliary"]

#: The amount kinds, with the symbol each is declared by (declaration.py) and what it is (tab:reduced-walk).
AMOUNT_KINDS = [
    ("one", "one", "1"),
    ("nucleationSize", "m_nuc", "m^nuc of the habit (eq:nuc)"),
    ("nucleationSizeSquared", "m_nuc_squared", "(m^nuc)^2"),
    ("captureSecondMoment", "q_capture", "2 varsigma_k(m) |m^m| m_bar Delta^{1/2} + |m^m|^2 (eq:q-FP, P7)"),
    ("emissionSecondMoment", "q_emission", "2 chi_k m_em + 1 (eq:q-FP, P8)"),
    ("secondMomentPerCluster", "q_over_n", "q_k / n_k = Delta m_bar^2 (eq:S-LL)"),
    ("networkContent", "content_LN", "m_bar Delta^{p_LN} (eq:S-LN-gen)"),
    ("networkSecondMoment", "q_LN", "Delta m_bar^2 Delta^{2 p_LN} (eq:S-LN-gen)"),
    ("networkPerimeter", "perimeter_LN", "c_rho_N 2 pi R_k Delta^{p_LN/2 - 1/8} / Omega (eq:S-perim, eq:rhoN)"),
    ("networkExcess", "network_excess", "rho_N - s rho_N^0(T) (eq:rhoN, eq:rhoN0-T, eq:rhoN0-group)"),
    ("networkDensitySquared", "network_density_squared", "rho_N^2 (eq:rhoN-rad)"),
    ("gatedNumber", "theta_n", "Theta^(0) n_k beyond or below a gate (eq:gate)"),
    ("gatedContent", "theta_c", "Theta^(1) c_k"),
    ("gatedSecondMoment", "theta_q", "Theta^(2) q_k"),
    ("meanSize", "mbar", "c_k / n_k"),
    ("meanSizeSquared", "mbar_squared", "(c_k / n_k)^2"),
    ("lowerBound", "m_min", "m^min_k (eq:bin-def)"),
    ("lowerBoundSquared", "m_min_squared", "(m^min_k)^2"),
]
SYMBOL_KIND = {symbol: name for name, symbol, _ in AMOUNT_KINDS}
#: The gates of tab:reduced-walk: col and bcol the collapse gates of eq:mstar (P12), gb the boundary gate m_gb(x) (P14),
#: van and dis the dissolution sizes m_van and m_dis,k (P15, below), rem the removal size m_rem = 2 (P15, below).
# The gates' enumerators carry the prefix "gate": "collapse", "dissolution" and "removal" also name rate kinds.
GATES = [("gateNone", ""), ("gateCollapse", "col"), ("gateCollapse", "bcol"), ("gateBoundary", "gb"),
         ("gateDissolution", "van"), ("gateDissolution", "dis"), ("gateRemoval", "rem")]
GATE_KIND = {symbol: name for name, symbol in GATES if symbol}
#: The order of the terms of one entry, as their equation writes them (only eq:coal-cp's q_cp has two).
TERM_ORDER = {"q_over_n": 0, "mbar_squared": 1}

RATE_KINDS = [
    ("annihilation", "P1: beta^{v,m} c^v c^m (eq:rates)"),
    ("clustering", "P2: 1/2 beta^{i,i} (c^i)^2 or beta^{i,2i} c^i c^2i (eq:rates)"),
    ("dissociation", "P3: alpha^+_j c^j (eq:dissoc)"),
    ("production", "P4: G epsilon f_m"),
    ("nucleation", "P5: G epsilon_k(T) / m^nuc_k (eq:nuc, eq:eps-T, eq:cascade-fraction-specimen)"),
    ("homogeneousNucleation", "P6: w_k R_{j,j'} (eq:Rnuc, eq:homnuc)"),
    ("capture", "P7: S_k Z_{k,m} Dbar^m c^m (eq:growth)"),
    ("emission", "P8: the family's emission (eq:ceq, eq:SvL; eq:S-em-moments for the pyramid and bipyramid)"),
    ("loopCoalescence", "P9: nu_LL phi_LL n_k, times 1 - omega_c for cf (eq:avrami, eq:coal, eq:omega-c)"),
    ("networkAbsorption", "P10: nu_LN phi_LN n_k (eq:avrami, eq:coal)"),
    ("networkRecovery", "P10: k^rec_rho_N times the excess (eq:rhoN)"),
    ("networkRadiationRecovery", "P10: y_rho_N v_ex,N times rho_N^2 (eq:vexN, eq:rhoN-rad)"),
    ("networkSink", "P11: Z_{N,m} A_N(p^m) rho_N Dbar^m c^m (eq:KL)"),
    ("networkEmission", "P11: Z_{N,v} A_N(p^v) rho_N Dbar^v c^v_th (eq:SvL)"),
    ("collapse", "P12: nu_col, nu_bcol at the gate (eq:basal-chain, eq:nu-col)"),
    ("basalCoalescence", "P12: omega_c nu_LL phi_LL n_cf (eq:coal-cp)"),
    ("boundarySink", "P13: Dbar^m k^2_gb c^m (sec:surrogate)"),
    ("boundaryEmission", "P13: Dbar^v k^2_gb c^v_th (eq:bc)"),
    ("boundaryLoss", "P14: v_ex,k / R_k (eq:gate-removal, eq:boundary-traffic)"),
    ("dissolution", "P15: nu_van (loops), nu_dis,k (eq:gate-dissolution-basal)"),
    ("removal", "P15: max[0, nu_rem,k - nu_van] (eq:gate-removal-vacancy-loops)"),
    ("lowerBoundFlux", "J^min_k (eq:S-Jmin)"),
]


def amount_key(symbol: str) -> tuple:
    """(kind, family, species, gate, habit) of a declared symbol such as q_capture[a1,2i] or theta_c[sfp,col]."""
    match = re.fullmatch(r"([a-zA-Z_]+?)(?:\[([^\]]*)\])?", symbol)
    base, arguments = match.group(1), match.group(2)
    kind = SYMBOL_KIND[base]
    family, species, gate, habit = -1, -1, "", ""
    parts = arguments.split(",") if arguments else []
    if base in ("m_nuc", "m_nuc_squared"):
        habit = parts[0]
    elif parts:
        family = FAMILIES.index(parts[0])
        if len(parts) > 1:
            if parts[1] in SPECIES:
                species = SPECIES.index(parts[1])
            else:
                gate = parts[1]
    return kind, family, species, gate, habit


def rate_key(edge: d.Edge) -> tuple:
    """(rate kind, family, receiver, species, species2) of an edge, from its process, label, tail and head."""
    tail, head, p, label = edge.tail, edge.head, edge.process, edge.label
    fam = lambda name: FAMILIES.index(name) if name in FAMILIES else -1          # noqa: E731
    spe = lambda name: SPECIES.index(name) if name in SPECIES else -1            # noqa: E731
    if p == "P1":
        return "annihilation", -1, -1, spe(tail[1]), -1
    if p == "P2":
        return "clustering", -1, -1, spe(tail[0]), spe(tail[1])
    if p == "P3":
        return "dissociation", -1, -1, spe(tail[0]), -1
    if p == "P4":
        return "production", -1, -1, spe(head[0]), -1
    if p == "P5":
        return "nucleation", fam(head[0]), -1, -1, -1
    if p == "P6":
        return "homogeneousNucleation", fam(head[0]), -1, spe(tail[0]), spe(tail[1])
    if p == "P7":
        return "capture", fam(tail[1]), -1, spe(tail[0]), -1
    if p == "P8":
        return "emission", fam(tail[0]), -1, -1, -1
    if p == "P9":
        return "loopCoalescence", fam(tail[0]), -1, -1, -1
    if p == "P10":
        if tail[0] == d.NETWORK:
            return ("networkRadiationRecovery" if label.endswith("_radiation_recovery") else "networkRecovery"), -1, -1, -1, -1
        return "networkAbsorption", fam(tail[0]), -1, -1, -1
    if p == "P11":
        if tail[0] == d.NETWORK:
            return "networkEmission", -1, -1, spe("v"), -1
        return "networkSink", -1, -1, spe(tail[0]), -1
    if p == "P12":
        if len(tail) == 2:
            return "basalCoalescence", fam(tail[0]), fam(head[0]), -1, -1
        return "collapse", fam(tail[0]), fam(head[0]), -1, -1
    if p == "P13":
        if tail[0] == d.BOUNDARY:
            return "boundaryEmission", -1, -1, spe("v"), -1
        return "boundarySink", -1, -1, spe(tail[0]), -1
    if p == "P14":
        return "boundaryLoss", fam(tail[0]), -1, -1, -1
    if p == "P15":
        return ("removal" if label.endswith("_rem") else "dissolution"), fam(tail[0]), -1, -1, -1
    if p == "Jmin":
        return "lowerBoundFlux", fam(tail[0]), -1, -1, -1
    raise ValueError(f"{label}: no firing rate for process {p}")


def table() -> dict:
    """The edges, deposits and amounts in the order the header writes them."""
    edges = d.declare()
    amounts: list[str] = []
    deposits: list[tuple[int, int, int]] = []
    rows = []
    for e in edges:
        begin = len(deposits)
        column = e.column()
        # the physical deposits in the declaration's order (what an edge takes, then what it gives), then the ledger's
        # in the state's order: the order AIMMS's generated structure keeps, and so the order the inventory and ledger
        # sums are accumulated in (the derivative does not depend on it: an edge deposits once on an entry)
        physical = [entry for entry in e.deposits if entry in column]
        ledger = sorted((entry for entry in column if entry not in e.deposits), key=ENTRIES.index)
        for entry in physical + ledger:
            terms = sorted(column[entry].terms, key=lambda t: TERM_ORDER.get(re.sub(r"\[.*", "", t[0]), 0))
            for symbol, coefficient in terms:
                if coefficient.denominator != 1:
                    raise ValueError(f"{e.label}: a coefficient that is not an integer, {coefficient}")
                if symbol not in amounts:
                    amounts.append(symbol)
                deposits.append((ENTRIES.index(entry), amounts.index(symbol), int(coefficient)))
        rows.append((e, rate_key(e), begin, len(deposits) - begin))
    return {"edges": rows, "deposits": deposits, "amounts": amounts}


def cpp_string(s: str) -> str:
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def header_text() -> str:
    t = table()
    out = []
    w = out.append
    w("/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.")
    w(" *")
    w(" * MoDELib is distributed without any warranty under the")
    w(" * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.")
    w(" *")
    w(" * GENERATED by python/srcd/network/write_reaction_graph.py from python/srcd/network/declaration.py; never edit by")
    w(" * hand. The validation of PR 5 writes it again and requires it unchanged.")
    w(" */")
    w("")
    w("#ifndef model_SRCDReactionGraph_H_")
    w("#define model_SRCDReactionGraph_H_")
    w("")
    w("#include <array>")
    w("")
    w("namespace model")
    w("{")
    w("    /*! The reduced reaction graph of the manuscript (tab:rag-processes, tab:reduced-walk, sec:ledger) as a table:")
    w("     *  every edge with its firing-rate kind, the deposits of its column nu_e (an integer coefficient times a named")
    w("     *  amount on an entry of SRCDState, the ledger columns included), and every amount with what it is.")
    w("     */")
    w("    struct SRCDReactionGraph")
    w("    {")
    w("        enum Process {" + ",".join(p if p != "Jmin" else "Jmin" for p in PROCESSES) + ",processCount};")
    w("        enum Role {" + ",".join(ROLES) + "};")
    w("")
    w("        /*! What an edge fires at. */")
    w("        enum RateKind")
    w("        {")
    for name, doc in RATE_KINDS:
        w(f"            {name},   // {doc}")
    w("        };")
    w("")
    w("        /*! What an amount is. */")
    w("        enum AmountKind")
    w("        {")
    for name, symbol, doc in AMOUNT_KINDS:
        w(f"            {name},   // {symbol}: {doc}")
    w("        };")
    w("")
    w("        /*! The gate of a gated amount (tab:reduced-walk). */")
    w("        enum Gate {" + ",".join(dict.fromkeys(name for name, _ in GATES)) + "};")
    w("")
    w("        struct Amount")
    w("        {")
    w("            const char* name;   // as declared, e.g. theta_c[sfp,col]")
    w("            AmountKind kind;")
    w("            int family;         // -1 where none")
    w("            int species;        // -1 where none")
    w("            Gate gate;")
    w("            char habit;         // 'a' or 'c' for the nucleation sizes, 0 otherwise")
    w("        };")
    w("")
    w("        struct Deposit")
    w("        {")
    w("            int entry;          // the SRCDState index")
    w("            int amount;         // the index in amounts")
    w("            int coefficient;")
    w("        };")
    w("")
    w("        struct Edge")
    w("        {")
    w("            const char* label;")
    w("            Process process;")
    w("            Role role;")
    w("            RateKind rate;")
    w("            int family;         // the family of the edge (the donor of a P12 transfer), -1 where none")
    w("            int receiver;       // the receiving family of a P12 transfer, -1 where none")
    w("            int species;        // the mobile species (the partner of v for P1), -1 where none")
    w("            int species2;       // the second species of P2 and P6, -1 where none")
    w("            int depositBegin;")
    w("            int depositCount;")
    w("        };")
    w("")
    w(f"        static constexpr int edgeCount={len(t['edges'])};")
    w(f"        static constexpr int depositCount={len(t['deposits'])};")
    w(f"        static constexpr int amountCount={len(t['amounts'])};")
    w("")
    w("        static constexpr std::array<Amount,amountCount> amounts={{")
    for symbol in t["amounts"]:
        kind, family, species, gate, habit = amount_key(symbol)
        gate_kind = GATE_KIND[gate] if gate else "gateNone"
        habit_text = f"'{habit}'" if habit else "0"
        w(f"            {{{cpp_string(symbol)},{kind},{family},{species},{gate_kind},{habit_text}}},")
    w("        }};")
    w("")
    w("        static constexpr std::array<Deposit,depositCount> deposits={{")
    for entry, amount, coefficient in t["deposits"]:
        w(f"            {{{entry},{amount},{coefficient}}},   // {ENTRIES[entry]} += {coefficient} {t['amounts'][amount]}")
    w("        }};")
    w("")
    w("        static constexpr std::array<Edge,edgeCount> edges={{")
    for e, (rate, family, receiver, species, species2), begin, count in t["edges"]:
        process = "Jmin" if e.process == "Jmin" else e.process
        w(f"            {{{cpp_string(e.label)},{process},{e.role},{rate},{family},{receiver},{species},{species2},"
          f"{begin},{count}}},")
    w("        }};")
    w("    };")
    w("}")
    w("#endif")
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="exit 1 if the header differs from what would be written")
    arguments = parser.parse_args(argv)
    text = header_text()
    if arguments.check:
        current = HEADER.read_text(encoding="utf-8") if HEADER.is_file() else ""
        if current != text:
            print(f"{HEADER} differs from the declaration", file=sys.stderr)
            return 1
        return 0
    HEADER.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {HEADER}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
