"""The comparison rules of the SRCD migration (migration plan, sec:mig-validation).

V1, the manuscript: a value printed with k significant figures is reproduced when the computed value rounds to it at
k figures; a value the manuscript does not print is held to the criterion the manuscript or AIMMS's benchmark states.
V2, AIMMS: discrete outcomes exactly; pointwise kernels within the change of AIMMS's own result when one of its inputs
moves by one ulp (measured on AIMMS and carried in the bundle); solves within s_A + s_M. A value that does not
reproduce is reported with its measured value; neither the criterion nor the value is changed.

A check that does not pass for a reason a case file states (a misprint of the manuscript, a finding) is a strict
expected failure: it is reported as failing with its measured value and its reason and does not fail the report; if it
passes, it fails the report (the reason no longer holds and the case file must be changed).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


@dataclass
class Check:
    """One comparison: what was compared, under which rule, with what result."""
    name: str
    rule: str
    passed: bool | None          # None: not evaluated
    measured: str = ""
    expected: str = ""
    label: str = ""              # the manuscript label or the benchmark
    note: str = ""
    expected_failure: str = ""   # the reason, when the case file declares that this check does not pass

    def __post_init__(self):
        if self.passed is not None:
            self.passed = bool(self.passed)

    def as_dict(self) -> dict:
        return {"name": self.name, "rule": self.rule, "passed": self.passed, "measured": self.measured,
                "expected": self.expected, "label": self.label, "note": self.note,
                "expected_failure": self.expected_failure}

    @property
    def counts_as_failed(self) -> bool:
        """A failure not declared, or a declared failure that passes (strict)."""
        if self.expected_failure:
            return self.passed is True
        return self.passed is False


@dataclass
class Report:
    pr: int
    checks: list[Check] = field(default_factory=list)

    def add(self, check: Check) -> Check:
        self.checks.append(check)
        return check

    @property
    def failed(self) -> list[Check]:
        return [c for c in self.checks if c.counts_as_failed]

    @property
    def passed(self) -> bool:
        return not self.failed


def significant_figures(printed: str) -> int:
    """The significant figures of a printed number ("0.120" -> 3, "2.3281e-29" -> 5, "8.5e-15" -> 2)."""
    mantissa = printed.strip().lstrip("+-").lower().split("e")[0]
    digits = mantissa.replace(".", "").lstrip("0")
    if not digits:
        raise ValueError(f"no significant figure in {printed!r}")
    return len(digits)


def rounds_to(value: float, printed: str) -> bool:
    """V1: the value rounds to the printed number at the printed number of significant figures."""
    k = significant_figures(printed)
    return float(f"{value:.{k - 1}e}") == float(f"{float(printed):.{k - 1}e}")


def v1_printed(report: Report, name: str, value: float, printed: str, label: str, note: str = "") -> Check:
    return report.add(Check(name, f"V1: rounds to the printed value at {significant_figures(printed)} figures",
                            rounds_to(value, printed), repr(float(value)), printed, label, note))


def v1_relative(report: Report, name: str, value: float, expected: float, digits: int, label: str,
                note: str = "") -> Check:
    """V1 for a value a benchmark holds to a number of digits: |value - expected| <= 0.5 10^(1 - digits) |expected|."""
    bound = 0.5 * 10.0 ** (1 - digits) * abs(expected)
    return report.add(Check(name, f"V1: {digits} digits", abs(value - expected) <= bound, repr(float(value)),
                            repr(expected), label, note))


def v2_pointwise(report: Report, name: str, modelib, aimms, one_ulp_change, label: str = "") -> Check:
    """V2 for a pointwise kernel: |M - A| within AIMMS's one-ulp change, never below one ulp of A (an entry AIMMS's
    perturbation does not move, such as an exact zero, is compared to its own ulp)."""
    m, a, change = (np.asarray(x, dtype=float) for x in (modelib, aimms, one_ulp_change))
    tolerance = np.maximum(change, np.spacing(np.abs(a)))
    difference = np.abs(m - a)
    passed = bool(np.all(difference <= tolerance))
    worst = float(np.max(difference / tolerance)) if difference.size else 0.0
    return report.add(Check(name, "V2: within AIMMS's one-ulp change", passed,
                            f"max |M-A| / tolerance = {worst:.3g} over {difference.size} values",
                            "<= 1", label))


def v2_exact(report: Report, name: str, modelib, aimms, label: str = "") -> Check:
    m, a = np.asarray(modelib), np.asarray(aimms)
    passed = m.shape == a.shape and bool(np.array_equal(m, a))
    return report.add(Check(name, "V2: exact", passed, f"{int(np.sum(m != a)) if m.shape == a.shape else 'shape'} "
                            f"of {a.size} differ", "0 differ", label))


def expect_failure(check: Check, reason: str) -> Check:
    """Declare a check a strict expected failure (its reason from the case file)."""
    check.expected_failure = " ".join(reason.split())
    return check


def not_evaluated(report: Report, name: str, label: str, reason: str) -> Check:
    return report.add(Check(name, "not evaluated", None, label=label, note=reason))


def markdown(report: Report, header: list[str]) -> str:
    def verdict(c: Check) -> str:
        if c.expected_failure:
            return "**PASS, expected to fail**" if c.passed else "fails, expected"
        return {True: "pass", False: "**FAIL**", None: "not evaluated"}[c.passed]

    lines = list(header) + ["", f"**{'PASS' if report.passed else 'FAIL'}**: "
                            f"{sum(c.passed is True and not c.expected_failure for c in report.checks)} passed, "
                            f"{len(report.failed)} failed, "
                            f"{sum(bool(c.expected_failure) and c.passed is False for c in report.checks)} expected "
                            f"failures, {sum(c.passed is None for c in report.checks)} not evaluated.", "",
                            "| Check | Label | Rule | Measured | Expected | Verdict | Note |",
                            "|---|---|---|---|---|---|---|"]
    for c in report.checks:
        note = c.note + (("; " if c.note else "") + "expected failure: " + c.expected_failure if c.expected_failure else "")
        cells = [c.name, c.label, c.rule, c.measured, c.expected, verdict(c), note]
        lines.append("| " + " | ".join(x.replace("|", "\\|") for x in cells) + " |")
    return "\n".join(lines) + "\n"


def finite(value: float) -> bool:
    return math.isfinite(value)
