#!/usr/bin/env python3
"""Gather the findings for the manuscript from the validations' case files (the migration plan, PR 13).

Every pull request of the SRCD migration records in its case file (python/srcd/validation/cases/prNN.yaml) the details
the manuscript does not give or gives otherwise (`findings`) and the printed values a validation holds as expected
failures with their measured values (`expected_failures`). This script writes them, in the order of the pull requests,
into findings_for_the_manuscript.md beside it, for the author. It reads only the case files; run it again after a case
file changes (a test holds the document to them: `--check`).

    python3 gather_findings.py [--check]
"""
import argparse
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
OUT = HERE / "findings_for_the_manuscript.md"


def text(s: str) -> str:
    return " ".join(str(s).split())


def document() -> str:
    lines = ["# Findings for the manuscript", "",
             "Gathered by `python/srcd/validation/gather_findings.py` from the case files of the SRCD migration "
             "(`python/srcd/validation/cases/prNN.yaml`); do not edit by hand. Each pull request records the details the "
             "manuscript (`Zr_SRCD_v7.tex`) does not give or gives otherwise, and the printed values its validation holds "
             "as expected failures, with what AIMMS's record gives. Labels are the manuscript's.", ""]
    for path in sorted(HERE.glob("cases/pr[0-9][0-9].yaml")):
        case = yaml.safe_load(path.read_text(encoding="utf-8"))
        findings = case.get("findings") or []
        expected = case.get("expected_failures") or {}
        if not findings and not expected:
            continue
        number = int(path.stem[2:])
        lines += [f"## PR {number}: {text(case.get('title', ''))}", ""]
        items = findings.items() if isinstance(findings, dict) else ((None, f) for f in findings)
        for key, f in items:
            for entry in (f if isinstance(f, list) else [f]):
                if isinstance(entry, dict):  # a record: its finding, named by what it is about
                    about = ", ".join(f"{k} `{v}`" for k, v in entry.items() if k != "finding" and not isinstance(v, (dict, list)))
                    body = text(entry.get("finding", "")) + (f" ({about})" if about else "")
                else:
                    body = text(entry)
                lines.append(f"- {key}: {body}" if key else f"- {body}")
        if expected:
            if findings:
                lines.append("")
            lines += ["Printed values held as expected failures (the check, then what was measured):", ""]
            seen = {}
            for check, reason in expected.items():
                seen.setdefault(text(reason), []).append(check)
            for reason, checks in seen.items():
                lines.append(f"- {', '.join(f'`{c}`' for c in checks)}: {reason}")
        lines.append("")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--check", action="store_true", help="fail if the document is not what the case files give")
    arguments = parser.parse_args()
    wanted = document()
    if arguments.check:
        if not OUT.exists() or OUT.read_text(encoding="utf-8") != wanted:
            print(f"{OUT.name} is not what the case files give: run gather_findings.py", file=sys.stderr)
            return 1
        return 0
    OUT.write_text(wanted, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
