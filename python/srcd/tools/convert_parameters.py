#!/usr/bin/env python3
"""Write an SRCD parameter file of MoDELib (``Library/SRCD/*.txt``) from an AIMMS run's parameter record.

The file is written once from the record and never edited by hand (migration plan, ``sec:mig-parameters``). It holds

* the kernels' inputs in SI, as the record's ``kernel_inputs_si`` gives them (every value in its shortest form that
  reads back as the same double, so that MoDELib's ``TextFileParser`` reads the record's value exactly);
* the specimen's conditions, as the run's ``provenance.json`` gives them (``network_density_multiplier`` = s of
  ``eq:rhoN0-group`` and ``prismatic_cascade_partition`` = epsilon_{a,g} of ``eq:cascade-fraction-specimen``), with
  the specimen fit they came from;
* the closure settings of ``specimen_fit.json``;
* in its header, the SHA-256 of every file it was written from.

The JSON record is copied beside the file (``<stem>.parameters_used.json``), so that a test can check the quantities
MoDELib's reader derives against AIMMS's ``derived_by_the_kernels``.

Usage::

    python convert_parameters.py RUN_DIRECTORY OUTPUT.txt

Standard library only; it imports nothing of AIMMS.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

#: The specimen conditions copied from the run's provenance (``conditions`` of the march).
SPECIMEN_CONDITIONS = ("network_density_multiplier", "prismatic_cascade_partition", "trap_site_density_m3",
                       "grain_boundary_sink_strength_m2")

#: The four entries AIMMS's resolver takes from its trial file in every stage-m run. They are structural (equal
#: shares and a tie), not fitted values; they are the reason the record says ``provisional``.
STRUCTURAL_TRIAL_ENTRIES = ("epsilon_a_shares", "epsilon_a_v", "epsilon_a_v_shares", "homogeneous_nucleation_shares")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def number(value) -> str:
    """A value as text that reads back as the same double: Python's shortest round-trip form."""
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    raise TypeError(f"not a number: {value!r}")


def find_condition(document, name: str):
    """The value of ``name`` wherever the run's provenance holds it (the first one found, depth first)."""
    if isinstance(document, dict):
        if name in document and not isinstance(document[name], (dict, list)):
            return document[name]
        for item in document.values():
            found = find_condition(item, name)
            if found is not None:
                return found
    elif isinstance(document, list):
        for item in document:
            found = find_condition(item, name)
            if found is not None:
                return found
    return None


def check_record(record: dict) -> None:
    """Refuse a record whose resolver took anything but the structural entries from its trial file, or that left a
    fitted value at its trial midpoint."""
    provenance = record["provenance"]
    extra = sorted(set(provenance.get("from_trial_file", [])) - set(STRUCTURAL_TRIAL_ENTRIES))
    if extra:
        raise ValueError(f"the record takes non-structural entries from AIMMS's trial file: {extra}")
    if record.get("constraint_violations"):
        raise ValueError(f"the record has constraint violations: {record['constraint_violations']}")


def convert(run: Path, output: Path) -> None:
    record_path = run / "parameters_used.json"
    provenance_path = run / "provenance.json"
    specimen_path = run / "specimen_fit.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    specimen = json.loads(specimen_path.read_text(encoding="utf-8"))
    check_record(record)

    lines = [
        "######################################",
        "# SRCD parameters of Zircaloy-2 (Harte et al. 2017's specimen) at 573 K",
        "# Written by python/srcd/tools/convert_parameters.py; never edit by hand.",
        f"# Run: {run.name}",
        f"# SHA-256 parameters_used.json: {sha256(record_path)}",
        f"# SHA-256 provenance.json:      {sha256(provenance_path)}",
        f"# SHA-256 specimen_fit.json:    {sha256(specimen_path)}",
        f"# Specimen fit: {specimen.get('fit_path', '').replace(chr(92), '/').split('/runs/')[-1]} "
        f"(SHA-256 {specimen.get('fit_sha256', '')})",
        "# The record says 'provisional' because AIMMS resolves the stage-m set as overrides of its trial table;",
        "# every fitted value is an override, and the trial file gives only the structural entries",
        "# " + ", ".join(STRUCTURAL_TRIAL_ENTRIES) + ".",
        "",
        "######################################",
        "# KERNEL INPUTS (SI; energies in eV), kernel_inputs_si of the record",
    ]
    for name, value in record["kernel_inputs_si"].items():
        lines.append(f"{name}={number(value)};")

    lines += ["", "######################################", "# SPECIMEN CONDITIONS (provenance.json of the run)"]
    for name in SPECIMEN_CONDITIONS:
        value = find_condition(provenance, name)
        if value is None:
            raise ValueError(f"the run's provenance has no {name}")
        lines.append(f"{name}={number(float(value))};")

    lines += ["", "######################################", "# CLOSURE (specimen_fit.json of the run)"]
    for name, value in specimen["closure"].items():
        lines.append(f"{name}={value if isinstance(value, str) else number(value)};")

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    # Only the parameter record is kept beside the file: the specimen fit names a path on the author's machine, and
    # all it contributes (the specimen's values, the closure) is in the file with its SHA-256.
    shutil.copyfile(record_path, output.with_name(output.stem + ".parameters_used.json"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("run", type=Path, help="an AIMMS run directory (parameters_used.json, provenance.json, "
                                               "specimen_fit.json)")
    parser.add_argument("output", type=Path, help="the parameter file to write, e.g. Library/SRCD/<name>.txt")
    arguments = parser.parse_args()
    convert(arguments.run, arguments.output)


if __name__ == "__main__":
    main()
