#!/usr/bin/env python3
"""Run one SRCD case and write its record (migration plan, sec:mig-scripts).

A case is an executable of the SRCD module with its arguments. The record, ``record.json`` in the case's folder,
holds what a run needs to be reproduced: the MoDELib commit and whether the tree was dirty, the SHA-256 of the
parameter file and of every other input, the machine, the command and the wall time.

So far the cases are the kernel checks of the pull requests (``validate_pr.py`` calls :func:`run_case`); the
simulation folder of ``SRCDomp`` and ``--resume`` come with the march (PR 9).

Usage::

    python3 run_srcd.py --case-file CASE.yaml --out DIR [--build BUILD_DIR]

where CASE.yaml names ``executable`` (relative to the build folder), ``arguments`` (``{root}``, ``{out}`` and
``{build}`` are replaced) and ``inputs`` (files relative to the repository, hashed into the record).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_environment() -> dict | None:
    """The environment that lets git find this checkout when its ``.git`` file names a Windows path and git runs in
    WSL (a worktree made on Windows, built in WSL): ``gitdir: D:/x`` is read as ``/mnt/d/x``."""
    dot_git = ROOT / ".git"
    if not dot_git.is_file():
        return None
    text = dot_git.read_text(encoding="utf-8").strip()
    if not text.startswith("gitdir:"):
        return None
    gitdir = text.split(":", 1)[1].strip()
    if Path(gitdir).exists() or len(gitdir) < 3 or gitdir[1] != ":":
        return None
    translated = f"/mnt/{gitdir[0].lower()}{gitdir[2:]}"
    if not Path(translated).exists():
        return None
    return {**os.environ, "GIT_DIR": translated, "GIT_WORK_TREE": str(ROOT)}


def git(*arguments: str) -> str:
    try:
        return subprocess.run(["git", "-C", str(ROOT), *arguments], check=True, capture_output=True, text=True,
                              env=git_environment()).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def modelib_state() -> dict:
    return {"commit": git("rev-parse", "HEAD"), "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(git("status", "--porcelain", "--untracked-files=no"))}


def machine() -> dict:
    return {"system": platform.system(), "release": platform.release(), "machine": platform.machine(),
            "processor": platform.processor(), "cpu_count": os.cpu_count(), "python": sys.version.split()[0]}


def run_case(command: list[str], out: Path, inputs: dict[str, Path]) -> dict:
    """Run ``command`` and write ``record.json`` into ``out``; raise if the command fails."""
    out.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    result = subprocess.run([str(c) for c in command], capture_output=True, text=True)
    wall = time.perf_counter() - started
    (out / "stdout.txt").write_text(result.stdout, encoding="utf-8", newline="\n")
    (out / "stderr.txt").write_text(result.stderr, encoding="utf-8", newline="\n")
    record = {"written": datetime.now(timezone.utc).isoformat(timespec="seconds"),
              "modelib": modelib_state(), "machine": machine(), "command": [str(c) for c in command],
              "inputs": {name: {"path": str(path), "sha256": sha256(path)} for name, path in inputs.items()},
              "wall_time_s": wall, "return_code": result.returncode}
    (out / "record.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    if result.returncode != 0:
        raise RuntimeError(f"{command[0]} failed ({result.returncode}): {result.stderr.strip()}")
    return record


def main() -> None:
    import yaml

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--case-file", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    arguments = parser.parse_args()
    case = yaml.safe_load(arguments.case_file.read_text(encoding="utf-8"))
    fill = {"root": str(ROOT), "out": str(arguments.out), "build": str(arguments.build)}
    command = [str(arguments.build / case["executable"])] + [a.format(**fill) for a in case.get("arguments", [])]
    inputs = {name: ROOT / path for name, path in case.get("inputs", {}).items()}
    run_case(command, arguments.out, inputs)


if __name__ == "__main__":
    main()
