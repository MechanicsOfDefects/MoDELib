#!/usr/bin/env python3
"""Extract the states of AIMMS's runs that PR 5's V2 evaluates (migration plan, sec:mig-validation): material points
the model actually reached, beside the random states.

From each march run (its ``checkpoints/checkpoint_NNNNN.arrows``, one row of 43 nodal columns, and its ``mesh.npz``
with each node's distance to the nearest absorbing face) the nodal states at the checkpoints ``CHECKPOINTS`` and, at
each, the nodes ``node_choice`` picks: the node on a face nearest the center of the face, and the nodes whose distances
are nearest the quantiles ``DISTANCE_QUANTILES`` of the free nodes' distances. From the march run and the mean-field run
the volume means of ``trajectory.npz`` at every snapshot. The output is an ``.npz`` (states, distances, labels and the
SHA-256 of every file read); it is written outside the repository and read by ``kinetics_requests.py``.

Needs pyarrow (the AIMMS environment has it); the run files are read only.

Usage::

    python extract_run_states.py --run RUN_DIR [--run RUN_DIR ...] --out FILE.npz
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np

CHECKPOINTS = (4, 7, 10, 12, 14, 18)          # doses 1e-3, 0.1, 1, 5, 14.5 and 30 dpa (the last checkpoint)
DISTANCE_QUANTILES = (0.01, 0.1, 0.3, 0.6, 1.0)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_checkpoint(path: Path) -> tuple[list[str], np.ndarray]:
    import pyarrow.ipc as ipc
    with path.open("rb") as handle:
        table = ipc.open_stream(handle).read_all()
    names = [n.split("/", 1)[1] for n in table.schema.names if n != "nodal_state/node"]
    columns = [np.asarray(table.column("nodal_state/" + n).to_pylist()[0], dtype=float) for n in names]
    nodes = np.asarray(table.column("nodal_state/node").to_pylist()[0], dtype=np.int64)
    return names, nodes, np.stack(columns, axis=1)


def node_choice(nodes: np.ndarray, distance: np.ndarray, positions: np.ndarray) -> list[int]:
    """Rows of the checkpoint: a face node near the center of its face, and the free nodes nearest the quantiles."""
    d = distance[nodes]
    chosen = []
    on_face = np.flatnonzero(d == 0.0)
    if on_face.size:
        center = positions.mean(axis=0)
        chosen.append(int(on_face[np.argmin(np.linalg.norm(positions[nodes[on_face]] - center, axis=1))]))
    free = np.flatnonzero(d > 0.0)
    for q in DISTANCE_QUANTILES:
        target = np.quantile(d[free], q)
        row = int(free[np.argmin(np.abs(d[free] - target))])
        if row not in chosen:
            chosen.append(row)
    return chosen


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--run", type=Path, action="append", required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    states, distances, labels, files = [], [], [], {}
    for run in arguments.run:
        trajectory = np.load(run / "trajectory.npz")
        names = [str(n) for n in trajectory["entry_names"]]
        files[f"{run.name}/trajectory.npz"] = sha256(run / "trajectory.npz")
        kind = "march" if (run / "mesh.npz").exists() else "mean_field"
        for t, state in enumerate(trajectory["state"]):
            states.append(np.asarray(state, dtype=float))
            distances.append(-1.0)
            labels.append(f"{run.name}|trajectory|{t}|{kind}")
        if kind != "march":
            continue
        mesh = np.load(run / "mesh.npz")
        files[f"{run.name}/mesh.npz"] = sha256(run / "mesh.npz")
        for k in CHECKPOINTS:
            path = run / "checkpoints" / f"checkpoint_{k:05d}.arrows"
            files[f"{run.name}/checkpoints/{path.name}"] = sha256(path)
            columns, nodes, values = read_checkpoint(path)
            if columns != names:
                raise RuntimeError(f"{path}: the columns are not the trajectory's entries")
            for row in node_choice(nodes, mesh["boundary_distance_m"], mesh["nodes_m"]):
                states.append(values[row])
                distances.append(float(mesh["boundary_distance_m"][nodes[row]]))
                labels.append(f"{run.name}|{path.name}|node {int(nodes[row])}|march")
    arguments.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(arguments.out, states=np.array(states), boundary_distance_m=np.array(distances), labels=np.array(labels),
             entry_names=np.array(names), files=np.array(sorted(files.items())))
    print(f"{len(states)} states from {len(arguments.run)} runs -> {arguments.out}")


if __name__ == "__main__":
    main()
