"""Flux-record ROM test: how many SVD modes hold a stored projected-flux record, and do they stay divergence free?

Question (Elvis, 2026-12-20): can a reduced-order basis store the flow for replay, so the scalar is
advected on top of it? Offline test, no solver run. Input: an existing record (replay_gate.read_record).

Per step, a record row is q in R^(4n): for each cell the left/right x face and the bottom/top y face of uf.
Two linear facts are used:
  * cell divergence  d_c = (xr - xl + yt - yb) / dx  is a linear map D of q (no adjacency needed), so a
    truncation q_r = U_r U_r^T q has D q_r = U_r U_r^T-projected D q: if D q = 0 for all snapshots, then
    D q_r = 0 up to round-off. The script measures this, it does not assume it.
  * the same holds for the shared-face match (right face of a cell = left face of its neighbour).
Reported per rank r: relative L2 error of the truncated record, max |D q_r| over all steps relative to the
face-flux scale, and the rank for 1e-2 / 1e-3 / 1e-4 error. Sampling: one period (steps with t < t0 + T)
and the whole record, so the periodic and the aperiodic part are separate numbers.

Usage:  uv run python -m scripts.replay_gate_f3.flux_rom REC_DIR NPE T_PERIOD OUT.json [MAX_STEPS]  (run on a compute node)
All NPE rank files are joined column-wise (same step sequence on every rank). dx cancels in the relative
divergence, so it is fixed to 1.
"""
import json
import sys
from pathlib import Path

import numpy as np

from scripts.replay_gate import read_record, step_flux

THRESHOLDS = (1e-2, 1e-3, 1e-4)


def cell_divergence(q: np.ndarray, dx: float) -> np.ndarray:
    """q: (..., 4n) with columns [xl, xr, yb, yt] per cell, interleaved per cell. Returns (..., n)."""
    c = q.reshape(*q.shape[:-1], -1, 4)
    return (c[..., 1] - c[..., 0] + c[..., 3] - c[..., 2]) / dx


def svd_report(snap: np.ndarray, dx: float, ranks: list[int]) -> dict:
    """snap: (m steps, 4n). The mean is kept (it is the stroboscopic mean flow), not removed.

    The modes come from the eigendecomposition of the m x m Gram matrix G = snap snap^T (m << 4n): same
    singular values (s^2 = eigenvalues) and left modes as the SVD, much cheaper. Relative accuracy of s_i is
    about 1e-16 s_1^2 / s_i^2, so the error curve is reliable down to about 1e-7, below the thresholds used.
    """
    g = snap @ snap.T
    w, v = np.linalg.eigh(g)
    w, v = w[::-1], v[:, ::-1]                       # descending
    w = np.maximum(w, 0.0)
    tot = float(np.sum(w))
    scale = float(np.max(np.abs(snap)))
    err = np.sqrt(np.maximum(tot - np.cumsum(w), 0.0) / tot)   # relative L2 error at rank r = 1..m
    out = {"n_steps": int(snap.shape[0]), "sv_rel": (np.sqrt(w / w[0])).tolist(),
           "rank_for": {f"{th:g}": int(np.argmax(err <= th) + 1) if np.any(err <= th) else None
                        for th in THRESHOLDS}, "by_rank": []}
    out["div_full_rel"] = float(np.max(np.abs(cell_divergence(snap, dx)))) * dx / scale
    for r in ranks:
        if r > len(w) or w[r - 1] < 1e-12 * w[0]:     # modes below the Gram noise floor are not reliable
            continue
        ur = snap.T @ v[:, :r]                       # (4n, r) unnormalised modes
        ur /= np.linalg.norm(ur, axis=0)
        qr = (snap @ ur) @ ur.T                      # orthogonal projection onto the first r modes
        out["by_rank"].append({"rank": r, "err": float(err[r - 1]),
                               "div_rel": float(np.max(np.abs(cell_divergence(qr, dx)))) * dx / scale})
    return out


def main(rec_dir: str, npe: int, t_per: float, out: str, max_steps: int | None = None) -> None:
    dx = 1.0
    parts, t = [], None
    for pid in range(npe):
        heads, mm, n = read_record(Path(rec_dir), pid)
        if t is None:
            t = heads["t"][:max_steps]
        elif not np.allclose(heads["t"][:len(t)], t):
            raise ValueError(f"rank {pid}: step sequence differs from rank 0")
        parts.append(np.stack([step_flux(mm, k, n) for k in range(len(t))]))
    snap = np.concatenate(parts, axis=1)
    del parts
    n = snap.shape[1] // 4
    ranks = [1, 2, 4, 8, 16, 32, 64, 128]
    one = np.nonzero(t < t[0] + t_per * (1 - 1e-9))[0]
    res = {"rec_dir": rec_dir, "T": t_per, "npe": npe, "n_cells": int(n),
           "one_period": svd_report(snap[one], dx, ranks)}
    res["whole_record"] = res["one_period"] if len(one) == len(t) else svd_report(snap, dx, ranks)
    Path(out).write_text(json.dumps(res, indent=1))
    for k in ("one_period", "whole_record"):
        print(k, res[k]["n_steps"], "steps; rank for err", res[k]["rank_for"], "div_full", res[k]["div_full_rel"])


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else None)
