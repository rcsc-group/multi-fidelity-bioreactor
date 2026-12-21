"""Write ROM-truncated flux records in the replay record format, so the unchanged replay binary reads them.

Basis: the first K periods of a record, all ranks joined. Modes come from the Gram matrix of the snapshots
(see flux_rom.svd_report). For each requested rank r every rank file is rewritten as
    q_trunc(step) = coeff(step) @ modes_p.T ,   coeff = q_full @ modes   (orthogonal projection on r modes),
with the file header and the per-step headers (i, t, dt, n) copied from the source.

Usage: flux_rom_write.py REC_DIR NPE T_PERIOD K OUT_ROOT R1,R2,...
Writes OUT_ROOT/rK<K>_r<R>/flux_rec.<pid>.bin and copies replay_start.dump if it is in REC_DIR.
"""
import shutil
import sys
from pathlib import Path

import numpy as np

from scripts.replay_gate import FILE_HEADER_BYTES, STEP_HEADER, read_record, step_flux


def load_steps(rec_dir: Path, npe: int, t_end: float, eps: float = 1e-9):
    """All ranks, the steps with t < t_end (the steps the looped replay reads). Returns (snap, heads, n)."""
    parts, heads0 = [], None
    for pid in range(npe):
        heads, mm, n = read_record(rec_dir, pid)
        keep = np.nonzero(heads["t"] < t_end * (1 - eps))[0]
        if heads0 is None:
            heads0 = heads[keep]
        elif not np.allclose(heads["t"][keep], heads0["t"]):
            raise ValueError(f"rank {pid}: step sequence differs from rank 0")
        parts.append(np.stack([step_flux(mm, k, n) for k in keep]))
    return np.concatenate(parts, axis=1), heads0, n


def modes_from_gram(snap: np.ndarray, r_max: int) -> np.ndarray:
    """First r_max orthonormal spatial modes (4n_total, r_max) of snap (m, 4n_total)."""
    w, v = np.linalg.eigh(snap @ snap.T)
    v = v[:, ::-1][:, :r_max]
    ur = snap.T @ v
    ur /= np.linalg.norm(ur, axis=0)
    return ur


def write_truncated(rec_dir: Path, out_dir: Path, snap, heads, n, npe: int, ur: np.ndarray, r: int) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    u = ur[:, :r]
    coeff = snap @ u                                   # (m, r)
    width = 4 * n
    for pid in range(npe):
        q = coeff @ u[pid * width:(pid + 1) * width].T  # (m, width)
        with open(Path(rec_dir) / f"flux_rec.{pid}.bin", "rb") as src, open(out_dir / f"flux_rec.{pid}.bin", "wb") as dst:
            dst.write(src.read(FILE_HEADER_BYTES))
            for k in range(len(heads)):
                dst.write(heads[k:k + 1].tobytes())
                dst.write(np.ascontiguousarray(q[k], dtype="<f8").tobytes())
    dump = Path(rec_dir) / "replay_start.dump"
    if dump.exists():
        shutil.copy(dump, out_dir / "replay_start.dump")


def main(rec_dir: str, npe: int, t_per: float, k_per: int, out_root: str, ranks: list[int]) -> None:
    rec = Path(rec_dir)
    t0 = read_record(rec, 0)[0]["t"][0]
    snap, heads, n = load_steps(rec, npe, t0 + k_per * t_per)
    print("steps", len(heads), "cells/rank", n, flush=True)
    ur = modes_from_gram(snap, max(ranks))
    for r in ranks:
        write_truncated(rec, Path(out_root) / f"rK{k_per}_r{r}", snap, heads, n, npe, ur, r)
        print("wrote rank", r, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5],
         [int(x) for x in sys.argv[6].split(",")])
