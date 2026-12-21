"""Write ROM-truncated flux records in the replay record format, so the unchanged replay binary reads them.

Basis: the first K periods of a record, all ranks joined. Modes come from the Gram matrix of the snapshots
(see flux_rom.svd_report). For each requested rank r every rank file is rewritten as
    q_trunc(step) = coeff(step) @ modes_p.T ,   coeff = q_full @ modes   (orthogonal projection on r modes),
with the file header and the per-step headers (i, t, dt, n) copied from the source.

Usage: flux_rom_write.py REC_DIR NPE T_PERIOD K OUT_ROOT R1,R2,... [FULL_PERIODS [STRIDE]]
With STRIDE: the basis comes from every STRIDE-th step of the first FULL_PERIODS periods (K unused), output rS<STRIDE>_P<FULL_PERIODS>_r<R>.
With FULL_PERIODS: the basis still comes from the first K periods, but the written record is the projection of the
first FULL_PERIODS periods (out of sample), into OUT_ROOT/rK<K>_P<FULL_PERIODS>_r<R>.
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


def _block(mm, a: int, b: int) -> np.ndarray:
    """Flux data of steps a..b-1 of one rank file as a (b-a, 4n) float array (one copy)."""
    raw = np.ascontiguousarray(mm[a:b, STEP_HEADER.itemsize:])
    return raw.view("<f8").reshape(b - a, -1)


def write_projected(rec_dir: Path, out_dir: Path, ur: np.ndarray, r: int, npe: int, nsteps: int, block: int = 256) -> None:
    """Project the first nsteps steps of the record (all of them, in blocks) on the first r modes of ur and write
    the truncated record. Two passes over the record; memory is one block of all ranks."""
    out_dir.mkdir(parents=True, exist_ok=True)
    u = ur[:, :r]
    mms = [read_record(rec_dir, pid) for pid in range(npe)]
    width = 4 * mms[0][2]
    coeff = np.empty((nsteps, r))
    for a in range(0, nsteps, block):
        b = min(a + block, nsteps)
        coeff[a:b] = sum(_block(mms[p][1], a, b) @ u[p * width:(p + 1) * width] for p in range(npe))
    for pid in range(npe):
        heads = mms[pid][0][:nsteps]
        with open(Path(rec_dir) / f"flux_rec.{pid}.bin", "rb") as src, open(out_dir / f"flux_rec.{pid}.bin", "wb") as dst:
            dst.write(src.read(FILE_HEADER_BYTES))
            up = u[pid * width:(pid + 1) * width]
            for a in range(0, nsteps, block):
                b = min(a + block, nsteps)
                q = np.ascontiguousarray(coeff[a:b] @ up.T, dtype="<f8")
                for k in range(a, b):
                    dst.write(heads[k:k + 1].tobytes())
                    dst.write(q[k - a].tobytes())
    dump = Path(rec_dir) / "replay_start.dump"
    if dump.exists():
        shutil.copy(dump, out_dir / "replay_start.dump")


def load_strided(rec_dir: Path, npe: int, nsteps: int, stride: int) -> np.ndarray:
    """Every stride-th step of the first nsteps steps, all ranks joined: the basis snapshots of a whole-record POD."""
    idx = np.arange(0, nsteps, stride)
    parts = []
    for pid in range(npe):
        _, mm, _ = read_record(rec_dir, pid)
        parts.append(np.ascontiguousarray(mm[idx, STEP_HEADER.itemsize:]).view("<f8").reshape(len(idx), -1))
    return np.concatenate(parts, axis=1)


def main(rec_dir: str, npe: int, t_per: float, k_per: int, out_root: str, ranks: list[int],
         full_periods: int = 0, stride: int = 0) -> None:
    rec = Path(rec_dir)
    t0 = read_record(rec, 0)[0]["t"][0]
    if stride:                                          # whole-record basis from every stride-th step
        nsteps = int(np.sum(read_record(rec, 0)[0]["t"] < t0 + full_periods * t_per * (1 - 1e-9)))
        snap = load_strided(rec, npe, nsteps, stride)
        print("strided basis snapshots", snap.shape[0], flush=True)
        ur = modes_from_gram(snap, max(ranks))
        del snap
        for r in ranks:
            write_projected(rec, Path(out_root) / f"rS{stride}_P{full_periods}_r{r}", ur, r, npe, nsteps)
            print("wrote rank", r, flush=True)
        return
    snap, heads, n = load_steps(rec, npe, t0 + k_per * t_per)
    print("steps", len(heads), "cells/rank", n, flush=True)
    ur = modes_from_gram(snap, max(ranks))
    nsteps = int(np.sum(read_record(rec, 0)[0]["t"] < t0 + full_periods * t_per * (1 - 1e-9))) if full_periods else 0
    if full_periods:
        del snap                                       # the basis is in ur; the record is streamed from now on
    for r in ranks:
        if full_periods:
            write_projected(rec, Path(out_root) / f"rK{k_per}_P{full_periods}_r{r}", ur, r, npe, nsteps)
        else:
            write_truncated(rec, Path(out_root) / f"rK{k_per}_r{r}", snap, heads, n, npe, ur, r)
        print("wrote rank", r, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5],
         [int(x) for x in sys.argv[6].split(",")], int(sys.argv[7]) if len(sys.argv) > 7 else 0,
         int(sys.argv[8]) if len(sys.argv) > 8 else 0)
