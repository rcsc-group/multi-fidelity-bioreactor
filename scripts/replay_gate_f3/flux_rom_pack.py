"""Pack a flux record into the compact ROM format that src/replay.h reads (modes + coefficients).

Basis: POD of every STRIDE-th step of the first FULL_PERIODS periods, all ranks joined (the configuration that
reproduced kLa_1T_10/25/50 and dtmix_0.50 within 0.4 % at 32.5 rpm, L8, theta 7; see internal/diary.md).
Files written to OUT_DIR (the layout is documented in src/replay.h, "Compact record (ROM)"):
  flux_rom.coef      "FLXROM01", int r, int64 nsteps, nsteps x (int32 i, f8 t, f8 dt), nsteps x r f8 coefficients
  flux_rom.<pid>.bin "FLXMOD01", int32 pid, int32 npe, int32 r, int64 width, r x width f8 (mode m of the rank)
  replay_start.dump  copied from REC_DIR when present
Usage: flux_rom_pack.py REC_DIR NPE T_PERIOD FULL_PERIODS STRIDE R OUT_DIR
"""
import shutil
import struct
import sys
from pathlib import Path

import numpy as np

from scripts.replay_gate import read_record
try:
    from scripts.replay_gate_f3.flux_rom_write import _block, load_strided, modes_from_gram
except ImportError:                        # staged next to flux_rom_write.py (the checkout on Oscar predates both)
    from flux_rom_write import _block, load_strided, modes_from_gram

COEF_MAGIC, MODE_MAGIC = b"FLXROM01", b"FLXMOD01"
HEAD = np.dtype([("i", "<i4"), ("t", "<f8"), ("dt", "<f8")])          # packed, 20 bytes (no padding)


def pack(rec_dir: Path, out_dir: Path, ur: np.ndarray, r: int, npe: int, nsteps: int, block: int = 256) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    u = ur[:, :r]
    mms = [read_record(rec_dir, pid) for pid in range(npe)]
    width = 4 * mms[0][2]
    coeff = np.empty((nsteps, r))
    for a in range(0, nsteps, block):
        b = min(a + block, nsteps)
        coeff[a:b] = sum(_block(mms[p][1], a, b) @ u[p * width:(p + 1) * width] for p in range(npe))
    h0 = mms[0][0][:nsteps]
    heads = np.empty(nsteps, dtype=HEAD)
    heads["i"], heads["t"], heads["dt"] = h0["i"], h0["t"], h0["dt"]
    with open(out_dir / "flux_rom.coef", "wb") as f:
        f.write(COEF_MAGIC + struct.pack("<iq", r, nsteps))
        f.write(heads.tobytes())
        f.write(np.ascontiguousarray(coeff, dtype="<f8").tobytes())
    for pid in range(npe):
        with open(out_dir / f"flux_rom.{pid}.bin", "wb") as f:
            f.write(MODE_MAGIC + struct.pack("<iiiq", pid, npe, r, width))
            f.write(np.ascontiguousarray(u[pid * width:(pid + 1) * width].T, dtype="<f8").tobytes())   # (r, width)
    dump = Path(rec_dir) / "replay_start.dump"
    if dump.exists():
        shutil.copy(dump, out_dir / "replay_start.dump")


def read_rom(out_dir: Path, pid: int):
    """Reference reader (what the C code does): returns (heads, flux of rank pid as (nsteps, width))."""
    out_dir = Path(out_dir)
    raw = (out_dir / "flux_rom.coef").read_bytes()
    assert raw[:8] == COEF_MAGIC
    r, ns = struct.unpack_from("<iq", raw, 8)
    off = 20
    heads = np.frombuffer(raw, dtype=HEAD, count=ns, offset=off)
    coeff = np.frombuffer(raw, dtype="<f8", count=ns * r, offset=off + ns * HEAD.itemsize).reshape(ns, r)
    m = (out_dir / f"flux_rom.{pid}.bin").read_bytes()
    assert m[:8] == MODE_MAGIC
    rank, npe, r2, width = struct.unpack_from("<iiiq", m, 8)
    assert rank == pid and r2 == r
    modes = np.frombuffer(m, dtype="<f8", count=r * width, offset=28).reshape(r, width)
    return heads, coeff @ modes


def main(rec_dir: str, npe: int, t_per: float, full_periods: int, stride: int, r: int, out_dir: str) -> None:
    rec = Path(rec_dir)
    t0 = read_record(rec, 0)[0]["t"][0]
    nsteps = int(np.sum(read_record(rec, 0)[0]["t"] < t0 + full_periods * t_per * (1 - 1e-9)))
    snap = load_strided(rec, npe, nsteps, stride)
    ur = modes_from_gram(snap, r)
    del snap
    pack(rec, Path(out_dir), ur, r, npe, nsteps)
    print("packed", nsteps, "steps,", r, "modes ->", out_dir, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7])
