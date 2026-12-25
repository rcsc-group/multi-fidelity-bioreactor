"""Pack a flux record into the compact ROM format that src/replay.h reads (modes + coefficients).

Basis: the steps are binned by their phase inside the rocking period, and each bin has its own POD basis (all ranks
joined) from every STRIDE-th step of the bin, over the first FULL_PERIODS periods. See internal/diary.md for the
flux error and the kLa/dtmix error of each layout. Files written to each OUT_ROOT/b<NBIN>_r<R> (the layout is
documented in src/replay.h, "Compact record (ROM)"):
  flux_rom.coef      "FLXROM02", int r, int64 nsteps, int nbin, nsteps x (int32 i, f8 t, f8 dt), nsteps x int32 bin,
                     nsteps x r f8 coefficients
  flux_rom.<pid>.bin "FLXMOD02", int32 pid, int32 npe, int32 nbin*r, int64 width, nbin x r x width f4
  replay_start.dump  copied from REC_DIR when present
A bin with fewer snapshots than R gets R lowered to that number.
Usage: rom_pack.py REC_DIR NPE T_PERIOD FULL_PERIODS STRIDE NBIN R1,R2,... OUT_ROOT
"""
import shutil
import struct
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.replay_gate import STEP_HEADER, read_record  # noqa: E402

COEF_MAGIC, MODE_MAGIC = b"FLXROM02", b"FLXMOD02"
COEF_HEAD_BYTES, MODE_HEAD_BYTES = 24, 28
HEAD = np.dtype([("i", "<i4"), ("t", "<f8"), ("dt", "<f8")])          # packed, 20 bytes (no padding)


def modes_from_gram(snap: np.ndarray, r_max: int) -> np.ndarray:
    """First r_max orthonormal spatial modes (4n_total, r_max) of snap (m, 4n_total)."""
    w, v = np.linalg.eigh(snap @ snap.T)
    v = v[:, ::-1][:, :r_max]
    return np.linalg.qr(snap.T @ v)[0]     # QR, not a plain normalisation: stays orthonormal when snapshots are nearly dependent


def _block(mm, a: int, b: int) -> np.ndarray:
    """Flux data of steps a..b-1 of one rank file as a (b-a, 4n) float array (one copy)."""
    raw = np.ascontiguousarray(mm[a:b, STEP_HEADER.itemsize:])
    return raw.view("<f8").reshape(b - a, -1)


def phase_bins(t: np.ndarray, t_per: float, nbin: int) -> np.ndarray:
    """Bin of each step: the part of the rocking period (counted from the first step) that holds its time."""
    return np.minimum((nbin * (((t - t[0]) / t_per) % 1.0)).astype(int), nbin - 1)


def binned_modes(rec_dir: Path, npe: int, bins: np.ndarray, stride: int, r: int) -> list:
    """One basis (width of all ranks, r) per bin, from every stride-th step of the bin."""
    mms = [read_record(rec_dir, pid)[1] for pid in range(npe)]
    out = []
    for b in range(bins.max() + 1):
        idx = np.nonzero(bins == b)[0][::stride]
        snap = np.concatenate([np.ascontiguousarray(mm[idx, STEP_HEADER.itemsize:]).view("<f8").reshape(len(idx), -1)
                               for mm in mms], axis=1)
        if len(idx) < r:
            raise ValueError(f"bin {b}: {len(idx)} snapshots for {r} modes; lower the stride")
        out.append(modes_from_gram(snap, r))
        print("basis", b, "of", bins.max() + 1, "from", len(idx), "snapshots", flush=True)
    return out


def pack(rec_dir: Path, out_dirs: dict, bases: list, bins: np.ndarray, npe: int, block: int = 256) -> None:
    """Write one compact record for each entry {r: out_dir}, with the leading r modes of every basis. The bases are
    orthonormal, so the coefficients of a smaller r are the leading columns of those of the largest r."""
    rmax, nsteps, nbin = max(out_dirs), len(bins), len(bases)
    mms = [read_record(rec_dir, pid) for pid in range(npe)]
    width = 4 * mms[0][2]
    coeff = np.zeros((nsteps, rmax))
    for a in range(0, nsteps, block):
        b = min(a + block, nsteps)
        for p in range(npe):
            q = _block(mms[p][1], a, b)
            for k in np.unique(bins[a:b]):
                sel = np.nonzero(bins[a:b] == k)[0]
                coeff[a + sel] += q[sel] @ bases[k][p * width:(p + 1) * width]
    h0 = mms[0][0][:nsteps]
    heads = np.empty(nsteps, dtype=HEAD)
    heads["i"], heads["t"], heads["dt"] = h0["i"], h0["t"], h0["dt"]
    dump = Path(rec_dir) / "replay_start.dump"
    for r, out_dir in out_dirs.items():
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(out_dir / "flux_rom.coef", "wb") as f:
            f.write(COEF_MAGIC + struct.pack("<iqi", r, nsteps, nbin))
            f.write(heads.tobytes())
            f.write(np.ascontiguousarray(bins, dtype="<i4").tobytes())
            f.write(np.ascontiguousarray(coeff[:, :r], dtype="<f8").tobytes())
        for pid in range(npe):
            with open(out_dir / f"flux_rom.{pid}.bin", "wb") as f:
                f.write(MODE_MAGIC + struct.pack("<iiiq", pid, npe, nbin * r, width))
                for u in bases:
                    f.write(np.ascontiguousarray(u[pid * width:(pid + 1) * width, :r].T, dtype="<f4").tobytes())
        if dump.exists():
            shutil.copy(dump, out_dir / "replay_start.dump")
        print("wrote", out_dir, flush=True)


def read_rom(out_dir: Path, pid: int):
    """Reference reader (what the C code does): returns (heads, flux of rank pid as (nsteps, width))."""
    out_dir = Path(out_dir)
    raw = (out_dir / "flux_rom.coef").read_bytes()
    assert raw[:8] == COEF_MAGIC
    r, ns, nbin = struct.unpack_from("<iqi", raw, 8)
    off = COEF_HEAD_BYTES
    heads = np.frombuffer(raw, dtype=HEAD, count=ns, offset=off)
    off += ns * HEAD.itemsize
    bins = np.frombuffer(raw, dtype="<i4", count=ns, offset=off)
    coeff = np.frombuffer(raw, dtype="<f8", count=ns * r, offset=off + 4 * ns).reshape(ns, r)
    m = (out_dir / f"flux_rom.{pid}.bin").read_bytes()
    assert m[:8] == MODE_MAGIC
    rank, _, nm, width = struct.unpack_from("<iiiq", m, 8)
    assert rank == pid and nm == nbin * r
    modes = np.frombuffer(m, dtype="<f4", count=nm * width, offset=MODE_HEAD_BYTES).reshape(nbin, r, width)
    q = np.empty((ns, width))
    for k in range(nbin):
        q[bins == k] = coeff[bins == k] @ modes[k]
    return heads, q


def main(rec_dir: str, npe: int, t_per: float, full_periods: int, stride: int, nbin: int, ranks: list,
         out_root: str) -> None:
    rec = Path(rec_dir)
    t = read_record(rec, 0)[0]["t"]
    nsteps = int(np.sum(t < t[0] + full_periods * t_per * (1 - 1e-9)))
    bins = phase_bins(np.asarray(t[:nsteps]), t_per, nbin)
    most = min(len(np.nonzero(bins == b)[0][::stride]) for b in range(bins.max() + 1))
    bases = binned_modes(rec, npe, bins, stride, min(max(ranks), most))
    pack(rec, {min(r, most): Path(out_root) / f"b{nbin}_r{r}" for r in ranks}, bases, bins, npe)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]),
         [int(x) for x in sys.argv[7].split(",")], sys.argv[8])
