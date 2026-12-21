"""Projection error of every period of a flux record on two POD bases, no writes, no replay.

Basis A: the first K periods. Basis B: every STRIDE-th step of the whole record. For each basis and each rank r
in RANKS: relative L2 error of period p, e_p(r) = ||q_p - P_r q_p|| / ||q_p||, summed over the steps of the period
(orthonormal modes, so the residual energy is ||q||^2 - sum_{i<=r} (u_i . q)^2).
Usage: flux_rom_period_err.py REC_DIR NPE T_PERIOD NPERIODS K STRIDE OUT.json
"""
import json
import sys
from pathlib import Path

import numpy as np

from scripts.replay_gate import read_record
try:
    from scripts.replay_gate_f3.flux_rom_write import _block, load_steps, load_strided, modes_from_gram
except ImportError:                        # staged next to flux_rom_write.py (the checkout on Oscar predates both)
    from flux_rom_write import _block, load_steps, load_strided, modes_from_gram

RANKS = (32, 64, 128, 256)


def main(rec_dir: str, npe: int, t_per: float, nper: int, k_per: int, stride: int, out: str) -> None:
    rec = Path(rec_dir)
    mms = [read_record(rec, pid) for pid in range(npe)]
    t = mms[0][0]["t"]
    t0 = t[0]
    nsteps = int(np.sum(t < t0 + nper * t_per * (1 - 1e-9)))
    period = np.minimum(((t[:nsteps] - t0) / t_per).astype(int), nper - 1)
    width = 4 * mms[0][2]
    snap_a, _, _ = load_steps(rec, npe, t0 + k_per * t_per)
    bases = {"first_K": modes_from_gram(snap_a, max(RANKS))}
    del snap_a
    snap_b = load_strided(rec, npe, nsteps, stride)
    bases["strided"] = modes_from_gram(snap_b, max(RANKS))
    del snap_b
    tot = np.zeros(nper)
    res = {b: {r: np.zeros(nper) for r in RANKS} for b in bases}
    for a in range(0, nsteps, 256):
        b_ = min(a + 256, nsteps)
        blk = np.concatenate([_block(mms[p][1], a, b_) for p in range(npe)], axis=1)
        pb = period[a:b_]
        e = np.sum(blk * blk, axis=1)
        for k in range(nper):
            tot[k] += e[pb == k].sum()
        for name, ur in bases.items():
            c2 = (blk @ ur[:, :max(RANKS)]) ** 2             # (steps, rmax) squared coefficients
            cum = np.cumsum(c2, axis=1)
            for r in RANKS:
                resid = e - cum[:, r - 1]
                for k in range(nper):
                    res[name][r][k] += resid[pb == k].sum()
        if (a // 256) % 20 == 0:
            print("block", a, "of", nsteps, flush=True)
    out_d = {name: {str(r): np.sqrt(np.maximum(res[name][r], 0) / tot).tolist() for r in RANKS} for name in bases}
    Path(out).write_text(json.dumps({"nper": nper, "K": k_per, "stride": stride, "width": width, "err": out_d}))
    for name in bases:
        for r in RANKS:
            e = np.array(out_d[name][str(r)])
            pick = sorted({0, min(4, nper - 1), min(19, nper - 1), min(39, nper - 1), nper - 1})
            print(name, r, " ".join(f"p{k + 1} {e[k]:.4f}" for k in pick), f"max {e.max():.4f}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7])
