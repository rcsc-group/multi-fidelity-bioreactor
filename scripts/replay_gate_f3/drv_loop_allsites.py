"""One-period looped replay at all 40 L8 sites, long enough for kLa_1T_50 (C* = 0.5).

Protocol of scripts/replay_lf.py (restart the source checkpoint at cycle 230, release 1 cycle later, record ONE period,
replay it looped), with the current lean binaries and new run ids, so the 2026-10 runs and records stay untouched.
The replay length is 1.25 x the period at which the coupled run reaches C* = 0.5, plus 5.
With --ref: submit instead the coupled reference of each site (same checkpoint, release and length, no record).
With --reset: replay the existing lf2 record with the binary that puts f back at each restart of the loop
(-DREPLAY_RESET_F=1); run ids lf2rst_*.
REF_SHIFT=N (env, with --ref): release N periods later (run ids lf2refN_*); measures how much the coupled
result itself moves with the release time.
LOOP_K=K (env): record K periods and loop them, with the f-reset binary (record + replay); run ids lf2k<K>*.
Usage: drv_loop_allsites.py [--dry] [--ref | --reset] [RPM THETA ...]     (no pairs: all 40 sites)
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import paths, postprocess as pp, replay_gate as rg  # noqa: E402
from scripts import replay_lf as lf  # noqa: E402

lf.REC_ROOT = Path(f"{paths.DATA}/replay_records/lf2")
lf.REC_BIN = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
lf.REP_BIN = rg.BIN_DIR / "BioReactor-mpi-replay-5b487ab"
lf.EXCLUDE = "node2356,node2410,node2411"
RESET_BIN = rg.BIN_DIR / "BioReactor-mpi-replay-lean-resetf"
COUPLED_BIN = rg.BIN_DIR / "BioReactor-mpi-coupled-lean-romref"
lf.rec_id = lambda rpm, theta: f"lf2rec_l8_rpm{rpm:g}_th{theta:g}"
lf.lf_id = lambda rpm, theta: f"lf2_l8_rpm{rpm:g}_th{theta:g}"
K = int(os.environ.get("LOOP_K", 1))
if K > 1:                                  # K recorded periods, looped with the f reset
    lf.rec_id = lambda rpm, theta: f"lf2k{K}rec_l8_rpm{rpm:g}_th{theta:g}"
    lf.lf_id = lambda rpm, theta: f"lf2k{K}_l8_rpm{rpm:g}_th{theta:g}"
    lf.REP_BIN = rg.BIN_DIR / "BioReactor-mpi-replay-lean-resetf"
    _record, _replay = lf.record_params, lf.replay_params

    def record_k(sp, rid, t_ck, rec_dir):
        p = _record(sp, rid, t_ck, rec_dir)
        p.update(n_rec_periods=K, t_end=round((lf.N_MIX + K) * pp._t_scales(sp)[1], 6))
        return p

    def replay_k(sp, rid, t_rec0, rec_dir):
        p = _replay(sp, rid, t_rec0, rec_dir)
        p.update(n_rec_periods=K)
        return p

    lf.record_params, lf.replay_params = record_k, replay_k


def replay_cycles(rpm: float, theta: float) -> int:
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    t, c = pp._compute_c_star(src)
    _, T = pp._t_scales(json.loads((src / "params.json").read_text()))
    return math.ceil(1.25 * (t[np.argmax(c >= 0.5)] - t[np.argmax(c > 0)]) / T) + 5


def submit_reference(rpm: float, theta: float, cycles: int, dry: bool) -> str:
    """Coupled run with the record's protocol (release at cycle 231) over the length of the loop replay."""
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    t_ck = lf.checkpoint_time(ck)
    if abs(t_ck / T - lf.SOURCE_CYCLE) > 0.01:
        raise RuntimeError(f"{src.name}: checkpoint at cycle {t_ck / T:.4f}, expected {lf.SOURCE_CYCLE:g}")
    shift = int(os.environ.get("REF_SHIFT", 0))
    rid = f"lf2ref{shift or ''}_l8_rpm{rpm:g}_th{theta:g}"
    p = lf.record_params(sp, rid, t_ck, lf.REC_ROOT / rid)
    p.pop("rec_dir"), p.pop("n_rec_periods")
    p.update(n_mix_cycles=lf.N_MIX + shift, t_end=round((cycles + shift) * T, 6), _binary=str(COUPLED_BIN))
    return "" if dry else lf._submit(p, ck, "05:00:00")


def submit_reset(rpm: float, theta: float, dry: bool) -> str:
    """Replay only: the record and its start dump of the lf2 pair, the f-reset binary."""
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    dump = rg.scratch_dir(lf.rec_id(rpm, theta)) / "replay_start.dump"
    if not dump.exists():
        raise RuntimeError(f"{dump} is gone: record the site again")
    lf.REP_BIN = RESET_BIN
    p = lf.replay_params(sp, f"lf2rst_l8_rpm{rpm:g}_th{theta:g}", lf.checkpoint_time(src / "checkpoint.dump") + lf.N_MIX * T,
                         lf.REC_ROOT / lf.lf_id(rpm, theta))
    return "" if dry else lf._submit(p, dump, "02:00:00")


def main() -> None:
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    sites = [(float(a), float(b)) for a, b in zip(args[::2], args[1::2])] or lf.conditions()
    for rpm, theta in sites:
        lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
        if "--reset" in sys.argv:
            job = submit_reset(rpm, theta, "--dry" in sys.argv)
            print(f"{rpm:g} {theta:g} cycles {lf.N_REPLAY_CYCLES} rst {job}", flush=True)
            continue
        if "--ref" in sys.argv:
            job = submit_reference(rpm, theta, lf.N_REPLAY_CYCLES, "--dry" in sys.argv)
            print(f"{rpm:g} {theta:g} cycles {lf.N_REPLAY_CYCLES} ref {job}", flush=True)
            continue
        info = lf.submit_pair(rpm, theta, dry_run="--dry" in sys.argv)
        print(f"{rpm:g} {theta:g} cycles {lf.N_REPLAY_CYCLES}", info.get("job_record", ""), info.get("job_replay", ""),
              flush=True)


if __name__ == "__main__":
    main()
