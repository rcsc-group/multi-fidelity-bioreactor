"""Merged-step replay at one L8 site: record 4 periods, then replay them looped with 1, 2 and 4 recorded steps per
solver step (params.replay_merge). Run ids mrg_*; records in DATA/replay_records/mrg/.
Usage: drv_merge.py RPM THETA REPLAY_BINARY [--dry]   (PYTHONPATH = the checkout that postprocesses)
"""
import sys

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf
import json
from pathlib import Path

K = 4
rpm, theta, binary = float(sys.argv[1]), float(sys.argv[2]), Path(sys.argv[3])
dry = "--dry" in sys.argv
lf.REC_BIN = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
lf.EXCLUDE = "node2356,node2410,node2411"
lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
src = lf.SRC_RUNS / lf.source_id(rpm, theta)
sp = json.loads((src / "params.json").read_text())
_, T = pp._t_scales(sp)
ck = src / "checkpoint.dump"
t_ck = lf.checkpoint_time(ck)
site = f"l8_rpm{rpm:g}_th{theta:g}"
rdir = Path(f"{paths.DATA}/replay_records/mrg/{site}")
rec = lf.record_params(sp, f"mrgrec_{site}", t_ck, rdir)
rec.update(n_rec_periods=K, t_end=round((lf.N_MIX + K) * T, 6))
print("cycles", lf.N_REPLAY_CYCLES)
if not dry:
    rdir.mkdir(parents=True)
    job = lf._submit(rec, ck, "02:00:00")
    print("record", job, flush=True)
    for k in (1, 2, 4):
        lf.REP_BIN = binary
        p = lf.replay_params(sp, f"mrg{k}_{site}", t_ck + lf.N_MIX * T, rdir)
        p.update(n_rec_periods=K, replay_merge=k, replay_diag=1)
        j = lf._submit(p, ck, "03:00:00", dependency=f"afterok:{job}")
        staged = rg.scratch_dir(p["run_id"]) / "checkpoint.dump"
        staged.unlink()
        staged.symlink_to(rg.scratch_dir(rec["run_id"]) / "replay_start.dump")
        print("replay", k, j, flush=True)
