"""Replay the 4-period record of drv_merge.py again, writing f, cs and oxy once per period (run id fld_*).
Usage: drv_fields.py RPM THETA REPLAY_BINARY
"""
import json
import sys
from pathlib import Path

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

rpm, theta, binary = float(sys.argv[1]), float(sys.argv[2]), Path(sys.argv[3])
lf.EXCLUDE, lf.REP_BIN = "node2356,node2410,node2411", binary
lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
site = f"l8_rpm{rpm:g}_th{theta:g}"
src = lf.SRC_RUNS / lf.source_id(rpm, theta)
sp = json.loads((src / "params.json").read_text())
_, T = pp._t_scales(sp)
ck = src / "checkpoint.dump"
p = lf.replay_params(sp, f"fld_{site}", lf.checkpoint_time(ck) + lf.N_MIX * T,
                     Path(f"{paths.DATA}/replay_records/mrg/{site}"))
p.update(n_rec_periods=4, snap_start_cycle=0.0, snap_end_cycle=1e9)
job = lf._submit(p, ck, "02:00:00")
staged = rg.scratch_dir(p["run_id"]) / "checkpoint.dump"
staged.unlink()
staged.symlink_to(rg.scratch_dir(f"mrgrec_{site}") / "replay_start.dump")
print("replay", job)
