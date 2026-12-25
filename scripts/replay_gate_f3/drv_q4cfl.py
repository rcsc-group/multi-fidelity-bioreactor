"""The 40 packed records of drv_q4_allsites.py replayed with at most 2 merged steps under params.replay_cfl = 0.5.

Run ids q4c_l8_*. replay_diag = 1, so the CFL number of every step can be read back.
Usage: drv_q4cfl.py REPLAY_BINARY [--dry]
"""
import json
import subprocess
import sys
from pathlib import Path

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

K, MERGE, CFL = 4, 2, 0.5
binary, dry = Path(sys.argv[1]), "--dry" in sys.argv
lf.EXCLUDE = "node2356,node2410,node2411,node2336"
lf.REP_BIN = binary
ROOT = Path(f"{paths.DATA}/replay_records")
# the pack job of 25 rpm, 5.5 deg may still run (log: q4.log)
WAIT = {(25.0, 5.5): "11364713"}
queued = set(subprocess.run(["squeue", "-h", "-u", "eaguerov", "-o", "%i"], capture_output=True, text=True,
                            check=True).stdout.split())

for rpm, theta in lf.conditions():
    site = f"l8_rpm{rpm:g}_th{theta:g}"
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
    pack = ROOT / "q4_pack" / site / "b32_r32"
    if (rpm, theta) == (32.5, 7.0):
        pack = ROOT / "mrg" / f"{site}_pack" / "b32_r32"
    dep = WAIT.get((rpm, theta))
    dep = dep if dep in queued else None
    if not dep and not (pack / "flux_rom.coef").exists():
        print(site, "NO PACK", pack)
        continue
    if dry:
        print(site, lf.N_REPLAY_CYCLES, pack, dep or "")
        continue
    p = lf.replay_params(sp, f"q4c_{site}", lf.checkpoint_time(ck) + lf.N_MIX * T, pack)
    p.update(n_rec_periods=K, replay_merge=MERGE, replay_cfl=CFL, replay_diag=1)
    job = lf._submit(p, ck, "04:00:00", dependency=f"afterok:{dep}" if dep else None)
    staged = rg.scratch_dir(p["run_id"]) / "checkpoint.dump"
    staged.unlink()
    staged.symlink_to(pack / "replay_start.dump")
    print(f"{rpm:g} {theta:g} jobs {job}", flush=True)
