"""ROM-enhanced replay at one L8 site: POD of the 4-period record of drv_merge.py (32 phase bins), looped with the
reset, with 1 and 4 merged steps. Run ids mrgrom<r>_<k>_*. Run after drv_merge.py (RECORD_JOB = its record job).
Usage: drv_merge_rom.py RPM THETA REPLAY_BINARY RECORD_JOB
"""
import json
import subprocess
import sys
from pathlib import Path

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

K, NBIN, MODES, MERGE = 4, 32, (32, 128), (1, 4)
rpm, theta, binary, record_job = float(sys.argv[1]), float(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
lf.EXCLUDE = "node2356,node2410,node2411"
lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
site = f"l8_rpm{rpm:g}_th{theta:g}"
src = lf.SRC_RUNS / lf.source_id(rpm, theta)
sp = json.loads((src / "params.json").read_text())
_, T = pp._t_scales(sp)
ck = src / "checkpoint.dump"
rec = Path(f"{paths.DATA}/replay_records/mrg/{site}")
out = Path(f"{paths.DATA}/replay_records/mrg/{site}_pack")
out.mkdir(parents=True, exist_ok=True)
dump = rg.scratch_dir(f"mrgrec_{site}") / "replay_start.dump"
dirs = " ".join(str(out / f"b{NBIN}_r{r}") for r in MODES)
script = out / "pack.sh"
script.write_text(f"""#!/bin/bash
#SBATCH --job-name=rom-pack --time=04:00:00 --ntasks=1 --cpus-per-task=8 --mem=64G
#SBATCH --exclude={lf.EXCLUDE} --output={out}/pack_%j.log
set -euo pipefail
export OMP_NUM_THREADS=8
{sys.executable} {Path(__file__).resolve().parent / "flux_rom_pack.py"} {rec} 16 {T:.15f} {K} 1 {NBIN} {",".join(map(str, MODES))} {out}
for d in {dirs}; do cp {dump} $d/replay_start.dump; done
""")
pack = subprocess.run(["sbatch", "--parsable", f"--dependency=afterok:{record_job}", "--kill-on-invalid-dep=yes",
                       str(script)], check=True, capture_output=True, text=True).stdout.strip()
print("pack", pack)
for r in MODES:
    for k in MERGE:
        lf.REP_BIN = binary
        packdir = out / f"b{NBIN}_r{r}"
        p = lf.replay_params(sp, f"mrgrom{r}_{k}_{site}", lf.checkpoint_time(ck) + lf.N_MIX * T, packdir)
        p.update(n_rec_periods=K, replay_merge=k, replay_diag=1)
        job = lf._submit(p, ck, "03:00:00", dependency=f"afterok:{pack}")
        staged = rg.scratch_dir(p["run_id"]) / "checkpoint.dump"
        staged.unlink()
        staged.symlink_to(packdir / "replay_start.dump")
        print("replay r", r, "merge", k, job)
