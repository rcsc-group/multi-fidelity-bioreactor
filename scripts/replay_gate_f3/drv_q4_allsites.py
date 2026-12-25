"""ROM-enhanced replay at the L8 sites: record 4 periods -> POD (32 phase bins, 32 modes) -> looped replays with 2
and 4 merged steps. Run ids q4rec_l8_*, q4k2_l8_*, q4k4_l8_*. The pack job deletes the full record; at most LANES
full records (about 11 GB each) exist at a time.
Usage: drv_q4_allsites.py REPLAY_BINARY [--dry] [--skip RPM,THETA]
"""
import json
import subprocess
import sys
from pathlib import Path

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

K, NBIN, MODES, MERGE, LANES = 4, 32, 32, (2, 4), 6
binary, dry = Path(sys.argv[1]), "--dry" in sys.argv
skip = {tuple(float(x) for x in sys.argv[sys.argv.index("--skip") + 1].split(","))} if "--skip" in sys.argv else set()
lf.EXCLUDE = "node2356,node2410,node2411"
lf.REC_BIN = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
lf.REP_BIN = binary
ROOT = Path(f"{paths.DATA}/replay_records")

lanes = [None] * LANES
for i, (rpm, theta) in enumerate(s for s in sorted(lf.conditions(), key=lambda s: replay_cycles(*s)) if s not in skip):
    site = f"l8_rpm{rpm:g}_th{theta:g}"
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    t_ck = lf.checkpoint_time(ck)
    if abs(t_ck / T - lf.SOURCE_CYCLE) > 0.01:
        raise RuntimeError(f"{src.name}: checkpoint at cycle {t_ck / T:.4f}")
    lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
    rec, out = ROOT / "q4" / site, ROOT / "q4_pack" / site
    if dry:
        print(site, lf.N_REPLAY_CYCLES)
        continue
    rec.mkdir(parents=True)
    out.mkdir(parents=True)
    pr = lf.record_params(sp, f"q4rec_{site}", t_ck, rec)
    pr.update(n_rec_periods=K, t_end=round((lf.N_MIX + K) * T, 6))
    after = lanes[i % LANES]
    job_rec = lf._submit(pr, ck, "02:00:00", dependency=f"afterany:{after}" if after else None)
    packdir = out / f"b{NBIN}_r{MODES}"
    script = out / "pack.sh"
    script.write_text(f"""#!/bin/bash
#SBATCH --job-name=rom-pack --time=04:00:00 --ntasks=1 --cpus-per-task=8 --mem=64G
#SBATCH --exclude={lf.EXCLUDE} --output={out}/pack_%j.log
set -euo pipefail
export OMP_NUM_THREADS=8
{sys.executable} {Path(__file__).resolve().parent / "flux_rom_pack.py"} {rec} 16 {T:.15f} {K} 1 {NBIN} {MODES} {out}
cp {rg.scratch_dir(f"q4rec_{site}") / "replay_start.dump"} {packdir}/replay_start.dump
rm {rec}/flux_rec.*.bin
""")
    job_pack = subprocess.run(["sbatch", "--parsable", f"--dependency=afterok:{job_rec}", "--kill-on-invalid-dep=yes",
                               str(script)], check=True, capture_output=True, text=True).stdout.strip()
    jobs = []
    for k in MERGE:
        p = lf.replay_params(sp, f"q4k{k}_{site}", t_ck + lf.N_MIX * T, packdir)
        p.update(n_rec_periods=K, replay_merge=k)
        job = lf._submit(p, ck, "04:00:00", dependency=f"afterok:{job_pack}")
        staged = rg.scratch_dir(p["run_id"]) / "checkpoint.dump"
        staged.unlink()
        staged.symlink_to(packdir / "replay_start.dump")
        jobs.append(job)
    lanes[i % LANES] = job_pack
    print(f"{rpm:g} {theta:g} jobs {job_rec} {job_pack} {' '.join(jobs)}", flush=True)
