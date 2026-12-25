"""Four releases from one compressed record at the 40 L8 sites: record 4 periods -> POD -> replays with
params.replay_release = 1 and the release 0, 1, 2 and 3 periods after the start (2 merged steps, CFL limit 0.5).

Run ids q5rec_l8_*, q5r<m>_l8_*. At the CHECK sites one more replay without replay_release (q5plain_l8_*) must give
what q5r0 gives. The pack job deletes the full record; at most LANES full records exist at a time.
Usage: drv_q5_releases.py REPLAY_BINARY [--dry]
"""
import json
import subprocess
import sys
from pathlib import Path

from drv_loop_allsites import replay_cycles
from scripts import paths, postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

K, NBIN, MODES, MERGE, CFL, RELEASES, LANES = 4, 32, 32, 2, 0.5, (0, 1, 2, 3), 6
CHECK = {(15.0, 7.0), (35.0, 9.0)}
binary, dry = Path(sys.argv[1]), "--dry" in sys.argv
lf.EXCLUDE = "node2356,node2410,node2411,node2336"
lf.REC_BIN = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
lf.REP_BIN = binary
ROOT = Path(f"{paths.DATA}/replay_records")

lanes = [None] * LANES
for i, (rpm, theta) in enumerate(sorted(lf.conditions(), key=lambda s: replay_cycles(*s))):
    site = f"l8_rpm{rpm:g}_th{theta:g}"
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    t_ck = lf.checkpoint_time(ck)
    if abs(t_ck / T - lf.SOURCE_CYCLE) > 0.01:
        raise RuntimeError(f"{src.name}: checkpoint at cycle {t_ck / T:.4f}")
    cycles = replay_cycles(rpm, theta)
    rec, out = ROOT / "q5" / site, ROOT / "q5_pack" / site
    if dry:
        print(site, cycles)
        continue
    rec.mkdir(parents=True)
    out.mkdir(parents=True)
    pr = lf.record_params(sp, f"q5rec_{site}", t_ck, rec)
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
{sys.executable} {Path(__file__).resolve().parent / "rom_pack.py"} {rec} 16 {T:.15f} {K} 1 {NBIN} {MODES} {out}
cp {rg.scratch_dir(f"q5rec_{site}") / "replay_start.dump"} {packdir}/replay_start.dump
rm {rec}/flux_rec.*.bin
""")
    job_pack = subprocess.run(["sbatch", "--parsable", f"--dependency=afterok:{job_rec}", "--kill-on-invalid-dep=yes",
                               str(script)], check=True, capture_output=True, text=True).stdout.strip()
    jobs = []
    for m in (*RELEASES, "plain") if (rpm, theta) in CHECK else RELEASES:
        lf.N_REPLAY_CYCLES = cycles + (0 if m == "plain" else m)
        name = f"q5plain_{site}" if m == "plain" else f"q5r{m}_{site}"
        p = lf.replay_params(sp, name, t_ck + lf.N_MIX * T, packdir)
        p.update(n_rec_periods=K, replay_merge=MERGE, replay_cfl=CFL)
        if m != "plain":
            p.update(replay_release=1, n_mix_cycles=m)
        job = lf._submit(p, ck, "05:00:00", dependency=f"afterok:{job_pack}")
        staged = rg.scratch_dir(name) / "checkpoint.dump"
        staged.unlink()
        staged.symlink_to(packdir / "replay_start.dump")
        jobs.append(job)
    lanes[i % LANES] = job_pack
    print(f"{rpm:g} {theta:g} jobs {job_rec} {job_pack} {' '.join(jobs)}", flush=True)
