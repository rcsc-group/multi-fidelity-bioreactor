"""Phase-binned POD ROM (32 bins, 256 modes) at the L8 sites: record -> pack -> replay, per site.

Record: the coupled run of drv_loop_allsites.py --ref (same checkpoint, release and length) with every step's flux
kept. Pack: scripts/rom_pack.py, then the full record is deleted. Replay: the packed record, played once. Run ids
romall_rec_l8_* and romall_l8_* (ROM_MODES=N, env: romall_rN_*); grade romall_l8_* against lf2ref_l8_*. At most LANES full records exist at a time
(about 2.5 GB per recorded period).
Usage: drv_rom_allsites.py [--dry] [--repack] [--skip RPM,THETA] [RPM THETA ...]   (no pairs: all 40 sites, shortest first)
"""
import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import drv_loop_allsites as d  # noqa: E402
from scripts import paths, postprocess as pp, replay_gate as rg  # noqa: E402

lf = d.lf
LANES, NBIN, STRIDE = 6, 32, 2
MODES = int(os.environ.get("ROM_MODES", 256))
TAG = "" if MODES == 256 else f"_r{MODES}"     # run ids and record folders of another mode count
ROOT = Path(f"{paths.DATA}/replay_records")
ROM_BIN = rg.BIN_DIR / "BioReactor-mpi-replay-rom2-wip"
PACKER = Path(__file__).resolve().parents[1] / "rom_pack.py"
PACK_SH = """#!/bin/bash
#SBATCH --job-name=rom-pack --time=10:00:00 --ntasks=1 --cpus-per-task=8 --mem=128G
#SBATCH --exclude={exclude} --output={log}/pack_%j.log
set -euo pipefail
export OMP_NUM_THREADS=8
{python} {packer} {rec} 16 {T:.15f} {n} {stride} {nbin} {modes} {out}
cp {dump} {out}/b{nbin}_r{modes}/replay_start.dump
rm {rec}/flux_rec.*.bin
"""


def submit_site(rpm: float, theta: float, after: str | None, dry: bool, repack: bool = False) -> tuple[str, str, str]:
    site = f"l8_rpm{rpm:g}_th{theta:g}"
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    t_ck = lf.checkpoint_time(ck)
    if abs(t_ck / T - lf.SOURCE_CYCLE) > 0.01:
        raise RuntimeError(f"{src.name}: checkpoint at cycle {t_ck / T:.4f}, expected {lf.SOURCE_CYCLE:g}")
    n = d.replay_cycles(rpm, theta)
    # about 1265 steps per period; a bin must hold more snapshots than modes, so a short record keeps every step
    stride = STRIDE if n * 1265 / (NBIN * STRIDE) > 1.2 * MODES else 1
    rec, out = ROOT / "romall" / (site + TAG), ROOT / "romall_pack" / (site + TAG)
    rid_rec, rid = f"romall{TAG}_rec_{site}", f"romall{TAG}_{site}"
    pr = lf.record_params(sp, rid_rec, t_ck, rec)
    pr.update(n_rec_periods=n, t_end=round((lf.N_MIX + n) * T, 6), _binary=str(d.lf.REC_BIN))
    if dry:
        print(site, "periods", n)
        return "", "", ""
    rec.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    job_rec = "" if repack else lf._submit(pr, ck, "05:00:00", dependency=f"afterany:{after}" if after else None)
    script = rec / "pack.sh"
    script.write_text(PACK_SH.format(exclude=lf.EXCLUDE, log=rec, python=sys.executable, packer=PACKER, rec=rec, T=T,
                                     n=n, stride=stride, nbin=NBIN, modes=MODES, out=out,
                                     dump=rg.scratch_dir(rid_rec) / "replay_start.dump"))
    wait = [f"--dependency=afterok:{job_rec}", "--kill-on-invalid-dep=yes"] if job_rec else []
    job_pack = subprocess.run(["sbatch", "--parsable", *wait, str(script)], check=True, capture_output=True, text=True).stdout.strip()
    packdir = out / f"b{NBIN}_r{MODES}"
    p = lf.replay_params(sp, rid, t_ck + lf.N_MIX * T, packdir)
    p.update(n_rec_periods=n, replay_loop=0, t_end=n * T, _binary=str(ROM_BIN))
    job_rep = lf._submit(p, ck, "04:00:00", dependency=f"afterok:{job_pack}")
    staged = rg.scratch_dir(rid) / "checkpoint.dump"   # the pack job writes the dump the replay starts from
    staged.unlink()
    staged.symlink_to(packdir / "replay_start.dump")
    return job_rec, job_pack, job_rep


def main() -> None:
    dry = "--dry" in sys.argv
    skip = set()
    args = sys.argv[1:]
    if "--skip" in args:
        i = args.index("--skip")
        skip.add(tuple(float(x) for x in args[i + 1].split(",")))
        del args[i:i + 2]
    repack = "--repack" in args            # the full record is still there: pack and replay only
    args = [a for a in args if a not in ("--dry", "--repack")]
    sites = [(float(a), float(b)) for a, b in zip(args[::2], args[1::2])] or sorted(
        lf.conditions(), key=lambda s: d.replay_cycles(*s))
    lanes: list[str | None] = [None] * LANES
    for i, (rpm, theta) in enumerate(s for s in sites if s not in skip):
        jobs = submit_site(rpm, theta, lanes[i % LANES], dry, repack)
        lanes[i % LANES] = jobs[1] or None
        print(f"{rpm:g} {theta:g} jobs {' '.join(jobs)}", flush=True)


if __name__ == "__main__":
    main()
