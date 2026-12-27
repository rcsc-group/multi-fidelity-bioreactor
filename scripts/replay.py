"""Oxygen transfer and mixing time from a few recorded flow periods (record, compress, looped replay).

Oxygen and the tracer do not change the flow. So a developed flow is recorded for K rocking periods, the record is
compressed (POD of the face fluxes, one basis per phase of the period), and a last job solves only the volume fraction
and the scalars on it, repeated until the run is long enough, with MERGE recorded time steps taken as one. See
docs_site/how-to/replay-scalars.md for what this saves and how accurate it is.

    replay.py submit SOURCE_RUN --id NAME [--cycles N]     three chained Slurm jobs: record, pack, replay
    replay.py submit ... --releases 4                      four replays with shifted releases, and their mean
    replay.py combine NAME                                 that mean (submitted by --releases itself)
    replay.py clean NAME                                   delete the compressed record of NAME (the results stay)

SOURCE_RUN is the folder of a finished coupled run (params.json, checkpoint.dump) whose flow is developed; the new
run has the same physics. Results: RUNS_ROOT/NAME_replay/results.json (kLa_1T_10, kLa_1T_25, kLa_1T_50, dtmix_0.50).
Build first: make build-mpi-record build-mpi-replay
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts import paths  # noqa: E402  (machine-specific folders)
from scripts import postprocess as pp  # noqa: E402
from scripts.replay_gate import binary_is_current  # noqa: E402
from scripts.simulate import submit_slurm  # noqa: E402

RECORD_BIN = ROOT / "build" / "BioReactor-mpi-record"
REPLAY_BIN = ROOT / "build" / "BioReactor-mpi-replay"
REC_ROOT = Path(f"{paths.DATA}/replay_records")
PACKER = ROOT / "scripts" / "rom_pack.py"
MPI_SCRATCH = Path(f"{paths.SCRATCH}/mpi_runs")
RELEASE_CYCLES = 1      # oxygen and tracer are released this many periods after the source checkpoint
PERIODS = 4             # recorded periods (diary 2026-12-23: 4 pass 24 of 40 sites on all four values, 1 pass 17)
NBIN, MODES = 32, 32    # POD: phase bins of the period, modes per bin (diary 2026-12-25: equals the raw record)
QOIS = ("kLa_1T_10", "kLa_1T_25", "kLa_1T_50", "dtmix_0.50")
MERGE = 2               # recorded steps per replay step, at most (diary 2026-12-25: 4 is less accurate)
CFL = 0.5               # a merged step stops before its VOF CFL number passes this (vof.h's bound)
MIN_THETA = 2.38        # lowest rocking angle (degrees) with a passing level-9 test; 2 degrees fails (diary)


def checkpoint_time(dump: Path) -> float:
    """Non-dimensional time in the first 8 bytes of a Basilisk dump (what the solver reads)."""
    return float(np.fromfile(dump, dtype="<f8", count=1)[0])


def replay_length(source: Path, params: dict) -> int:
    """Periods to replay: 1.25 x the periods the source run took from the release to C* = 0.5, plus 5."""
    _, period = pp._t_scales(params)
    try:
        t, c = pp._compute_c_star(source)
    except (FileNotFoundError, ValueError):
        t, c = np.empty(0), np.empty(0)
    if not np.any(c >= 0.5):
        raise ValueError(f"{source.name} has no oxygen curve up to C* = 0.5: give --cycles")
    return math.ceil(1.25 * (t[np.argmax(c >= 0.5)] - t[np.argmax(c > 0)]) / period) + 5


def checkpoint_label(source: Path) -> dict:
    """The label next to the source dump (checkpoint.phase). The solver refuses a restart without it."""
    label = source / "checkpoint.phase"
    if not label.exists():
        raise ValueError(f"{source.name} has no checkpoint.phase next to checkpoint.dump (a run made before the "
                         "label): continue it once with a current binary, then use the continuation")
    return json.loads(label.read_text())


def record_params(source: dict, run_id: str, t_checkpoint: float, rec_dir: Path, periods: int,
                  binary: Path = RECORD_BIN, label: dict | None = None) -> dict:
    """Coupled restart from the source checkpoint: release after RELEASE_CYCLES periods, then record `periods`."""
    p = {k: v for k, v in source.items() if not k.startswith("_") and not k.endswith("_prev") and k not in ("next_run_id", "restart_continue", "t_rec0")}
    _, period = pp._t_scales(source)
    p.update(run_id=run_id, t_checkpoint=t_checkpoint, t_end=round((RELEASE_CYCLES + periods) * period, 6),
             n_mix_cycles=RELEASE_CYCLES, n_rec_periods=periods, rec_dir=str(rec_dir), _binary=str(binary))
    # A label that names the forcing (omega_b) is the only source allowed; an older one (time only) needs *_prev.
    if "omega_b" not in (label or {}):
        for key in ("omega_b", "theta_max", "phi_angular", "amplitude_h", "phi_horizontal", "omega_h"):
            if key in source:
                p[f"{key}_prev"] = source[key]
    return p


def replay_params(record: dict, run_id: str, cycles: int, rec_dir: Path, merge: int = MERGE,
                  binary: Path = REPLAY_BIN, release: int | None = None) -> dict:
    """Looped replay of the record in `rec_dir`, `cycles` periods long, from the release on. With `release` = m the
    replay drops the dumped scalars and releases them itself m periods after its start (and runs m periods more)."""
    _, period = pp._t_scales(record)
    p = {k: v for k, v in record.items() if k not in ("t_end", "n_mix_cycles")}
    p.update(run_id=run_id, n_mix_cycles=0, t_checkpoint=record["t_checkpoint"] + RELEASE_CYCLES * period,
             t_end=cycles * period, restart_continue=1, replay_loop=1, replay_scalar_level=record["fidelity"],
             rec_dir=str(rec_dir), replay_merge=merge, replay_cfl=CFL,
             _binary=str(binary))
    if release is not None:
        p.update(replay_release=1, n_mix_cycles=release, t_end=(cycles + release) * period)
    return p


def pack_script(rec_dir: Path, pack_dir: Path, start_dump: Path, ntasks: int, period: float, periods: int,
                mem: str, walltime: str, exclude: str | None) -> str:
    """Batch script of the pack job. The full record is deleted only after the packed one is complete."""
    packed = pack_dir / f"b{NBIN}_r{MODES}"
    lines = ["#!/bin/bash",
             "#SBATCH --job-name=rom-pack --ntasks=1 --cpus-per-task=8",
             f"#SBATCH --time={walltime} --mem={mem} --output={pack_dir}/pack_%j.log"]
    if exclude:
        lines.append(f"#SBATCH --exclude={exclude}")
    lines += ["set -euo pipefail",
              "export OMP_NUM_THREADS=8",
              f"{sys.executable} {PACKER} {rec_dir} {ntasks} {period:.15f} {periods} 1 {NBIN} {MODES} {pack_dir}",
              f"cp {start_dump} {packed}/replay_start.dump",
              f"rm {rec_dir}/flux_rec.*.bin"]
    return "\n".join(lines) + "\n"


def combine(runs_root: Path, name: str) -> dict:
    """Mean over the releases of every number all of them have; written to RUNS_ROOT/NAME_replay/results.json."""
    parts = sorted(Path(runs_root).glob(f"{name}_replay_r*/results.json"))
    if not parts:
        raise FileNotFoundError(f"no release results for {name} under {runs_root}")
    got = [json.loads(p.read_text()) for p in parts]
    mean = {}
    for key in got[0]:
        values = [g.get(key) for g in got]
        if all(isinstance(v, (int, float)) and math.isfinite(v) for v in values):
            mean[key] = sum(values) / len(values)
    mean["releases"] = {p.parent.name: {q: g.get(q) for q in QOIS} for p, g in zip(parts, got)}
    out = Path(runs_root) / f"{name}_replay"
    out.mkdir(parents=True, exist_ok=True)
    (out / "results.json").write_text(json.dumps(mean, indent=1))
    return mean


def submit(source: Path, name: str, *, periods: int = PERIODS, cycles: int | None = None, runs_root: Path | None = None,
           ntasks: int = 16, mem: str = "4G", walltime: str = "05:00:00", exclude: str | None = None,
           merge: int = MERGE, pack_mem: str = "64G", releases: int = 1,
           record_bin: Path = RECORD_BIN, replay_bin: Path = REPLAY_BIN, dry: bool = False) -> dict:
    """Submit the record, pack and replay jobs, each after the one before ends OK. Returns what was (or would be)
    submitted."""
    source, runs_root = Path(source).resolve(), Path(runs_root or ROOT / "runs").resolve()
    params = json.loads((source / "params.json").read_text())
    dump = source / "checkpoint.dump"
    theta = params["theta_max"][0]
    if theta < MIN_THETA:
        warnings.warn(f"theta_max = {theta:g} degrees is below {MIN_THETA}: at 2 degrees the replay gave kLa at "
                      "C* = 0.25 26 % low (level 9). Run the coupled solver there.", stacklevel=2)
    if periods < 1 or merge < 1 or releases < 1:
        raise ValueError("periods, merge and releases must be 1 or more")
    cycles = cycles or replay_length(source, params)
    rec_dir = REC_ROOT / name
    pack_dir = rec_dir / "pack"
    rec = record_params(params, f"{name}_record", checkpoint_time(dump), rec_dir, periods, record_bin,
                        checkpoint_label(source))
    packed = pack_dir / f"b{NBIN}_r{MODES}"
    reps = [replay_params(rec, f"{name}_replay", cycles, packed, merge, replay_bin)] if releases == 1 else [
        replay_params(rec, f"{name}_replay_r{m}", cycles, packed, merge, replay_bin, release=m) for m in range(releases)]
    info = dict(record=rec["run_id"], replay=f"{name}_replay", rec_dir=str(rec_dir), cycles=cycles, periods=periods,
                merge=merge, releases=releases)
    if dry:
        return info
    for b in (record_bin, replay_bin):
        if not binary_is_current(b, ROOT / "src"):
            raise RuntimeError(f"{b} is missing or older than src/: make build-mpi-record build-mpi-replay")
    taken = [d for d in (runs_root / rec["run_id"], runs_root / info["replay"], *(runs_root / r["run_id"] for r in reps),
                         rec_dir) if d.exists()]
    if taken:
        raise FileExistsError(f"{taken[0]} exists: pick another --id")
    pack_dir.mkdir(parents=True)
    job = dict(project_root=ROOT, runs_root=runs_root, template=ROOT / "config" / "slurm_mpi_template.sh", cpus=1,
               ntasks=ntasks, mem=mem, walltime=walltime, exclude=exclude, mpi_scratch_root=MPI_SCRATCH)
    info["job_record"] = submit_slurm(rec, checkpoint=str(dump), **job)
    script = pack_dir / "pack.sh"
    script.write_text(pack_script(rec_dir, pack_dir, MPI_SCRATCH / rec["run_id"] / "replay_start.dump", ntasks,
                                  pp._t_scales(params)[1], periods, pack_mem, walltime, exclude))
    info["job_pack"] = subprocess.run(
        ["sbatch", "--parsable", f"--dependency=afterok:{info['job_record']}", "--kill-on-invalid-dep=yes",
         str(script)], check=True, capture_output=True, text=True).stdout.strip()
    # submit_slurm copies the checkpoint at submission, but the record's replay_start.dump does not exist yet: stage
    # the source dump, then replace the copy by a link. The replays start only after the pack job ended OK.
    jobs = []
    for rep in reps:
        jobs.append(submit_slurm(rep, checkpoint=str(dump), dependency=f"afterok:{info['job_pack']}", **job))
        staged = MPI_SCRATCH / rep["run_id"] / "checkpoint.dump"
        staged.unlink()
        staged.symlink_to(packed / "replay_start.dump")
    info["job_replay"] = jobs[0] if releases == 1 else jobs
    if releases > 1:
        info["job_combine"] = subprocess.run(
            ["sbatch", "--parsable", f"--dependency=afterok:{':'.join(jobs)}", "--kill-on-invalid-dep=yes",
             "--job-name=replay-combine", "--time=00:10:00", "--mem=2G", f"--output={pack_dir}/combine_%j.log",
             f"--wrap={sys.executable} {Path(__file__).resolve()} combine {name} --runs-root {runs_root}"],
            check=True, capture_output=True, text=True).stdout.strip()
    return info


def clean(name: str) -> Path:
    """Delete the records of `name` (they can be made again from the source run)."""
    rec_dir = REC_ROOT / name
    records = [*rec_dir.glob("flux_rec.*.bin"), *rec_dir.glob("pack/*/flux_rom.coef")]
    if not name or rec_dir.parent != REC_ROOT or not records:
        raise ValueError(f"no flux record in {rec_dir}")
    shutil.rmtree(rec_dir)
    return rec_dir


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    s = sub.add_parser("submit")
    s.add_argument("source", type=Path)
    s.add_argument("--id", required=True, dest="name")
    s.add_argument("--periods", type=int, default=PERIODS)
    s.add_argument("--cycles", type=int, help="periods to replay (default: from the source run's oxygen curve)")
    s.add_argument("--runs-root", type=Path)
    s.add_argument("--ntasks", type=int, default=16)
    s.add_argument("--mem", default="4G")
    s.add_argument("--walltime", default="05:00:00")
    s.add_argument("--exclude", help="Slurm nodes not to use")
    s.add_argument("--merge", type=int, default=MERGE, help="recorded steps per replay step (1: no merging)")
    s.add_argument("--pack-mem", default="64G", help="memory of the pack job")
    s.add_argument("--releases", type=int, default=1,
                   help="replays with the release 0, 1, ... periods after the start; results are their mean")
    s.add_argument("--record-bin", type=Path, default=RECORD_BIN)
    s.add_argument("--replay-bin", type=Path, default=REPLAY_BIN)
    s.add_argument("--dry", action="store_true")
    sub.add_parser("clean").add_argument("name")
    c = sub.add_parser("combine")
    c.add_argument("name")
    c.add_argument("--runs-root", type=Path, default=ROOT / "runs")
    a = vars(ap.parse_args(argv))
    command = a.pop("command")
    if command == "clean":
        print("deleted", clean(a["name"]))
    elif command == "combine":
        print(json.dumps(combine(a["runs_root"], a["name"]), indent=1))
    else:
        print(json.dumps(submit(a.pop("source"), a.pop("name"), **a), indent=1))


if __name__ == "__main__":
    main()
