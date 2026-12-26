"""Two follow-ups of the level-9 test (drv_l9.py), at its conditions that fail on kLa_1T_25.

k16: scripts/replay.py at one of the failing conditions (default 37.5 rpm, theta 4.55; --at RPM THETA) with 16 recorded periods (not 4) and 128 modes per phase bin (not 32),
     the same ratio of modes to snapshots per bin.
coupled: at each of the four failing conditions, the coupled run that matches the replay: the same source checkpoint,
     the same release (1 period after it) and the same length, no record. Run ids l9cpl_*. --at RPM THETA runs one
other condition of the level-9 test.
Usage: drv_l9b.py L9_LOG k16|coupled --main MAIN_CHECKOUT [--binary COUPLED_MPI_BINARY] [--after JOBID] [--dry]
       (run in the checkout whose scripts/replay.py made the level-9 replays; L9_LOG is the output of drv_l9.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp, replay as rp  # noqa: E402
from scripts.simulate import submit_slurm  # noqa: E402

FAILED = [(37.5, 4.55), (36.38, 2.0), (28.84, 2.38), (36.39, 6.45)]
NTASKS, WALLTIME, EXCLUDE = 32, "24:00:00", "node2336,node2356,node2410,node2411"
RELEASE = 1     # rp.RELEASE_CYCLES


def sources(log: Path, checkout: Path) -> dict:
    """(rpm, theta) -> (source run, replayed periods). 36.38/2 ran before the log: its values are in its replay run."""
    out = {}
    for line in log.read_text().splitlines():
        if line.startswith("{"):
            d = json.loads(line)
            out[(d["rpm"], d["theta"])] = (Path(d["source"]), d["cycles"])
    first = checkout / "runs" / "l9rep_rpm36.38_th2_replay"
    if (36.38, 2.0) not in out:
        params = json.loads((first / "params.json").read_text())
        import drv_l9
        src = next(s[2] for s in drv_l9.candidates(Path(sys.argv[sys.argv.index("--main") + 1]) / "runs")
                   if (s[0], s[1]) == (36.38, 2.0))
        out[(36.38, 2.0)] = (src, round(params["t_end"] / pp._t_scales(params)[1]))
    return out


def main() -> None:
    checkout = Path(__file__).resolve().parents[2]
    runs = checkout / "runs"
    src = sources(Path(sys.argv[1]), checkout)
    dry = "--dry" in sys.argv
    if sys.argv[2] == "k16":
        rp.MODES = 128
        k = sys.argv.index("--at") + 1 if "--at" in sys.argv else 0
        rpm, theta = (float(sys.argv[k]), float(sys.argv[k + 1])) if k else FAILED[0]
        source, cycles = src[(rpm, theta)]
        info = rp.submit(source, f"l9k16_rpm{rpm:g}_th{theta:g}", periods=16, cycles=cycles, ntasks=NTASKS,
                         walltime=WALLTIME, exclude=EXCLUDE, pack_mem="120G", dry=dry)
        print(json.dumps(info), flush=True)
        return
    binary = Path(sys.argv[sys.argv.index("--binary") + 1])
    after = sys.argv[sys.argv.index("--after") + 1] if "--after" in sys.argv else None
    k = sys.argv.index("--at") + 1 if "--at" in sys.argv else 0
    for rpm, theta in [(float(sys.argv[k]), float(sys.argv[k + 1]))] if k else FAILED:
        source, cycles = src[(rpm, theta)]
        params = json.loads((source / "params.json").read_text())
        dump = source / "checkpoint.dump"
        rid = f"l9cpl_rpm{rpm:g}_th{theta:g}"
        # No label argument: these sources have time-only labels, so the *_prev keys it adds are the right ones.
        p = rp.record_params(params, rid, rp.checkpoint_time(dump), Path("."), 1, binary)
        del p["n_rec_periods"], p["rec_dir"]
        p["t_end"] = round((RELEASE + cycles) * pp._t_scales(params)[1], 6)
        job = "" if dry else submit_slurm(
            p, project_root=checkout, runs_root=runs, template=checkout / "config" / "slurm_mpi_template.sh", cpus=1,
            ntasks=NTASKS, mem="4G", walltime=WALLTIME, exclude=EXCLUDE, mpi_scratch_root=rp.MPI_SCRATCH,
            checkpoint=str(dump), dependency=f"afterok:{after}" if after else None)
        print(json.dumps({"rpm": rpm, "theta": theta, "run": rid, "source": source.name, "cycles": cycles,
                          "job": job}), flush=True)


if __name__ == "__main__":
    main()
