"""Level 9, 36.38 rpm, theta 2: a 42-period uncompressed record, replayed ONCE (the loop test).

Same source, release and replay length as l9raw_rpm36.38_th2 (drv_l9raw.py); the record is as long as the replay, so no
period repeats. The record run is itself a coupled run with oxygen: it is the control against the matched coupled run.
Run ids l9once_*. The record (about 1.1 TB) stays in replay_records/l9once_rpm36.38_th2: delete it after grading.
Usage: drv_l9once.py MAIN_CHECKOUT   (same checkout as drv_l9b.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp, replay as rp  # noqa: E402
from scripts.simulate import submit_slurm  # noqa: E402
import drv_l9  # noqa: E402

NTASKS, WALLTIME, EXCLUDE = 32, "24:00:00", "node2336,node2356,node2410,node2411"
NAME = "l9once_rpm36.38_th2"


def main() -> None:
    checkout = Path(__file__).resolve().parents[2]
    source = next(s[2] for s in drv_l9.candidates(Path(sys.argv[1]) / "runs") if (s[0], s[1]) == (36.38, 2.0))
    params = json.loads((source / "params.json").read_text())
    dump = source / "checkpoint.dump"
    old = json.loads((checkout / "runs" / "l9rep_rpm36.38_th2_replay" / "params.json").read_text())
    cycles = round(old["t_end"] / pp._t_scales(params)[1])
    rec_dir = rp.REC_ROOT / NAME
    rec = rp.record_params(params, f"{NAME}_record", rp.checkpoint_time(dump), rec_dir, cycles,
                           checkout / "build" / "BioReactor-mpi-record")
    rep = rp.replay_params(rec, f"{NAME}_replay", cycles, rec_dir, 1, checkout / "build" / "BioReactor-mpi-replay")
    rec_dir.mkdir(parents=True)
    job = dict(project_root=checkout, runs_root=checkout / "runs",
               template=checkout / "config" / "slurm_mpi_template.sh", cpus=1, ntasks=NTASKS, mem="4G",
               walltime=WALLTIME, exclude=EXCLUDE, mpi_scratch_root=rp.MPI_SCRATCH)
    j1 = submit_slurm(rec, checkpoint=str(dump), **job)
    # as scripts/replay.py: the record's replay_start.dump does not exist yet, so stage the source dump and link it
    j2 = submit_slurm(rep, checkpoint=str(dump), dependency=f"afterok:{j1}", **job)
    staged = rp.MPI_SCRATCH / rep["run_id"] / "checkpoint.dump"
    staged.unlink()
    staged.symlink_to(rp.MPI_SCRATCH / rec["run_id"] / "replay_start.dump")
    print(json.dumps({"source": source.name, "cycles": cycles, "job_record": j1, "job_replay": j2}))


if __name__ == "__main__":
    main()
