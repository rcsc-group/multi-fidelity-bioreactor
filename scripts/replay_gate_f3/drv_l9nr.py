"""The 4-period level-9 replay at 36.38 rpm, theta 2 again, from the same packed record, with a replay binary built
-DREPLAY_RESET_F=0 (no reset of f when the record restarts). Run id l9nr_rpm36.38_th2_replay.

Usage: drv_l9nr.py NORESET_REPLAY_BINARY   (same checkout as drv_l9b.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import replay as rp  # noqa: E402
from scripts.simulate import submit_slurm  # noqa: E402

NTASKS, WALLTIME, EXCLUDE = 32, "24:00:00", "node2336,node2356,node2410,node2411"


def main() -> None:
    checkout = Path(__file__).resolve().parents[2]
    p = json.loads((checkout / "runs" / "l9rep_rpm36.38_th2_replay" / "params.json").read_text())
    p = {k: v for k, v in p.items() if not k.startswith("_")}
    p.update(run_id="l9nr_rpm36.38_th2_replay", _binary=str(Path(sys.argv[1]).resolve()))
    job = submit_slurm(p, project_root=checkout, runs_root=checkout / "runs",
                       template=checkout / "config" / "slurm_mpi_template.sh", cpus=1, ntasks=NTASKS, mem="4G",
                       walltime=WALLTIME, exclude=EXCLUDE, mpi_scratch_root=rp.MPI_SCRATCH,
                       checkpoint=str(Path(p["rec_dir"]) / "replay_start.dump"))
    print(json.dumps({"run": p["run_id"], "job": job}))


if __name__ == "__main__":
    main()
