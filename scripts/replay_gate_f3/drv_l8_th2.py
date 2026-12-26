"""Level-8 diagnosis of the level-9 replay error at 36.38 rpm, theta 2: matched coupled run and three replays.

coupled: restart from the source checkpoint, release 1 period after it, CYCLES periods, no record (l8d_coupled).
k4: scripts/replay.py as it is (l8d_k4). nr: the same with a replay binary built -DREPLAY_RESET_F=0 (l8d_nr).
k16: 16 recorded periods, 128 modes per bin (l8d_k16).
Usage: drv_l8_th2.py SOURCE_RUN COUPLED_MPI_BINARY NORESET_REPLAY_BINARY   (same checkout as drv_l9b.py)
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp, replay as rp  # noqa: E402
from scripts.simulate import submit_slurm  # noqa: E402

CYCLES = 42     # as the level-9 runs at this condition
NTASKS, WALLTIME, EXCLUDE = 16, "24:00:00", "node2336,node2356,node2410,node2411"


def main() -> None:
    source, coupled, noreset = map(lambda a: Path(a).resolve(), sys.argv[1:4])
    checkout = Path(__file__).resolve().parents[2]
    params = json.loads((source / "params.json").read_text())
    dump = source / "checkpoint.dump"
    p = rp.record_params(params, "l8d_coupled", rp.checkpoint_time(dump), Path("."), 1, coupled)
    del p["n_rec_periods"], p["rec_dir"]
    p["t_end"] = round((rp.RELEASE_CYCLES + CYCLES) * pp._t_scales(params)[1], 6)
    job = submit_slurm(p, project_root=checkout, runs_root=checkout / "runs",
                       template=checkout / "config" / "slurm_mpi_template.sh", cpus=1, ntasks=NTASKS, mem="4G",
                       walltime=WALLTIME, exclude=EXCLUDE, mpi_scratch_root=rp.MPI_SCRATCH, checkpoint=str(dump))
    print(json.dumps({"run": "l8d_coupled", "job": job}), flush=True)
    common = dict(cycles=CYCLES, ntasks=NTASKS, walltime=WALLTIME, exclude=EXCLUDE)
    print(json.dumps(rp.submit(source, "l8d_k4", **common)), flush=True)
    print(json.dumps(rp.submit(source, "l8d_nr", replay_bin=noreset, **common)), flush=True)
    rp.MODES = 128
    print(json.dumps(rp.submit(source, "l8d_k16", periods=16, **common)), flush=True)


if __name__ == "__main__":
    main()
