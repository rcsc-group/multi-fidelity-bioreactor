"""60-period L8 record at 32.5 rpm (ROM_RPM env: other speed), theta 7, for kLa_1T_50 (replay of 22 periods never reaches C* = 0.5).
Protocol of scripts/replay_lf.py: restart the kmix_l8_rpm32.5 checkpoint (cycle 230), release 1 cycle later, record
N_REC periods from the release; the record run is itself the coupled reference (record builds are passive).
Usage:
  drv_rom60.py record  [--dry]                           submit the record job (16 ranks)
  drv_rom60.py replay  REC_DIR RUN_ID K LOOP CYCLES [--dry]   replay K periods of REC_DIR (LOOP 0: once; 1: looped)
After the record job, copy <MPI scratch>/<record run>/replay_start.dump into REC_DIR (the replay restarts from it).
"""
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import paths, postprocess as pp, replay_gate as rg  # noqa: E402
from scripts import replay_lf as lf  # noqa: E402

N_REC = 60
RPM, THETA = float(os.environ.get("ROM_RPM", 32.5)), 7.0      # ROM_RPM=37.5 for the second speed
NTASKS = int(os.environ.get("ROM_NTASKS", 16))       # ROM_NTASKS=8: round-off repeat of the coupled run
REC_ID = f"romrec60_l8_rpm{RPM:g}_th7" + ("" if NTASKS == 16 else f"_np{NTASKS}")
REC_DIR = Path(f"{paths.DATA}/replay_records/{REC_ID}")
BIN_REC = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
# ROM_BIN: a compact record needs a binary with the ROM reader (src/replay.h), e.g. BioReactor-mpi-replay-rom-wip
BIN_REP = rg.BIN_DIR / os.environ.get("ROM_BIN", "BioReactor-mpi-replay-full-5b487ab")
lf.EXCLUDE = "node2356,node2410,node2411"   # replay_lf excludes only node2356
lf.NTASKS = NTASKS


def main() -> None:
    mode, dry = sys.argv[1], "--dry" in sys.argv
    args = [a for a in sys.argv[2:] if a != "--dry"]
    src = lf.SRC_RUNS / lf.source_id(RPM, THETA)
    ck = src / "checkpoint.dump"
    sp = json.loads((src / "params.json").read_text())
    _, T = pp._t_scales(sp)
    t_ck = lf.checkpoint_time(ck)
    if abs(t_ck / T - lf.SOURCE_CYCLE) > 0.01:
        raise RuntimeError(f"{src.name}: checkpoint at cycle {t_ck / T:.4f}, expected {lf.SOURCE_CYCLE:g}")
    if mode == "record":
        p = lf.record_params(sp, REC_ID, t_ck, REC_DIR)
        p.update(n_rec_periods=N_REC, t_end=round((lf.N_MIX + N_REC) * T, 6), _binary=str(BIN_REC))
        wall = "05:00:00"
        checkpoint = ck
        if not dry:
            REC_DIR.mkdir(parents=True, exist_ok=True)
    else:
        rec_dir, rid, k, loop, cycles = Path(args[0]), args[1], int(args[2]), int(args[3]), float(args[4])
        p = lf.replay_params(sp, rid, t_ck + lf.N_MIX * T, rec_dir)
        p.update(n_rec_periods=k, replay_loop=loop, t_end=cycles * T, _binary=str(BIN_REP))
        wall = "02:00:00"
        checkpoint = rec_dir / "replay_start.dump"
    summary = {k: p[k] for k in ("run_id", "fidelity", "omega_b", "theta_max", "t_checkpoint", "t_end", "n_mix_cycles",
                                 "n_rec_periods", "rec_dir", "_binary") if k in p}
    print(json.dumps(summary, indent=1), "walltime", wall, "checkpoint", checkpoint, "T", T)
    if dry:
        return
    print("job", lf._submit(p, checkpoint, wall), flush=True)


if __name__ == "__main__":
    main()
