"""ROM-record replay at L8, 32.5 rpm, theta 7: replay a flux record (full or ROM-truncated) for 22 cycles, 16 ranks.
Usage: drv_rom_replay.py REC_DIR K LOOP RUN_ID WALLTIME [BINARY_NAME [CYCLES [SRC_DIR]]]   (defaults BioReactor-mpi-replay-5b487ab, 22)
  LOOP=1: loop the first K recorded periods (n_rec_periods=K); LOOP=0: play K periods once (K=22: exact replay).
Submits one job (node2356 excluded) and prints its id. The start dump is REC_DIR/replay_start.dump."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import replay_gate as rg  # noqa: E402

rec_dir, k, loop, rid, wall = Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
binary = sys.argv[6] if len(sys.argv) > 6 else "BioReactor-mpi-replay-5b487ab"
p = rg.make_params(rid, rg.BIN_DIR / binary, fidelity=8, n_mix_cycles=0, post_cycles=0,
                   rpm=32.5, theta=7.0)
t_per = rg.t_period(p)
p.update(t_checkpoint=80 * t_per, restart_continue=1, n_rec_periods=k, replay_loop=loop, rec_dir=str(rec_dir),
         replay_scalar_level=8, replay_diag=0, replay_project_flux=0)
cycles = float(sys.argv[7]) if len(sys.argv) > 7 else 22.0   # kLa_1T_50 needs more than 22 cycles (loop only)
p["t_end"] = cycles * t_per
src = Path(sys.argv[8]) if len(sys.argv) > 8 else rg.ROOT / "src"   # sources the binary was built from (staleness check)
job = rg.submit(p, src=src, checkpoint=rec_dir / "replay_start.dump", walltime=wall, ntasks=16, mem="4G",
                exclude="node2356,node2410,node2411")
print("job", job, flush=True)
