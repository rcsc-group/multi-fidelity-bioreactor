"""One-period looped replay at all 40 L8 sites, long enough for kLa_1T_50 (C* = 0.5).

Protocol of scripts/replay_lf.py (restart the source checkpoint at cycle 230, release 1 cycle later, record ONE period,
replay it looped), with the current lean binaries and new run ids, so the 2026-10 runs and records stay untouched.
The replay length is 1.25 x the period at which the coupled run reaches C* = 0.5, plus 5.
Usage: drv_loop_allsites.py [--dry] [RPM THETA ...]     (no pairs: all 40 sites)
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import paths, postprocess as pp, replay_gate as rg  # noqa: E402
from scripts import replay_lf as lf  # noqa: E402

lf.REC_ROOT = Path(f"{paths.DATA}/replay_records/lf2")
lf.REC_BIN = rg.BIN_DIR / "BioReactor-mpi-record-full-5b487ab"
lf.REP_BIN = rg.BIN_DIR / "BioReactor-mpi-replay-5b487ab"
lf.EXCLUDE = "node2356,node2410,node2411"
lf.rec_id = lambda rpm, theta: f"lf2rec_l8_rpm{rpm:g}_th{theta:g}"
lf.lf_id = lambda rpm, theta: f"lf2_l8_rpm{rpm:g}_th{theta:g}"


def replay_cycles(rpm: float, theta: float) -> int:
    src = lf.SRC_RUNS / lf.source_id(rpm, theta)
    t, c = pp._compute_c_star(src)
    _, T = pp._t_scales(json.loads((src / "params.json").read_text()))
    return math.ceil(1.25 * (t[np.argmax(c >= 0.5)] - t[np.argmax(c > 0)]) / T) + 5


def main() -> None:
    args = [a for a in sys.argv[1:] if a != "--dry"]
    sites = [(float(a), float(b)) for a, b in zip(args[::2], args[1::2])] or lf.conditions()
    for rpm, theta in sites:
        lf.N_REPLAY_CYCLES = replay_cycles(rpm, theta)
        info = lf.submit_pair(rpm, theta, dry_run="--dry" in sys.argv)
        print(f"{rpm:g} {theta:g} cycles {lf.N_REPLAY_CYCLES}", info.get("job_record", ""), info.get("job_replay", ""),
              flush=True)


if __name__ == "__main__":
    main()
