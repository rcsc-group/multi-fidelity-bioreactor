"""The level-8 diagnosis at 36.38 rpm, theta 2 (drv_l8_th2.py): each replay against the matched coupled run.

One CSV row per run: the four QoIs, the rate over periods 20-40, ok, and the rate per period in 2-period blocks.
Usage: grade_l8d.py OUT.csv   (same checkout as drv_l8_th2.py)
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp  # noqa: E402
from grade_l9b import measure  # noqa: E402

RUNS = ["l8d_coupled", "l8d_k4_replay", "l8d_nr_replay", "l8d_k16_replay"]


def blocks(run: Path) -> list:
    """-d ln(1 - C*) per period, x100, over periods 0-2, 2-4, ... after the release."""
    period = pp._t_scales(json.loads((run / "params.json").read_text()))[1]
    t, c = pp._compute_c_star(run)
    n = (t - t[np.argmax(c > 0)]) / period
    edges = np.arange(0, min(n[-1], 40) + 1e-6, 2)
    return list(-np.diff(np.log(1 - np.interp(edges, n, c))) / 2 * 100)


def main() -> None:
    runs = Path(__file__).resolve().parents[2] / "runs"
    rows = [{"run": name, **measure(runs / name, True), "blocks": " ".join(f"{x:.3f}" for x in blocks(runs / name))}
            for name in RUNS]
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ref = rows[0]
    keys = [k for k in ref if k not in ("run", "blocks", "ok")]
    for r in rows:
        print(f"{r['run']:16s} ok={r['ok']} " + " ".join(f"{k}={r[k]:.5g}" for k in keys))
        if r is not ref:
            print("   error % " + " ".join(f"{k}={100 * (r[k] / ref[k] - 1):+.1f}" for k in keys))
        print("   blocks " + r["blocks"])


if __name__ == "__main__":
    main()
