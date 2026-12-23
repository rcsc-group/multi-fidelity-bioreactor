"""Looped one-period replay (drv_loop_allsites.py) against the coupled run of each of the 40 L8 sites.

Both sides are post-processed here from their time series with today's functions (nothing is written into a run).
The coupled runs released at cycle 80 and the loop records at cycle 231, so the error includes a release effect.
With --ref the reference is the same-protocol coupled run (drv_loop_allsites.py --ref).
With --reset the replay graded is lf2rst_* (f reset at each loop restart), against the matched reference.
LOOP_TAG=k4 (env) grades the runs of drv_loop_allsites.py LOOP_K=4.
Usage: grade_loop_allsites.py [--ref] [--reset] [OUT.csv]
"""
import csv
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp, replay_gate as rg  # noqa: E402
from scripts import replay_lf as lf  # noqa: E402

QOIS = {"kLa_1T_10": 0.10, "kLa_1T_25": 0.25, "kLa_1T_50": 0.50, "dtmix_0.50": None}


def qois(run: Path) -> dict:
    params = json.loads((run / "params.json").read_text())
    t_bio, t_per = pp._t_scales(params)
    t, c = pp._compute_c_star(run)
    out = {q: pp._kla_period_at_threshold(t, c, th, t_per) * 3600.0 / t_bio for q, th in QOIS.items() if th}
    out["dtmix_0.50"] = pp._compute_mixing_metrics(run, params).get("dtmix_0.50", float("nan"))
    return out


def main() -> None:
    rows = []
    for rpm, theta in lf.conditions():
        row = {"rpm": rpm, "theta": theta}
        try:
            tag = "rst" if "--reset" in sys.argv else os.environ.get("LOOP_TAG", "")
            a = qois(rg.run_dir(f"lf2{tag}_l8_rpm{rpm:g}_th{theta:g}"))
            b = qois(rg.run_dir(f"lf2ref_l8_rpm{rpm:g}_th{theta:g}") if "--ref" in sys.argv
                     else lf.SRC_RUNS / lf.source_id(rpm, theta))
        except (FileNotFoundError, ValueError) as e:
            print(rpm, theta, "FAILED", e)
            continue
        for q in QOIS:
            row[q], row["hf_" + q] = a[q], b[q]
            row["err_" + q] = 100 * (a[q] / b[q] - 1)
        rows.append(row)
    print("sites graded", len(rows))
    for q in QOIS:
        e = np.array([r["err_" + q] for r in rows])
        ok = np.isfinite(e)
        a = np.abs(e[ok])
        print(f"{q:>11}: with value {ok.sum():2d} | within 5 %: {np.sum(a <= 5):2d} | median |err| {np.median(a):5.1f} % | "
              f"max {a.max():6.1f} % | median signed {np.median(e[ok]):+5.1f} %")
    good = [r for r in rows if all(np.isfinite(r["err_" + q]) and abs(r["err_" + q]) <= 5 for q in QOIS)]
    print("sites with all four within 5 %:", len(good))
    for theta in lf.THETAS:
        print(f"theta {theta:g}: " + "  ".join(
            f"{r['rpm']:g}:" + "".join("." if abs(r["err_" + q]) <= 5 else ("-" if not np.isfinite(r["err_" + q]) else "X")
                                       for q in QOIS) for r in rows if r["theta"] == theta))
    out = [a for a in sys.argv[1:] if not a.startswith("--")]
    if out:
        with open(out[0], "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
