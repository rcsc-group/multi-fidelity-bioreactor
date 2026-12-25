"""QoIs of the four releases of drv_q5_releases.py, one CSV row per site and release ("plain": the check runs).

A run that stops before t_end, or does not exist, gets ok=0 and no values.
Usage: grade_q5.py OUT.csv   (from a folder that holds grade_loop_allsites.py)
"""
import csv
import json
import sys

import grade_loop_allsites as g
from scripts import postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

CHECK = {(15.0, 7.0), (35.0, 9.0)}


def main() -> None:
    rows = []
    for rpm, theta in lf.conditions():
        for m in (0, 1, 2, 3, "plain") if (rpm, theta) in CHECK else (0, 1, 2, 3):
            name = f"q5plain_l8_rpm{rpm:g}_th{theta:g}" if m == "plain" else f"q5r{m}_l8_rpm{rpm:g}_th{theta:g}"
            row = {"rpm": rpm, "theta": theta, "release": m, "ok": 0, **{q: "" for q in g.QOIS}}
            rows.append(row)
            try:
                run = rg.run_dir(name)
                params = json.loads((run / "params.json").read_text())
                t = pp._compute_c_star(run)[0]
                end = params["t_checkpoint"] + params["t_end"]          # the series is in absolute time
                if t[-1] < end - 0.5 * pp._t_scales(params)[1]:
                    print(name, f"stopped at t={t[-1]:.4g} of {end:.4g}")
                    continue
                row.update(g.qois(run), ok=1)
            except (FileNotFoundError, ValueError, IndexError) as e:
                print(name, "FAILED", e)
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{sum(r['ok'] for r in rows)} of {len(rows)} runs complete")


if __name__ == "__main__":
    main()
