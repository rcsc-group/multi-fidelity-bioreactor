"""POD ROM (romall_l8_*) against the matched coupled run (lf2ref_l8_*) at every site that has a result.

Run from a folder that holds grade_loop_allsites.py.  Usage: grade_rom_allsites.py OUT.csv
"""
import csv
import sys

import numpy as np

import grade_loop_allsites as g
from scripts import replay_gate as rg, replay_lf as lf


def main() -> None:
    rows = []
    for rpm, theta in lf.conditions():
        site = f"l8_rpm{rpm:g}_th{theta:g}"
        if not (rg.run_dir(f"romall_{site}") / "results.json").exists():
            continue
        a, b = g.qois(rg.run_dir(f"romall_{site}")), g.qois(rg.run_dir(f"lf2ref_{site}"))
        rows.append(dict(rpm=rpm, theta=theta, **{q: a[q] for q in g.QOIS}, **{"hf_" + q: b[q] for q in g.QOIS}))
    print("sites graded", len(rows))
    for q in g.QOIS:
        e = np.array([100 * (r[q] / r["hf_" + q] - 1) for r in rows])
        e = np.abs(e[np.isfinite(e)])
        if e.size:
            print(f"{q:>11}: n {e.size} within 5 %: {np.sum(e <= 5)} median {np.median(e):.2f} % max {e.max():.2f} %")
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
