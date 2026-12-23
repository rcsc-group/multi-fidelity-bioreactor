"""The phase-binned POD ROM at the two sites where it was run, with the coupled run it was built from.

256 modes per bin; 32 bins at 37.5 rpm (8 bins fail there), 8 bins at 32.5 rpm. Run from a folder that holds
grade_loop_allsites.py.  Usage: grade_rom_sites.py OUT.csv
"""
import csv
import sys

import grade_loop_allsites as g
from scripts import replay_gate as rg

SITES = {(37.5, 7.0): "rom375_b32_r256", (32.5, 7.0): "rom325_b8_r256"}


def main() -> None:
    rows = []
    for (rpm, theta), run in SITES.items():
        a = g.qois(rg.run_dir(run))
        b = g.qois(rg.run_dir(f"romrec60_l8_rpm{rpm:g}_th{theta:g}"))
        rows.append(dict(rpm=rpm, theta=theta, **{q: a[q] for q in g.QOIS}, **{"hf_" + q: b[q] for q in g.QOIS}))
        print(rpm, {q: round(100 * (a[q] / b[q] - 1), 2) for q in g.QOIS})
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
