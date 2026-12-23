"""All coupled releases of the 40 L8 sites (offsets 0, 1 and the random ones of drv_release_random.py) in one table.

One row per (rpm, theta, offset) with the four QoI. Run from a folder that holds grade_loop_allsites.py and
rand_all.log (the output of drv_release_random.py).  Usage: grade_release_spread.py OUT.csv
"""
import csv
import sys

import grade_loop_allsites as g
from scripts import replay_gate as rg, replay_lf as lf


def main() -> None:
    offsets = {c: [0, 1] for c in lf.conditions()}
    for line in open("rand_all.log"):
        p = line.split()
        if len(p) == 5 and p[2] == "shift":
            offsets[(float(p[0]), float(p[1]))].append(int(p[3]))
    rows = []
    for (rpm, theta), ks in offsets.items():
        for k in ks:
            try:
                q = g.qois(rg.run_dir(f"lf2ref{k or ''}_l8_rpm{rpm:g}_th{theta:g}"))
            except (FileNotFoundError, ValueError) as e:
                print(rpm, theta, k, "FAILED", e)
                continue
            rows.append(dict(rpm=rpm, theta=theta, offset=k, **q))
    print("rows", len(rows))
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
