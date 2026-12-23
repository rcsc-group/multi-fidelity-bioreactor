"""Replay (4 periods), ROM and single coupled releases against the matched run and against the mean of all releases.

Usage: stats_release.py RELEASES.csv REPLAY_K4.csv [ROM.csv]
"""
import csv
import sys
from collections import defaultdict

import numpy as np

QOIS = ("kLa_1T_10", "kLa_1T_25", "kLa_1T_50", "dtmix_0.50")


def main() -> None:
    rel = defaultdict(dict)
    for r in csv.DictReader(open(sys.argv[1])):
        rel[(float(r["rpm"]), float(r["theta"]))][int(r["offset"])] = np.array([float(r[q]) for q in QOIS])
    k4 = {(float(r["rpm"]), float(r["theta"])): np.array([float(r[q]) for q in QOIS])
          for r in csv.DictReader(open(sys.argv[2]))}
    keys = sorted(rel)
    V = [np.array([rel[k][o] for o in sorted(rel[k])]) for k in keys]
    print("releases per site:", sorted({len(v) for v in V}))
    mean = np.array([np.nanmean(v, axis=0) for v in V])
    std = np.array([np.nanstd(v, axis=0, ddof=1) for v in V])
    base = np.array([rel[k][0] for k in keys])
    rep = np.array([k4[k] for k in keys])
    single = np.concatenate([100 * (v / m - 1) for v, m in zip(V, mean)])
    for j, q in enumerate(QOIS):
        cv = 100 * std[:, j] / mean[:, j]
        print(f"\n{q}: release spread (std/mean) median {np.nanmedian(cv):.1f} %, max {np.nanmax(cv):.1f} %, "
              f"sites with std > 5 %: {np.sum(cv > 5)}")
        for name, y, x in (("replay vs matched run", rep[:, j], base[:, j]), ("replay vs release mean", rep[:, j], mean[:, j]),
                           ("matched run vs release mean", base[:, j], mean[:, j])):
            m = np.isfinite(x) & np.isfinite(y)
            x, y = x[m], y[m]
            e = 100 * (y / x - 1)
            r2 = 1 - ((y - x) ** 2).sum() / ((x - x.mean()) ** 2).sum()
            print(f"  {name:28s} within 5 %: {np.sum(np.abs(e) <= 5):2d}/{m.sum()}  median |e| {np.median(np.abs(e)):4.1f} %"
                  f"  bias {np.median(e):+4.1f} %  R2 {r2:.3f}")
        s = single[:, j][np.isfinite(single[:, j])]
        print(f"  any single run vs mean: within 5 % in {100 * np.mean(np.abs(s) <= 5):.0f} % of runs")
    for name, val in (("replay", rep), ("matched coupled run", base)):
        e = 100 * np.abs(val / mean - 1)
        print(f"all four within 5 % of the release mean, {name}: {np.sum((e <= 5).all(axis=1))}/{len(keys)}")
    z = np.abs(rep - mean) / std
    print("replay inside the min-max of the releases, per QoI:",
          [int(np.sum((rep[:, j] >= [np.nanmin(v[:, j]) * 0.999 for v in V]) & (rep[:, j] <= [np.nanmax(v[:, j]) * 1.001 for v in V]))) for j in range(4)])


if __name__ == "__main__":
    main()
