"""Oxygen curves of the level-9 replays beside their talk runs, on time since each one's own release.

For each condition: release time, periods run after it, and C* every 2 periods for both. Writes the curves to
OUT.csv (columns rpm, theta, run, periods_since_release, c_star).
Usage: diag_l9.py MAIN_CHECKOUT OUT.csv   (same checkout as grade_l9.py)
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp  # noqa: E402
import drv_l9  # noqa: E402

KEYS = ("t_checkpoint", "t_end", "n_mix_cycles", "replay_release", "replay_merge", "fidelity")


def main() -> None:
    sources = {(s[0], s[1]): s[2] for s in drv_l9.candidates(Path(sys.argv[1]) / "runs")}
    out = []
    for run in sorted((Path(__file__).resolve().parents[2] / "runs").glob("l9rep_*_replay")):
        rpm, theta = map(float, re.match(r"l9rep_rpm([\d.]+)_th([\d.]+)_replay", run.name).groups())
        if (rpm, theta) == (37.5, 7.0):
            continue
        src = sources[(rpm, theta)]
        print(f"\n{rpm:g} {theta:g}")
        for tag, d in (("ref", src), ("rep", run)):
            params = json.loads((d / "params.json").read_text())
            period = pp._t_scales(params)[1]
            t, c = pp._compute_c_star(d)
            t0 = t[np.argmax(c > 0)]
            n = (t - t0) / period
            keep = c > 0
            at = [float(np.interp(x, n[keep], c[keep])) if x <= n[-1] else None for x in range(2, 41, 4)]
            print(f"  {tag} release t={t0:7.2f} periods after={n[-1]:5.1f} "
                  + " ".join(f"{k}={params[k]:g}" for k in KEYS if isinstance(params.get(k), (int, float))))
            print("      C* " + " ".join("  -  " if a is None else f"{a:.3f}" for a in at))
            out += [(rpm, theta, tag, f"{x:.4f}", f"{y:.6g}") for x, y in zip(n[keep], c[keep])]
    with open(sys.argv[2], "w", newline="") as f:
        csv.writer(f).writerows([("rpm", "theta", "run", "periods_since_release", "c_star"), *out])


if __name__ == "__main__":
    main()
