"""QoIs of the level-9 replays (drv_l9.py) against the talk run that each one comes from, one CSV row per condition.

A replay that stops before t_end gets ok=0 and no values.
Usage: grade_l9.py MAIN_CHECKOUT OUT.csv   (run in the checkout whose runs/ holds the l9rep_* replays)
"""
import csv
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp  # noqa: E402
import drv_l9  # noqa: E402
import grade_loop_allsites as g  # noqa: E402

# No flux record: the source has no checkpoint.phase (diary 2026-12-25).
REFUSED = {(37.5, 7.0)}


def main() -> None:
    sources = {(s[0], s[1]): s[2] for s in drv_l9.candidates(Path(sys.argv[1]) / "runs")}
    rows = []
    for run in sorted((Path(__file__).resolve().parents[2] / "runs").glob("l9rep_*_replay")):
        rpm, theta = map(float, re.match(r"l9rep_rpm([\d.]+)_th([\d.]+)_replay", run.name).groups())
        if (rpm, theta) in REFUSED:
            continue
        src = sources[(rpm, theta)]
        row = {"rpm": rpm, "theta": theta, "source": src.name, "ok": 0}
        for q in g.QOIS:
            row[q] = row["ref_" + q] = row["err_" + q] = math.nan
        rows.append(row)
        params = json.loads((run / "params.json").read_text())
        t = pp._compute_c_star(run)[0]
        end = params["t_checkpoint"] + params["t_end"]                  # the series is in absolute time
        ref = g.qois(src)
        row.update({"ref_" + q: ref[q] for q in g.QOIS})
        if t[-1] < end - 0.5 * pp._t_scales(params)[1]:
            print(run.name, f"stopped at t={t[-1]:.4g} of {end:.4g}")
            continue
        got = g.qois(run)
        row.update(got, ok=1)
        row.update({"err_" + q: 100 * (got[q] / ref[q] - 1) for q in g.QOIS})
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{sum(r['ok'] for r in rows)} of {len(rows)} replays complete")
    for r in sorted(rows, key=lambda r: (r["theta"], r["rpm"])):
        print(f"{r['rpm']:6g} {r['theta']:5g} " + " ".join(
            f"{r['ref_' + q]:9.4g} {r['err_' + q]:+7.1f}%" for q in g.QOIS))
    for q in g.QOIS:
        has = [r for r in rows if math.isfinite(r["ref_" + q])]
        e = sorted(abs(r["err_" + q]) for r in has if math.isfinite(r["err_" + q]))
        print(f"{q:>11}: reference {len(has):2d} | replay value {len(e):2d} | within 5 % {sum(x <= 5 for x in e):2d}"
              + (f" | median {e[len(e) // 2]:.1f} % | max {e[-1]:.1f} %" if e else ""))


if __name__ == "__main__":
    main()
