"""The level-9 follow-ups (drv_l9b.py): matched coupled runs, 4- and 16-period replays, the replay without the reset of f
(drv_l9nr.py), the
uncompressed replay (drv_l9raw.py), the single pass over a 42-period record (drv_l9once.py) and the talk runs.

One CSV row per condition and run: the four QoIs, the mean rate -d ln(1 - C*) per period over periods 20-40 after the
release, and ok (the run reached its t_end).
Usage: grade_l9b.py TALK_CSV OUT.csv MAIN_CHECKOUT   (TALK_CSV from grade_l9.py; same checkout)
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp  # noqa: E402
import grade_loop_allsites as g  # noqa: E402

FAILED = [(37.5, 4.55), (36.38, 2.0), (28.84, 2.38), (36.39, 6.45)]
MATCHED = FAILED + [(17.02, 4.8), (29.4, 5.8)]     # the last two fail kLa_1T_10 against their talk runs


def measure(run: Path, finite_end: bool) -> dict:
    params = json.loads((run / "params.json").read_text())
    period = pp._t_scales(params)[1]
    t, c = pp._compute_c_star(run)
    n = (t - t[np.argmax(c > 0)]) / period
    ok = not finite_end or t[-1] >= params["t_checkpoint"] + params["t_end"] - 0.5 * period
    a, b = np.interp([20, 40], n, np.log(1 - c))
    return {**g.qois(run), "rate_20_40": -(b - a) / 20 if n[-1] >= 40 else float("nan"), "ok": int(ok)}


def main() -> None:
    runs = Path(__file__).resolve().parents[2] / "runs"
    main_runs = Path(sys.argv[3]) / "runs"
    with open(sys.argv[1]) as f:
        talk = {(float(r["rpm"]), float(r["theta"])): r["source"] for r in csv.DictReader(f)}
    rows = []
    for rpm, theta in MATCHED:
        tag = f"rpm{rpm:g}_th{theta:g}"
        arms = [("talk", main_runs / talk[(rpm, theta)], False), ("coupled", runs / f"l9cpl_{tag}", True),
                ("replay4", runs / f"l9rep_{tag}_replay", True)]
        if (runs / f"l9k16_{tag}_replay").exists():
            arms.append(("replay16", runs / f"l9k16_{tag}_replay", True))
        if (runs / f"l9raw_{tag}_replay").exists():
            arms.append(("raw4", runs / f"l9raw_{tag}_replay", True))
        if (runs / f"l9once_{tag}_replay").exists():
            arms.append(("once42", runs / f"l9once_{tag}_replay", True))
        if (runs / f"l9nr_{tag}_replay").exists():
            arms.append(("noreset", runs / f"l9nr_{tag}_replay", True))
        for name, run, check in arms:
            rows.append({"rpm": rpm, "theta": theta, "run": name, **measure(run, check)})
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    keys = [*g.QOIS, "rate_20_40"]
    by = {(r["rpm"], r["theta"], r["run"]): r for r in rows}
    print(" ".join(f"{k:>12}" for k in ["run", *keys, "ok"]))
    for r in rows:
        print(f"{r['rpm']:g}/{r['theta']:g} " + " ".join(f"{r[k]:12.5g}" for k in keys) + f"  {r['ok']} {r['run']}")
    for a, b in (("coupled", "talk"), ("replay4", "coupled"), ("replay16", "coupled"), ("noreset", "coupled"), ("raw4", "coupled"),
                 ("once42", "coupled")):
        print(f"\n{a} against {b}, error %")
        for rpm, theta in MATCHED:
            if (rpm, theta, a) in by:
                print(f"{rpm:g}/{theta:g} " + " ".join(
                    f"{k}={100 * (by[rpm, theta, a][k] / by[rpm, theta, b][k] - 1):+.1f}" for k in keys))


if __name__ == "__main__":
    main()
