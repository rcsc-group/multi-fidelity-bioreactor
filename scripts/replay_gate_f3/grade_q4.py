"""QoIs of the ROM-enhanced replays (drv_q4_allsites.py) at the L8 sites, one CSV row per site and merge k.

At 32.5/7 the runs of drv_merge.py / drv_merge_rom.py stand in (k=2: raw record; k=4: 32 modes).
A run that stops before t_end gets ok=0 and no values.
Usage: grade_q4.py OUT.csv   (from a folder that holds grade_loop_allsites.py)
"""
import csv
import json
import sys

import grade_loop_allsites as g
from scripts import postprocess as pp, replay_gate as rg
from scripts import replay_lf as lf

OVERRIDE = {(32.5, 7.0, 2): "mrg2_l8_rpm32.5_th7", (32.5, 7.0, 4): "mrgrom32_4_l8_rpm32.5_th7"}


def main() -> None:
    rows = []
    for rpm, theta in lf.conditions():
        for k in (2, 4, "2c"):
            name = OVERRIDE.get((rpm, theta, k), f"{'q4c' if k == '2c' else f'q4k{k}'}_l8_rpm{rpm:g}_th{theta:g}")
            row = {"rpm": rpm, "theta": theta, "k": k, "ok": 0, **{q: "" for q in g.QOIS}}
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
    for k in (2, 4, "2c"):
        print(f"k={k}: {sum(r['ok'] for r in rows if r['k'] == k)} of {len(rows) // 3} runs complete")


if __name__ == "__main__":
    main()
