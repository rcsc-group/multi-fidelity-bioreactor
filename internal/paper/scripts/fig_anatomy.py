"""Anatomy of one cold standard run per level at 32.5 rpm, angle 7: core-hours spent in the forcing ramp, the settled
hydrodynamic window (ramp end to release) and the post-release scalar tail. Core-h = wall clock x ranks
(ranks = 4^L / cells per rank, from logstats.dat). Phase times: ramp end from postprocess._ramp_end_nd; release =
first tr_oxy row with oxygen > 0. Runs: closest cold scr_l7 to (32.5, 7), kmix_l8_rpm32.5, fig9_l9_rpm32.5,
l10c_rpm32.5_seg1 (the only cold full L10 run)."""
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from _common import OUT, rcparams, level_colour
import scripts.postprocess as PP

RUNS = Path("/oscar/data/dharri15/eaguerov/Github/BioReactor3D/dev/rocking-bioreactor-2d/runs")
PAT = re.compile(r"t: ([0-9.eE+-]+) .*#Cells: (\d+) Wall clock time \(s\): ([0-9.eE+-]+)")


def l7_run():
    best = None
    for d in RUNS.glob("scr_l7_rpm*_th*"):
        m = re.match(r"scr_l7_rpm([\d.]+)_th([\d.]+)$", d.name)
        if not m or not (d / "tr_oxy.dat").exists():
            continue
        dist = abs(float(m.group(1)) - 32.5) / 22.5 + abs(float(m.group(2)) - 7) / 5
        if best is None or dist < best[0]:
            best = (dist, d.name)
    return best[1]


def anatomy(name, level):
    d = RUNS / name
    p = json.loads((d / "params.json").read_text())
    rows = [PAT.search(l) for l in (d / "logstats.dat").read_text().splitlines()]
    a = np.array([[float(m.group(1)), int(m.group(2)), float(m.group(3))] for m in rows if m])
    t, cells, wall = a[:, 0], a[:, 1], a[:, 2]
    ranks = round(4 ** level / cells[-1])
    tr = PP._load_dat(d / "tr_oxy.dat")
    t_rel = float(tr[np.nonzero(tr[:, 2] > 0)[0][0], 1])
    t_ramp = PP._ramp_end_nd(p)
    ch = lambda tt: np.interp(tt, t, wall) * ranks / 3600.0  # noqa: E731
    total = wall[-1] * ranks / 3600.0
    return dict(name=name, ranks=ranks, ramp=ch(t_ramp), hydro=ch(t_rel) - ch(t_ramp), tail=total - ch(t_rel), total=total)


runs = [(7, l7_run()), (8, "kmix_l8_rpm32.5"), (9, "fig9_l9_rpm32.5"), (10, "l10c_rpm32.5_seg1")]
res = [(L, anatomy(n, L)) for L, n in runs]
for L, r in res:
    print(L, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()})
json.dump({str(L): r for L, r in res}, open(OUT / "anatomy.json", "w"), indent=1)

plt.rcParams.update(rcparams())
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.5, 2.4), gridspec_kw=dict(width_ratios=[1, 1.4]))
for i, (L, r) in enumerate(res):
    c = level_colour(L)
    a1.barh(i, r["total"], color=c)
    left = 0
    for ph, al in (("ramp", 0.3), ("hydro", 0.6), ("tail", 1.0)):
        w = r[ph] / r["total"]
        a2.barh(i, w, left=left, color=c, alpha=al, edgecolor="white", lw=0.5)
        left += w
for ax in (a1, a2):
    ax.set_yticks(range(len(res)), [f"L{L}" for L, _ in res]); ax.invert_yaxis()
a1.set_xscale("log"); a1.set_xlabel("core-h per run")
a2.set_xlim(0, 1); a2.set_yticks([]); a2.set_xlabel("share: ramp | spin-up and settled flow | scalar tail")
fig.tight_layout()
fig.savefig(OUT / "anatomy.pdf"); fig.savefig(OUT / "anatomy.png", dpi=200)
