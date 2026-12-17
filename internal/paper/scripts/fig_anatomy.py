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
from figstyle import LEVEL_MARKER

N_SAMPLE = 3   # hydro_dataset_v2.N_CYC: tau_95_t, edr stats use the last 3 whole periods before release
level_marker = LEVEL_MARKER.get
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
    T = PP._t_scales(p)[1]
    t_samp = t_rel - N_SAMPLE * T          # sampling window: last N_SAMPLE whole periods before release
    ch = lambda tt: np.interp(tt, t, wall) * ranks / 3600.0  # noqa: E731
    total = wall[-1] * ranks / 3600.0
    return dict(name=name, ranks=ranks, spinup=ch(t_samp), sample=ch(t_rel) - ch(t_samp), tail=total - ch(t_rel),
                total=total)


runs = [(7, l7_run()), (8, "kmix_l8_rpm32.5"), (9, "fig9_l9_rpm32.5"), (10, "l10c_rpm32.5_seg1")]
res = [(L, anatomy(n, L)) for L, n in runs]
for L, r in res:
    print(L, {k: (round(v, 1) if isinstance(v, float) else v) for k, v in r.items()})
json.dump({str(L): r for L, r in res}, open(OUT / "anatomy.json", "w"), indent=1)

plt.rcParams.update(rcparams())
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.5, 2.6), gridspec_kw=dict(width_ratios=[1, 1.4]))
Ls = np.array([L for L, _ in res]); tot = np.array([r["total"] for _, r in res])
# guide lines through L8: cost x 2^3 per level (CFL-bound) and x 2^3.5 per level (capillary-bound)
ref = tot[Ls == 8][0]
for k, ls in ((3.0, "--"), (3.5, ":")):
    a1.plot(Ls, ref * 2.0 ** (k * (Ls - 8)), color="0.6", ls=ls, lw=0.9, zorder=1)
for L, r in res:
    a1.plot(L, r["total"], ls="none", marker=level_marker(L), ms=7, color=level_colour(L), zorder=2)
a1.set_yscale("log"); a1.set_xticks(Ls, [f"L{L}" for L in Ls]); a1.set_ylabel("core-h per run")
for i, (L, r) in enumerate(res):
    c = level_colour(L)
    left = 0
    for ph, al in (("spinup", 0.35), ("sample", 0.65), ("tail", 1.0)):
        w = r[ph] / r["total"]
        a2.barh(i, w, left=left, color=c, alpha=al, edgecolor="white", lw=0.5)
        left += w
a2.set_yticks(range(len(res)), [f"L{L}" for L, _ in res]); a2.invert_yaxis()
a2.set_xlim(0, 1); a2.set_xlabel("share of run: spin-up | sampling | scalar tail")
fig.tight_layout()
fig.savefig(OUT / "anatomy.pdf"); fig.savefig(OUT / "anatomy.png", dpi=200)
