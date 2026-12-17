"""Streaming (mean-flow) vorticity per rocking period after a cross-level warm start (L8 -> L9) vs a cold L9 run
from rest, at the two X9 conditions. Values divided by the settled cold value (mean of its last 5 periods).
Data: runs ft9_l9warm_*, ft9_l9cold_* (streaming.dat, one row per period)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from _common import OUT, rcparams, level_colour

RUNS = Path("/oscar/data/dharri15/eaguerov/Github/BioReactor3D/dev/rocking-bioreactor-2d/runs")
SITES = [("rpm25_th4", r"25 rpm, $4^\circ$"), ("rpm32.5_th7", r"32.5 rpm, $7^\circ$")]


def series(name):
    a = np.loadtxt(RUNS / name / "streaming.dat", skiprows=1)
    t, w, T = a[:, 1], a[:, 2], a[:, 5]
    k = (t - (t[0] - T[0])) / T          # periods since the start of this run
    return k, w


plt.rcParams.update(rcparams())
fig, axs = plt.subplots(1, 2, figsize=(7, 2.6), sharey=True)
for ax, (s, title) in zip(axs, SITES):
    kc, wc = series(f"ft9_l9cold_{s}")
    kw, ww = series(f"ft9_l9warm_{s}")
    ref = wc[-5:].mean()
    ax.plot(kc, wc / ref, color=level_colour(9), ls=":", lw=1.2)
    ax.plot(kw, ww / ref, color=level_colour(9), ls="-", lw=1.6)
    ax.axhline(1, color="0.6", lw=0.6)
    ax.set_title(title)
    ax.set_xlim(0, 60)
axs[0].set_ylabel("streaming vorticity / settled")
fig.supxlabel("rocking periods at L9")
fig.tight_layout()
fig.savefig(OUT / "warm.pdf"); fig.savefig(OUT / "warm.png", dpi=200)
