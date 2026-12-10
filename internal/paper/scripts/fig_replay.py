"""Replay ladder: what a stored-flux replay must keep. Coupled run vs three replays of the same run, at L8 and L9,
20 rpm, theta 7, released at cycle 20, 3 cycles (pre-registered 2026-10-29, diary.md; results T2/T4).
  stored  = projected face flux recorded every step, one cycle looped (repW)
  rebuilt = face flux rebuilt from cell-centre velocities, every step (repS)
  held    = projected flux held for T/100 between snapshots (repH)
Left: tracer mass in the liquid, m(t)/m(0). Right: liquid oxygen of each replay / coupled run.
Data: internal/docs/meetings/prereg/ours_L{8,9}_series.csv (scripts/experiments/prereg_offline.py).
Caveat (diary 2026-10-29 T4): the oxygen column uses the pre-fix c2*f liquid sums; the same definition in replay and
coupled run, so the ratio compares like with like, but its absolute level is biased. Tracer mass is not affected."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from _common import OUT, rcparams, level_colour

SRC = Path("/oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/docs/meetings/prereg")
ARMS = [("A", "coupled", "-", 2.2, 0.35), ("repW", "stored flux, looped", "-", 1.4, 1.0),
        ("repS", "rebuilt from cell velocities", "-.", 1.4, 1.0), ("repH", "held between snapshots", ":", 1.6, 1.0)]
T_MAX = 3.0


def load(level):
    a = np.genfromtxt(SRC / f"ours_L{level}_series.csv", delimiter=",", names=True)
    return a[a["t"] <= T_MAX]


plt.rcParams.update(rcparams())
fig, (am, ao) = plt.subplots(1, 2, figsize=(7.2, 2.7))
for level in (8, 9):
    d = load(level)
    c = level_colour(level)
    for key, label, ls, lw, alpha in ARMS:
        am.plot(d["t"], d[f"{key}_m"], color=c, ls=ls, lw=lw, alpha=alpha)
        if key != "A":
            ok = d["A_oxy"] > 0
            ao.plot(d["t"][ok], d[f"{key}_oxy"][ok] / d["A_oxy"][ok], color=c, ls=ls, lw=lw, alpha=alpha)
ao.axhline(1, color="0.6", lw=0.6)
am.set_ylabel("liquid tracer / initial")
ao.set_ylabel("liquid oxygen / coupled")
for ax in (am, ao):
    ax.set_xlim(0, T_MAX)
    ax.set_xlabel("rocking periods after release")

# legend outside the data: line style = workflow, colour = level
from matplotlib.lines import Line2D
h = [Line2D([], [], color="0.2", ls=ls, lw=lw, alpha=alpha, label=label) for _, label, ls, lw, alpha in ARMS]
h += [Line2D([], [], color=level_colour(l), lw=1.6, label=f"L{l}") for l in (8, 9)]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.16, 1, 1))
fig.savefig(OUT / "replay.pdf"); fig.savefig(OUT / "replay.png", dpi=200)
print("wrote", OUT / "replay.pdf")
