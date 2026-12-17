"""Cost-error curves on the 2D (rpm x angle) domain: predictive CRPS on the unseen L9 test set against training
compute, for L9 only and for the L7 -> L8 -> L9 chain with ALL cheap runs (fixed choice, not selected on the test set).
Median over 20 random L9 subsets per point; band = 25-75 %. Data: talk data r3_cost_2d_A.json (job 9171547)."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from _common import OUT, TALK, QOIS, LABEL, MARK, rcparams, qoi_colour, level_colour

rows = json.loads((TALK / "data/r3_cost_2d_A.json").read_text())["rows"]
rows = [r for r in rows if "failed" not in r]
plt.rcParams.update(rcparams())
fig, axs = plt.subplots(1, 4, figsize=(10, 2.6), sharex=True)
for ax, q in zip(axs, QOIS):
    rq = [r for r in rows if r["q"] == q]
    n7max = max(r["n7"] for r in rq)
    arms = {"L9 only": [r for r in rq if r["method"] == "L9"],
            "chain": [r for r in rq if r["method"] == "L7-L8-L9" and r["n7"] == n7max and r["n8"] == 20]}
    for name, rr in arms.items():
        c = level_colour(9) if name == "L9 only" else qoi_colour(q)
        n9s = sorted({r["n9"] for r in rr})
        x = [np.median([r["cost"] for r in rr if r["n9"] == n]) for n in n9s]
        e = [[r["crps"] for r in rr if r["n9"] == n] for n in n9s]
        ax.fill_between(x, [np.percentile(v, 25) for v in e], [np.percentile(v, 75) for v in e], color=c, alpha=0.2, lw=0)
        ax.plot(x, [np.median(v) for v in e], color=c, marker=MARK[q], ms=4,
                ls="-" if name == "chain" else ":", mfc=c if name == "chain" else "none")
    ax.set_xscale("log"); ax.set_yscale("log")
    from matplotlib.ticker import FormatStrFormatter, NullFormatter, LogLocator
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0), numticks=8))
        a.set_major_formatter(FormatStrFormatter("%g")); a.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="x", labelrotation=45)
    ax.set_title(LABEL[q])
axs[0].set_ylabel(r"CRPS $\times$ 100")
fig.supxlabel("training compute (core-h)", y=0.02)
fig.tight_layout()
OUT.mkdir(exist_ok=True)
fig.savefig(OUT / "cost_curves.pdf"); fig.savefig(OUT / "cost_curves.png", dpi=200)
