"""Rank information that L8 carries about L9: each quantity at L9 against the same quantity at L8, at the sites run
at both levels (2D nested design, _fix runs). Log axes, grey 1:1 line; marker opacity rises with the rocking angle.
Data: talk tools/r3_cost_2d.data (same loader as the cost curves)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba

from _common import OUT, QOIS, LABEL, MARK, rcparams, qoi_colour
import r3_cost_2d as R

D = R.data()
plt.rcParams.update(rcparams())
fig, axs = plt.subplots(1, 4, figsize=(10, 2.8))
for ax, q in zip(axs, QOIS):
    d = D[q]
    k8 = {(round(a, 1), round(b, 1)): y for (a, b), y in zip(d["X8"], d["y8"])}
    P = np.array([(k8[(round(a, 1), round(b, 1))], y, b) for (a, b), y in zip(d["X9"], d["y9"])
                  if (round(a, 1), round(b, 1)) in k8])
    y8, y9, th = np.exp(P[:, 0]), np.exp(P[:, 1]), P[:, 2]
    al = 0.25 + 0.75 * (th - 2) / 5
    cols = [to_rgba(qoi_colour(q), a) for a in np.clip(al, 0.25, 1)]
    ax.scatter(y8, y9, marker=MARK[q], c=cols, s=22, linewidths=0)
    lo, hi = min(y8.min(), y9.min()) / 1.2, max(y8.max(), y9.max()) * 1.2
    ax.plot([lo, hi], [lo, hi], color="0.7", lw=0.8, zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    from matplotlib.ticker import FormatStrFormatter, NullFormatter, LogLocator
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(LogLocator(numticks=3)); a.set_major_formatter(FormatStrFormatter("%g")); a.set_minor_formatter(NullFormatter())
    ax.set_aspect("equal"); ax.set_title(LABEL[q])
axs[0].set_ylabel("L9")
fig.supxlabel("L8, same operating point")
fig.tight_layout()
fig.savefig(OUT / "transfer.pdf"); fig.savefig(OUT / "transfer.png", dpi=200)
