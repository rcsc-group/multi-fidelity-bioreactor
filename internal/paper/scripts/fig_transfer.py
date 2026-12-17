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
BANDS = [(2.0, 11 / 3), (11 / 3, 16 / 3), (16 / 3, 7.0)]   # theta_max bands (deg)
ALPHAS = [0.0, 0.45, 1.0]                                  # hollow, half, full
UNFILLED = {"+", "x", "1", "2", "3", "4", "|", "_"}
plt.rcParams.update(rcparams())
fig, axs = plt.subplots(1, 4, figsize=(10, 3.4))
for ax, q in zip(axs, QOIS):
    d = D[q]
    k8 = {(round(a, 1), round(b, 1)): y for (a, b), y in zip(d["X8"], d["y8"])}
    P = np.array([(k8[(round(a, 1), round(b, 1))], y, b) for (a, b), y in zip(d["X9"], d["y9"])
                  if (round(a, 1), round(b, 1)) in k8])
    y8, y9, th = np.exp(P[:, 0]), np.exp(P[:, 1]), P[:, 2]
    # three discrete angle bands: alpha steps with a full-colour edge, so light points stay visible
    for (lo_t, hi_t), al in zip(BANDS, ALPHAS):
        s = (th >= lo_t - 1e-9) & (th <= hi_t + 1e-9)
        if MARK[q] in UNFILLED:   # line markers (+, x) have no face: step the line opacity instead
            ax.scatter(y8[s], y9[s], marker=MARK[q], s=30, c=[to_rgba(qoi_colour(q), 0.3 + 0.7 * al)],
                       linewidths=1.0)
        else:
            ax.scatter(y8[s], y9[s], marker=MARK[q], s=26, facecolors=[to_rgba(qoi_colour(q), al)],
                       edgecolors=[qoi_colour(q)], linewidths=0.6)
    lo, hi = min(y8.min(), y9.min()) / 1.2, max(y8.max(), y9.max()) * 1.2
    ax.plot([lo, hi], [lo, hi], color="0.7", lw=0.8, zorder=0)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    from matplotlib.ticker import FormatStrFormatter, NullFormatter, LogLocator
    for a in (ax.xaxis, ax.yaxis):
        a.set_major_locator(LogLocator(subs=(1.0, 2.0, 5.0), numticks=6)); a.set_major_formatter(FormatStrFormatter("%g")); a.set_minor_formatter(NullFormatter())
    ax.set_aspect("equal"); ax.set_title(LABEL[q])
axs[0].set_ylabel("L9")
fig.supxlabel("L8, same operating point", y=0.1)
from matplotlib.lines import Line2D
h = [Line2D([], [], ls="none", marker="o", ms=6, mfc=to_rgba("0.3", al), mec="0.3", mew=0.6,
            label=rf"$\theta_{{\max}}$ {a:.1f}–{b:.1f}°") for (a, b), al in zip(BANDS, ALPHAS)]
fig.legend(handles=h, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.12, 1, 0.97))
fig.savefig(OUT / "transfer.pdf"); fig.savefig(OUT / "transfer.png", dpi=200)
