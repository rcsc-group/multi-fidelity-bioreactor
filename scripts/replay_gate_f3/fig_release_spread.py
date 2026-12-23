"""Parity of the L8 QoI: coupled run (x) against another result for the same design (y).

Rows: looped replay (4 periods), phase-binned POD ROM (two sites), coupled with a later oxygen release.
Columns: QoI. Grammar (scripts/figstyle.py): colour = level (L8), marker = quantity, frame = QoI. Size = theta,
opacity = rpm. Line: y = x; band: +-5 %.
Usage: fig_release_spread.py RELEASES.csv REPLAY_K4.csv ROM.csv OUT.png
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.figstyle import MK, level_colour, qoi_axes, rcparams  # noqa: E402

QOIS = {"kLa_1T_10": (r"$k_La_{10}$ [h$^{-1}$]", MK["cstar_10"]), "kLa_1T_25": (r"$k_La_{25}$ [h$^{-1}$]", MK["cstar_25"]),
        "kLa_1T_50": (r"$k_La_{50}$ [h$^{-1}$]", MK["cstar_50"]), "dtmix_0.50": (r"$t_{50}$ [s]", MK["chi_0.50"])}
ROWS = ("replay", "ROM", "coupled, later release")
SIZE = {4.0: 10, 5.5: 22, 7.0: 40, 9.0: 64}
RPM_LO, RPM_HI = 15.0, 37.5


def alpha(rpm: float) -> float:
    return 0.2 + 0.8 * (rpm - RPM_LO) / (RPM_HI - RPM_LO)


def pairs(releases: str, replay: str, rom: str) -> dict:
    """{row: [(rpm, theta, qoi, coupled, other)]}"""
    out = {r: [] for r in ROWS}
    for name, path in (("replay", replay), ("ROM", rom)):
        for r in csv.DictReader(open(path)):
            out[name] += [(float(r["rpm"]), float(r["theta"]), q, float(r["hf_" + q]), float(r[q])) for q in QOIS]
    rows = list(csv.DictReader(open(releases)))
    base = {(r["rpm"], r["theta"]): r for r in rows if int(r["offset"]) == 0}
    out[ROWS[2]] = [(float(r["rpm"]), float(r["theta"]), q, float(base[(r["rpm"], r["theta"])][q]), float(r[q]))
                    for r in rows if int(r["offset"]) for q in QOIS]
    return out


def main() -> None:
    data = pairs(*sys.argv[1:4])
    plt.rcParams.update(rcparams())
    fig, axes = plt.subplots(3, 4, figsize=(8.6, 6.9), sharex="col", sharey="col", layout="constrained")
    colour = level_colour(8)
    for j, (q, (label, marker)) in enumerate(QOIS.items()):
        v = np.array([x for r in ROWS for p in data[r] if p[2] == q for x in p[3:]])
        v = v[np.isfinite(v)]
        lim = np.array([v.min() / 1.15, v.max() * 1.15])
        for ax, row in zip(axes[:, j], ROWS):
            ax.fill_between(lim, 0.95 * lim, 1.05 * lim, color="0.85", lw=0, zorder=0)
            ax.plot(lim, lim, color="0.45", lw=0.6, zorder=1)
            for rpm, theta, qq, x, y in data[row]:
                if qq == q and np.isfinite(x) and np.isfinite(y):
                    ax.scatter(x, y, s=SIZE[theta], marker=marker, color=to_rgba(colour, alpha(rpm)), lw=0, zorder=2)
            ax.set(xscale="log", yscale="log", xlim=lim, ylim=lim, box_aspect=1)
            ticks = [t for t in (3, 5, 10, 20, 40, 80, 160) if lim[0] < t < lim[1]]
            ax.set_xticks(ticks, [str(t) for t in ticks])
            ax.set_yticks(ticks, [str(t) for t in ticks])
            ax.minorticks_off()
            qoi_axes(ax, q, lw=1.2)
        axes[-1, j].set_xlabel("coupled  " + label, color=axes[-1, j].spines["left"].get_edgecolor())
    for ax, row in zip(axes[:, 0], ROWS):
        ax.set_ylabel(row, color="black")
    dot = lambda s, a: plt.scatter([], [], s=s, color=to_rgba(colour, a), lw=0)
    fig.legend([dot(s, 1) for s in SIZE.values()] + [dot(30, alpha(r)) for r in (15, 25, 37.5)],
               [rf"${t:g}^\circ$" for t in SIZE] + ["15 rpm", "25 rpm", "37.5 rpm"],
               loc="outside upper center", ncols=7, frameon=False)
    fig.savefig(sys.argv[4], dpi=220)


if __name__ == "__main__":
    main()
