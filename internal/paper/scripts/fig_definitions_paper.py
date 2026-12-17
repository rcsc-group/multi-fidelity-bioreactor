"""Paper Fig. 1: the four quantities on one L8 run (32.5 rpm, theta 7), with axes and colour bars (the talk version,
fig_definitions.py, is text-free by design). Reuses fig_definitions.py loaders and colour maps.
 (a) shear stress tau = mu_w |du/dy + dv/dx| on the liquid, one snapshot (Pa)
 (b) dissipation eps = mu_w (2 u_x^2 + 2 v_y^2 + (u_y + v_x)^2) on the liquid, same snapshot (W/m^3, log scale)
 (c) C*(t) after release; marker at the first C* >= 0.10, shaded = the one-period fit window of Eq. (kla)
 (d) chi(t) of the tracer (bulk-liquid sums, fixed binary; run mix8_new_32p5_7), marker at chi* = 0.25;
     right: tracer at release, t_mix/2, t_mix (snapshots from the illustration run, as in the talk).
Dimensional scales: x in units of L, u in units of U = L / T_bio, so shear rate = q U / L."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LogNorm, PowerNorm

import fig_definitions as FD
from _common import OUT, rcparams

pp = FD.pp
MU_W = 1.0e-3
CHI_STAR = 0.25
L = FD.p.get("geometry", {}).get("a", 0.25)
U = L / FD.T_bio


def field(ax, kind):
    i = int(np.argmin(np.abs(FD.ts / FD.T - 86.30)))
    pl = FD.planes(i); ux, uy, f, cs = pl[0], pl[1], pl[3], pl[4]
    uxx, uxy, uyx, uyy = FD.grads(ux, uy)
    mask = (cs > 0.5) & (f > 0.5)
    g = U / L
    if kind == "tau":
        q = MU_W * np.abs(uxy + uyx) * g
        lo, hi = 0.0, np.percentile(q[mask], 99.0)
        img = FD.field_img(np.sqrt(q), mask, FD.TAU, 0.0, np.sqrt(hi))
        sm = ScalarMappable(PowerNorm(0.5, lo, hi), FD.TAU); lab = r"$\tau$ (Pa)"
    else:
        q = MU_W * (2 * uxx ** 2 + 2 * uyy ** 2 + (uxy + uyx) ** 2) * g ** 2
        lq = np.log10(q + 1e-30)
        lo, hi = np.percentile(lq[mask], 20), np.percentile(lq[mask], 99.7)
        img = FD.field_img(lq, mask, FD.EMB, lo, hi)
        sm = ScalarMappable(LogNorm(10 ** lo, 10 ** hi), FD.EMB); lab = r"$\varepsilon$ (W m$^{-3}$)"
    ax.imshow(FD.crop(img, FD.bbox(mask)), origin="lower", interpolation="lanczos"); ax.set_axis_off()
    cb = plt.colorbar(sm, ax=ax, orientation="horizontal", fraction=0.08, pad=0.04, aspect=30)
    cb.set_label(lab); cb.outline.set_linewidth(0.5); ax.set_anchor("C")


def kla(ax):
    t, c = pp._compute_c_star(FD.RUN)
    s = (t - FD.t_rel) * FD.T_bio
    m = (s >= 0) & (s <= 120)
    k = int(np.argmax(c >= 0.10)); half = 0.5 * FD.T * FD.T_bio
    ax.axvspan(s[k] - half, s[k] + half, color="0.88", lw=0)
    ax.plot(s[m], c[m], color=FD.CURVE, lw=1.6)
    ax.plot(s[k], c[k], "o", mfc="none", mec=FD.ACC, mew=1.4, ms=6)
    ax.set_xlim(0, 120); ax.set_ylim(0, 1)
    ax.set_xlabel("time after release (s)"); ax.set_ylabel(r"$C^*$")


def mix(ax, axs_snap):
    pn = FD.json.load(open(FD.MIXRUN / "params.json")); Tb_n, _ = pp._t_scales(pn)
    tn, b0, b1, b2 = pp._joined_cols(FD.MIXRUN, "tr_oxy.dat", [pp._COL_B0, pp._COL_B1, pp._COL_B2])
    r = np.loadtxt(FD.MIXRUN / "mix_release.dat", skiprows=1)
    s2max = r[4] / r[2] - (r[3] / r[2]) ** 2
    k = tn > r[1]
    s = np.concatenate([[0.0], (tn[k] - r[1]) * Tb_n])
    chi = np.concatenate([[0.0], np.clip(1 - (b2[k] / b0[k] - (b1[k] / b0[k]) ** 2) / s2max, 0, 1)])
    m = s <= 40
    tm = s[int(np.argmax(chi >= CHI_STAR))]
    ax.plot(s[m], chi[m], color=FD.CURVE, lw=1.6)
    ax.plot(tm, CHI_STAR, "o", mfc="none", mec=FD.ACC, mew=1.4, ms=6)
    ax.set_xlim(0, 40); ax.set_ylim(0, 1)
    ax.set_xlabel("time after release (s)"); ax.set_ylabel(r"$\chi$")
    t, c1 = pp._joined_cols(FD.RUN, "tr_oxy.dat", [8])
    i0 = int(np.nonzero(c1 > 0)[0][0])
    for a2, sec in zip(axs_snap, (0.0, 0.5 * tm, tm)):
        pl = FD.planes(int(np.argmin(np.abs((FD.ts - t[i0]) * FD.T_bio - sec))))
        f, cs, cc2 = pl[3], pl[4], pl[7]
        mask = (cs > 0.5) & (f > 0.5)
        a2.imshow(FD.crop(FD.field_img(cc2, mask, FD.OXY, 0.0, 1.0), FD.bbox(mask)), origin="lower",
                  interpolation="lanczos"); a2.set_axis_off()
    return tm


plt.rcParams.update(rcparams())
fig = plt.figure(figsize=(7.2, 4.2))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.6], width_ratios=[1, 1, 0.75], hspace=0.5, wspace=0.35)
top = gs[0, :].subgridspec(1, 2, wspace=0.08)
field(fig.add_subplot(top[0]), "tau")
field(fig.add_subplot(top[1]), "edr")
kla(fig.add_subplot(gs[1, 0]))
sub = gs[1, 2].subgridspec(3, 1, hspace=0.15)
tm = mix(fig.add_subplot(gs[1, 1]), [fig.add_subplot(sub[j]) for j in range(3)])
fig.savefig(OUT / "definitions.pdf", bbox_inches="tight"); fig.savefig(OUT / "definitions.png", dpi=200, bbox_inches="tight")
print("wrote definitions; t_mix(chi*=0.25) =", round(float(tm), 2), "s")
