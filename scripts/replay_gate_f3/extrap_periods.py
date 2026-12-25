"""kLa_1T_50 from a truncated oxygen curve of the coupled reference runs (no new computation).

The curve is cut when C* first reaches `cut`. With r = 1 - C*, each later period is r(t + T) = lam * r(t):
lam from the last m whole periods (one decay factor), or two factors from a rank-2 fit (DMD) of the
period-shifted samples. The same kLa estimator is then applied to the extended curve."""
import numpy as np
from scripts import postprocess as pp, replay_gate as rg, replay_lf as lf
import json

def extend(t, c, T, cut, mode, m, nmax=200):
    i = int(np.argmax(c >= cut))
    t, r = t[:i + 1], 1 - c[:i + 1]
    ph = np.linspace(0, T, 40, endpoint=False)
    nper = int((t[-1] - t[0]) / T)
    if nper < m + 2:
        return None
    # columns: the last whole periods, oldest first, sampled at the same phases
    X = np.array([np.interp(t[-1] - (k + 1) * T + ph, t, r) for k in range(m, -1, -1)]).T
    cols = [X[:, -1]]
    if mode == "one":
        lam = np.sum(X[:, 1:] * X[:, :-1]) / np.sum(X[:, :-1] ** 2)
        step = lambda: lam * cols[-1]
        for _ in range(nmax):
            cols.append(step())
    else:                                   # two decay factors: x[n+2] = a x[n+1] + b x[n]
        A = np.column_stack([X[:, 1:-1].ravel(), X[:, :-2].ravel()])
        a, b = np.linalg.lstsq(A, X[:, 2:].ravel(), rcond=None)[0]
        roots = np.roots([1, -a, -b])
        if np.any(np.abs(roots) >= 1) or np.any(np.iscomplex(roots)):
            return None
        prev = X[:, -2]
        for _ in range(nmax):
            cols.append(a * cols[-1] + b * prev)
            prev = cols[-2]
    t0 = t[-1] - T
    tt = np.concatenate([t0 + k * T + ph for k in range(1, len(cols))])
    rr = np.concatenate(cols[1:])
    keep = t <= t[-1]
    return np.concatenate([t[keep], tt[tt > t[-1]]]), 1 - np.concatenate([r[keep], rr[tt > t[-1]]])

res = {}
for rpm, th in lf.conditions():
    run = rg.run_dir(f"lf2ref_l8_rpm{rpm:g}_th{th:g}")
    try:
        t, c = pp._compute_c_star(run)
    except (FileNotFoundError, ValueError):
        continue
    T = pp._t_scales(json.loads((run / "params.json").read_text()))[1]
    full = pp._kla_period_at_threshold(t, c, 0.5, T)
    if not np.isfinite(full) or c.max() < 0.5:
        continue
    t_rel = t[np.argmax(c > 0)]
    n50 = (t[np.argmax(c >= 0.5)] - t_rel) / T
    for cut in (0.35, 0.40, 0.49):
        ncut = (t[np.argmax(c >= cut)] - t_rel) / T
        for mode, m in (("one", 2), ("one", 4), ("two", 5)):
            e = extend(t, c, T, cut, mode, m)
            v = pp._kla_period_at_threshold(*e, 0.5, T) if e else np.nan
            res.setdefault((cut, mode, m), []).append((100 * (v / full - 1), ncut, n50, rpm, th))
print("cut mode m | sites | within 5 % | median |err| % | median periods computed / periods to C*=0.5")
for k, L in sorted(res.items()):
    e = np.array([x[0] for x in L]); ok = np.isfinite(e)
    print(k, len(L), int(np.sum(np.abs(e[ok]) <= 5)), "%.1f" % np.median(np.abs(e[ok])), "novalue", int((~ok).sum()),
          "periods %.0f / %.0f" % (np.median([x[1] for x in L]), np.median([x[2] for x in L])), "signed %+.1f" % np.median(e[ok]))
