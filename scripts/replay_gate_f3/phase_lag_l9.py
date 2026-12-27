"""Time shift (in periods) that best matches the replay's wall elevation posY_right(t) to the coupled one, and the
rms mismatch left, in an early and a late window after the release. Run from prod/."""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, ".")
from scripts import postprocess as pp

def series(name):
    d = Path("runs") / name
    T = pp._t_scales(json.loads((d / "params.json").read_text()))[1]
    tc, c = pp._compute_c_star(d)
    lines = (d / "vol_frac_interf.dat").read_text().split("\n")
    head = lines[0].split()
    x = np.array([l.split() for l in lines[1:] if len(l.split()) == len(head)], float)
    return x[:, head.index("t")], x[:, head.index("posY_right")], T, tc[np.argmax(c > 0)]

for tag in ["rpm36.38_th2", "rpm37.5_th4.55"]:
    tr, yr, T, t0 = series(f"l9cpl_{tag}")
    arms = {"replay4": f"l9rep_{tag}_replay", "replay16": f"l9k16_{tag}_replay"}
    for arm, name in arms.items():
        t, y, _, _ = series(name)
        for a, b in ((0.5, 3.5), (36.0, 40.0)):
            m = (t >= t0 + a * T) & (t <= t0 + b * T)
            lags = np.arange(-0.05, 0.0501, 0.0005)
            err = [np.sqrt(np.mean((y[m] - np.interp(t[m] + l * T, tr, yr)) ** 2)) for l in lags]
            k = int(np.argmin(err))
            amp = np.std(y[m])
            print(f"{tag:16s} {arm:9s} periods {a:4.1f}-{b:4.1f} lag={lags[k]:+.4f} periods  mismatch at best lag={100*err[k]/amp:5.1f} % of std  samples={m.sum()}")
