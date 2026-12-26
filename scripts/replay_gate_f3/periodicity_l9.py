"""How periodic is the coupled flow? Per condition, over the periods after the release: rms of q(t) - q(phase mean)
over the std of the phase mean (cycle-to-cycle part / periodic part), and the change of the period mean from
periods 0-16 to 16-40. Usage: periodicity_l9.py   (from the checkout root of the level-9 runs)"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, ".")
from scripts import postprocess as pp

def table(path):
    lines = path.read_text().split("\n")
    head = lines[0].split()
    data = np.array([l.split() for l in lines[1:] if len(l.split()) == len(head)], float)
    return {h: data[:, i] for i, h in enumerate(head)}

for tag in ["rpm36.38_th2", "rpm28.84_th2.38", "rpm37.5_th4.55", "rpm36.39_th6.45"]:
    d = Path("runs") / f"l9cpl_{tag}"
    T = pp._t_scales(json.loads((d / "params.json").read_text()))[1]
    tc, c = pp._compute_c_star(d)
    t0 = tc[np.argmax(c > 0)]
    for f, cols in (("normf.dat", ["ux_liq_rms", "uy_liq_rms", "Omega_liq_avg"]), ("shear_stress.dat", ["tau_mean", "ediss_mean"])):
        x = table(d / f)
        n = (x["t"] - t0) / T
        for col in cols:
            grid = np.arange(0, 40, 1 / 20)
            q = np.interp(grid, n, x[col]).reshape(40, 20)
            phase = q.mean(0)
            res = np.sqrt(((q - phase) ** 2).mean()) / phase.std()
            m = q.mean(1)
            drift = 100 * (m[16:].mean() / m[:16].mean() - 1)
            print(f"{tag:18s} {col:14s} cycle/periodic={res:6.3f} mean 16-40 vs 0-16 = {drift:+6.2f} %  period-mean cv={100 * m.std() / m.mean():5.2f} %")
