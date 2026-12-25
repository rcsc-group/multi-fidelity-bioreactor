"""Merged-step and ROM-enhanced replays of one site (drv_merge.py, drv_merge_rom.py) against the coupled run with
the same release (lf2ref) and against the 1-step replay. Also the largest max|uf| dt / Delta (CFL; Delta = L0/256).
Usage: grade_merge.py RPM THETA   (from a folder that holds grade_loop_allsites.py)
"""
import sys

import numpy as np

import grade_loop_allsites as g
from scripts import replay_gate as rg

site = f"l8_rpm{float(sys.argv[1]):g}_th{float(sys.argv[2]):g}"
ref = g.qois(rg.run_dir(f"lf2ref_{site}"))
base = g.qois(rg.run_dir(f"mrg1_{site}"))
print("coupled", " ".join(f"{q} {ref[q]:.4g}" for q in g.QOIS))
for name in ("mrg1", "mrg2", "mrg4", "mrgrom32_1", "mrgrom32_4", "mrgrom128_1", "mrgrom128_4"):
    run = rg.run_dir(f"{name}_{site}")
    try:
        a = g.qois(run)
        d = np.loadtxt(rg.scratch_dir(f"{name}_{site}") / "replay_diag.txt")
    except (FileNotFoundError, ValueError) as e:
        print(f"{name:12s} FAILED {e}")
        continue
    cfl = np.max(d[1:, 4] * np.diff(d[:, 1]) * 256)
    print(f"{name:12s}", "vs coupled", " ".join(f"{100 * (a[q] / ref[q] - 1):+6.2f}" for q in g.QOIS),
          "| vs k=1", " ".join(f"{100 * (a[q] / base[q] - 1):+6.2f}" for q in g.QOIS), f"| steps {len(d)} CFL {cfl:.2f}")
