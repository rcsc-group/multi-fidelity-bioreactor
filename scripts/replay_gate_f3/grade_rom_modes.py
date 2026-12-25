"""One site: ROM with 256 and 512 modes against the matched coupled run, next to the coupled releases' spread.

Usage: grade_rom_modes.py RPM THETA   (run from a folder that holds grade_loop_allsites.py)
"""
import sys

import grade_loop_allsites as g
from scripts import replay_gate as rg

site = f"l8_rpm{float(sys.argv[1]):g}_th{float(sys.argv[2]):g}"
ref = g.qois(rg.run_dir(f"lf2ref_{site}"))
for name in ("romall", "romall_r512"):
    a = g.qois(rg.run_dir(f"{name}_{site}"))
    print(f"{name:12s}", "  ".join(f"{q} {100 * (a[q] / ref[q] - 1):+.2f}" for q in g.QOIS))
