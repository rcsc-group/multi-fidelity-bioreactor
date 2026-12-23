"""Coupled L8 runs with oxygen released a random whole number of rocking periods after the reference release.

N_DRAW offsets per site, drawn without replacement from OFFSETS with a fixed seed; with the reference (offset 0) and
lf2ref1 (offset 1) each site then has 2 + N_DRAW coupled results. Run ids lf2ref<offset>_l8_*.
Usage: drv_release_random.py [--dry]    (run from a folder that holds drv_loop_allsites.py)
"""
import os
import sys

import numpy as np

import drv_loop_allsites as d

N_DRAW, OFFSETS, SEED = 4, range(2, 21), 20261223


def main() -> None:
    rng = np.random.default_rng(SEED)
    for rpm, theta in d.lf.conditions():
        cycles = d.replay_cycles(rpm, theta)
        for shift in sorted(rng.choice(OFFSETS, N_DRAW, replace=False)):
            os.environ["REF_SHIFT"] = str(shift)
            job = d.submit_reference(rpm, theta, cycles, "--dry" in sys.argv)
            print(f"{rpm:g} {theta:g} shift {shift} {job}", flush=True)


if __name__ == "__main__":
    main()
