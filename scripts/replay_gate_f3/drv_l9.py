"""The production replay (scripts/replay.py) at 12 level-9 conditions of the DFD talk runs.

Conditions: of the talk runs (ns/nsf/nf/bo1/bo4 `_fix`, fig9_l9) whose oxygen curve reaches C* = 0.25, a space-filling
set in (rpm, theta) scaled to [15, 37.5] x [2, 7]: start at the lowest theta, then always the farthest from those
chosen. The source of a condition is its latest checkpoint; the replay covers the periods the source ran after its
release, plus 2. Run ids l9rep_* under this checkout's runs/.
Usage: drv_l9.py MAIN_CHECKOUT [--dry] [--first N] [--skip N]    (run in the checkout whose scripts/replay.py to test)
"""
import json
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import postprocess as pp  # noqa: E402
from scripts import replay as rp  # noqa: E402

N_SITES, NTASKS = 12, 32
EXCLUDE = "node2336,node2356,node2410,node2411"
PATTERN = re.compile(r"^(ns|nsf|nf|bo1|bo4|fig9)_l9_.*_fix$|^fig9_l9_rpm[0-9.]+$")


def candidates(runs: Path) -> list:
    out = {}
    for d in sorted(runs.iterdir()):
        if not PATTERN.match(d.name):
            continue
        cont = runs / f"{d.name}_cont"
        src = cont if (cont / "checkpoint.dump").exists() else d
        first = json.loads((d / "params.json").read_text())
        _, period = pp._t_scales(first)
        t, c = pp._compute_c_star(src)
        if not (c >= 0.25).any():
            continue
        cycles = math.ceil((t[-1] - t[c > 0][0]) / period) + 2
        key = (round(first["omega_b"] * 30 / math.pi, 2), round(first["theta_max"][0], 2))
        out.setdefault(key, (src, cycles))
    return [(*k, *v) for k, v in sorted(out.items())]


def space_filling(sites: list, n: int) -> list:
    def xy(s):
        return (s[0] - 15.0) / 22.5, (s[1] - 2.0) / 5.0

    chosen = [min(sites, key=lambda s: (s[1], s[0]))]
    while len(chosen) < n:
        chosen.append(max((s for s in sites if s not in chosen),
                          key=lambda s: min(math.dist(xy(s), xy(c)) for c in chosen)))
    return chosen


def main() -> None:
    runs = Path(sys.argv[1]) / "runs"
    arg = {a: int(sys.argv[sys.argv.index(a) + 1]) for a in ("--first", "--skip") if a in sys.argv}
    sites = space_filling(candidates(runs), N_SITES)
    for rpm, theta, src, cycles in sites[arg.get("--skip", 0):arg.get("--first", N_SITES)]:
        name = f"l9rep_rpm{rpm:g}_th{theta:g}"
        info = rp.submit(src, name, cycles=cycles, ntasks=NTASKS, walltime="24:00:00", exclude=EXCLUDE,
                         pack_mem="120G", dry="--dry" in sys.argv)
        print(json.dumps({"rpm": rpm, "theta": theta, "source": str(src), **info}), flush=True)


if __name__ == "__main__":
    main()
