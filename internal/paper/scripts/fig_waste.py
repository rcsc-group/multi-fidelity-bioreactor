"""SI: where the 2D campaign's own compute went, from sacct (bioreactor jobs of this account since 2026-11-04).
Categories (each job counted once, first match wins):
  ended early      : state FAILED, TIMEOUT, CANCELLED*, NODE_FAIL, OUT_OF_MEMORY (a timed-out run may have been
                     continued, so part of this is not lost)
  superseded       : COMPLETED bioreactor-mpi run whose run folder has a <name>_fix rerun (restart ramp bug)
  tests/profiling  : guard bundles, mutants, profiling, pytest jobs (mfb-*, feature-bundle*, bundle-mutant*, lean-pyt*)
  production       : everything else that COMPLETED
Core-h = CPUTimeRAW / 3600 (allocated cores x elapsed)."""
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from _common import OUT, rcparams

RUNS = Path("/oscar/data/dharri15/eaguerov/Github/BioReactor3D/dev/rocking-bioreactor-2d/runs")
TEST = re.compile(r"^(mfb-|feature-bundle|bundle-mutant|lean-pyt)")
out = subprocess.run(["sacct", "-u", "eaguerov", "-S", "2026-11-04", "-E", "now", "-X", "-n", "-P",
                      "-o", "JobID,JobName,State,CPUTimeRAW,SubmitLine%2000"], capture_output=True, text=True).stdout
tot = defaultdict(float)
for line in out.splitlines():
    jid, name, state, cpu, sub = (line.split("|", 4) + [""] * 5)[:5]
    if not (name == "bioreactor-mpi" or TEST.match(name)):
        continue
    ch = float(cpu or 0) / 3600.0
    if not state.startswith("COMPLETED"):
        cat = "ended early"
    elif TEST.match(name):
        cat = "tests/profiling"
    else:
        m = re.search(r"PARAMS=\S*/([^/]+)/params\.json", sub)
        cat = "superseded" if m and not m.group(1).endswith("_fix") and (RUNS / (m.group(1) + "_fix")).exists() else "production"
    tot[cat] += ch
order = ["production", "tests/profiling", "superseded", "ended early"]
T = sum(tot.values())
for k in order:
    print(f"{k:16s} {tot[k]:10.0f} core-h  {100 * tot[k] / T:5.1f} %")
plt.rcParams.update(rcparams())
fig, ax = plt.subplots(figsize=(6, 1.3))
left = 0
for k, al in zip(order, (1.0, 0.6, 0.35, 0.15)):
    ax.barh(0, tot[k] / T, left=left, color="0.2", alpha=al, edgecolor="white")
    left += tot[k] / T
ax.set_yticks([]); ax.set_xlim(0, 1)
ax.set_xlabel("share: production | tests and profiling | superseded by reruns | ended early")
fig.tight_layout()
fig.savefig(OUT / "waste.pdf"); fig.savefig(OUT / "waste.png", dpi=200)
