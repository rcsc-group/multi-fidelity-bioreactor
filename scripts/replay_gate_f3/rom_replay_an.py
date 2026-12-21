"""Grade ROM-record replays against the exact replay (all four replay QoI) and the loop of the full record.
Usage: rom_replay_an.py EXACT_RUN LOOP_RUN ROM_RUN [ROM_RUN ...]   (run ids under replay_gate/runs; results.json)
Prints the deviation in percent of each ROM run from (a) the exact replay and (b) the loop of the full record;
PASS for a run if all four are within 5 % of the exact replay."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts import replay_gate as rg  # noqa: E402

Q = ("kLa_1T_10", "kLa_1T_25", "kLa_1T_50", "dtmix_0.50")
exact, loop, *roms = sys.argv[1:]
ex, lp = rg.load_results(rg.run_dir(exact)), rg.load_results(rg.run_dir(loop))
print("exact", {q: round(ex[q], 3) for q in Q})
print("loop ", {q: f"{100 * (lp[q] / ex[q] - 1):+.1f}%" for q in Q}, "(from exact; the loop's own error)")
for rid in roms:
    r = rg.load_results(rg.run_dir(rid))
    d_ex = {q: 100 * (r[q] / ex[q] - 1) for q in Q}
    d_lp = {q: 100 * (r[q] / lp[q] - 1) for q in Q}
    ok = all(abs(v) <= 5 for v in d_ex.values())
    print(f"{rid}: from exact " + " ".join(f"{q} {v:+.1f}" for q, v in d_ex.items()) +
          "  | from loop " + " ".join(f"{v:+.1f}" for v in d_lp.values()) + ("  PASS" if ok else "  fail"))
