"""Pass counts of the mean of N replay releases (grade_q5.py) at the L8 sites, plain python.

The reference is the mean of the 5 coupled releases other than the matched one (offset 0), as in stats_q4.py, so the
counts compare with one coupled run and with one replay there. A site passes a value only if all N releases gave one.
Usage: stats_q5.py   (from the repo root)
"""
import csv
import statistics as st

Q = ["kLa_1T_10", "kLa_1T_25", "kLa_1T_50", "dtmix_0.50"]
E = "experiments/multifidelity/"


def load(name):
    with open(E + name) as f:
        return list(csv.DictReader(f))


def key(x):
    return float(x["rpm"]), round(float(x["theta"]), 3)


def num(v):
    try:
        return float(v)
    except ValueError:
        return float("nan")


others = {}
for x in load("coupled_releases_l8.csv"):
    if float(x["offset"]) != 0:
        others.setdefault(key(x), []).append(x)
ref = {}
for s, rows in others.items():
    ref[s] = {q: st.mean(v) for q in Q if (v := [a for a in (num(y[q]) for y in rows) if a == a])}

runs = {}
for x in load("replay_q5_releases_l8.csv"):
    if x["release"] != "plain":
        runs.setdefault(key(x), {})[int(x["release"])] = x

if __name__ == "__main__":
    for n in (1, 2, 3, 4):
        count = {q: [0, 0] for q in Q}
        errs = {q: [] for q in Q}
        allq, missing = 0, []
        for s, r in ref.items():
            ok = True
            for q in Q:
                if q not in r:
                    continue
                count[q][1] += 1
                v = [num(runs[s][m][q]) for m in range(n) if m in runs.get(s, {})]
                a = st.mean(v) if len(v) == n else float("nan")
                p = a == a and abs(a / r[q] - 1) <= 0.05
                if a == a:
                    errs[q].append(100 * (a / r[q] - 1))
                count[q][0] += p
                ok &= p
            if any(m not in runs.get(s, {}) or runs[s][m]["ok"] != "1" for m in range(n)):
                missing.append(s)
            allq += ok
        print(f"mean of {n} release(s):", "  ".join(f"{q} {a}/{b}" for q, (a, b) in count.items()), f" all {allq}/{len(ref)}")
        print("   median |err| %:", "  ".join(f"{st.median(map(abs, e)):.2f}" for e in errs.values() if e),
              "| max:", "  ".join(f"{max(map(abs, e)):.1f}" for e in errs.values() if e))
        if missing:
            print("   runs missing at", missing)
