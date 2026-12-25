"""Acceptance counts of the ROM-enhanced replays (grade_q4.py) at the L8 sites, plain python.

k = 2c: at most 2 merged steps under params.replay_cfl = 0.5 (drv_q4cfl.py).
Three references per site: the mean of the 5 coupled releases other than the matched one (offset 0), the matched
coupled run, and the 1-step looped replay. A run that did not finish counts as a fail on all four QoIs.
The coupled single run and the 1-step replay are scored on the first reference for comparison.
Usage: stats_q4.py   (from the repo root)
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


def score(label, est, ref):
    """Pass counts (within 5 %) of est[site][q] against ref[site][q]; sites without a reference are left out."""
    n = {q: [0, 0] for q in Q}
    allq = 0
    errs = {q: [] for q in Q}
    for s, r in ref.items():
        ok = True
        for q in Q:
            m = r.get(q, float("nan"))
            if m != m:
                continue
            n[q][1] += 1
            a = num(est[s][q]) if s in est else float("nan")
            p = a == a and abs(a / m - 1) <= 0.05
            if a == a:
                errs[q].append(100 * (a / m - 1))
            n[q][0] += p
            ok &= p
        allq += ok
    print(f"  {label:18s}", "  ".join(f"{q} {a}/{b}" for q, (a, b) in n.items()), f" all {allq}/{len(ref)}")
    print(f"  {'':18s}", "  ".join(f"median {st.median(e):+.2f} max {max(map(abs, e)):.1f}" for e in errs.values() if e))


matched, others = {}, {}
for x in load("coupled_releases_l8.csv"):
    if float(x["offset"]) == 0:
        matched[key(x)] = x
    else:
        others.setdefault(key(x), []).append(x)
mean5 = {}
for s, rows in others.items():
    mean5[s] = {}
    for q in Q:
        v = [a for a in (num(y[q]) for y in rows) if a == a]
        if v:
            mean5[s][q] = st.mean(v)
k1 = {key(x): x for x in load("replay_loop_allsites_l8_k4.csv")}
q4 = load("replay_q4_allsites_l8.csv")
merged = {k: {key(x): x for x in q4 if x["k"] == str(k)} for k in (2, 4, "2c")}

print("against the mean of the 5 other releases (error in %):")
score("coupled (1 run)", matched, mean5)
score("replay k=1", k1, mean5)
for k in (2, 4, "2c"):
    score(f"ROM replay k={k}", merged[k], mean5)
for title, ref in (("the matched coupled run", matched), ("the k=1 replay", k1)):
    ref = {s: {q: num(x[q]) for q in Q} for s, x in ref.items() if s in others}
    print(f"against {title}:")
    if title.startswith("the matched"):
        score("replay k=1", k1, ref)
    for k in (2, 4, "2c"):
        score(f"ROM replay k={k}", merged[k], ref)
for k in (2, 4, "2c"):
    print(f"k={k} did not finish:", [s for s, x in merged[k].items() if x["ok"] != "1"])
