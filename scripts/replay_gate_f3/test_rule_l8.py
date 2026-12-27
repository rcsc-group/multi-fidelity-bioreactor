"""Test of the pre-registered selection rule (diary, 2026-12-27) on the level-8 sites. No simulation.

b = mean of the plain replays / mean of the 5 coupled releases other than the matched one - 1, per site and value.
Usage: test_rule_l8.py   (from the repo root)
"""
import statistics as st

from scipy.stats import spearmanr

from stats_q5 import Q, key, load, num

others, runs = {}, {}
for x in load("coupled_releases_l8.csv"):
    if float(x["offset"]) != 0:
        others.setdefault(key(x), []).append(x)
for x in load("replay_q5_releases_l8.csv"):
    if x["release"] != "plain" and x["ok"] == "1":
        runs.setdefault(key(x), []).append(x)

for q in Q:
    rows = []
    for site, ref in others.items():
        c = [v for v in (num(y[q]) for y in ref) if v == v]
        r = [v for v in (num(y[q]) for y in runs.get(site, [])) if v == v]
        if len(c) >= 2 and r:
            rpm, theta = site
            rows.append((theta**2 * rpm, theta, rpm, st.mean(r) / st.mean(c) - 1, st.stdev(c) / st.mean(c)))
    pi, theta, rpm, b, sd = zip(*rows)
    absb = [abs(v) for v in b]
    print(f"{q}: n={len(rows)}")
    for name, x in (("Pi", pi), ("theta", theta), ("rpm", rpm), ("coupled scatter", sd)):
        res = spearmanr(x, absb)
        print(f"   rho(|b|, {name}) = {res.statistic:+.2f}  (two-sided p {res.pvalue:.3f})")
    for label, keep in (("Pi < 160", [v < 160 for v in pi]), ("Pi >= 160", [v >= 160 for v in pi])):
        sel = [v for v, k in zip(b, keep) if k]
        noise = [v for v, k in zip(sd, keep) if k]
        if not sel:
            print(f"   {label:9s} n= 0")
            continue
        print(f"   {label:9s} n={len(sel):2d} median b {100 * st.median(sel):+.1f} %  median |b| "
              f"{100 * st.median(map(abs, sel)):.1f} %  within 5 %: {sum(abs(v) <= 0.05 for v in sel)}/{len(sel)}  "
              f"median coupled scatter {100 * st.median(noise):.1f} %")
