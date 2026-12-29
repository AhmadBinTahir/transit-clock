"""Analyses chosen after seeing the test results (exploratory). usage: extra.py PS_CSV OUT_JSON"""
import csv, json, math, sys
from collections import Counter, defaultdict

import numpy as np

from clock import factor, forecasts, solutions, summary, part, num

rows = list(csv.DictReader(open(sys.argv[1], encoding="utf8")))
why = Counter()
S = solutions(rows, why)
F = [f for f in forecasts(S, why) if not f["ttv"]]
test = [f for f in F if part(f["host"]) == "test"]
R = {"pooled": summary(F, k=factor(F)), "pooled_factor": factor(F)}

# promised against achieved coverage, test stars
n = Counter(f["planet"] for f in test)
w, z = np.array([1 / n[f["planet"]] for f in test]), np.array([f["z"] for f in test])
grid = [.5, 1, 1.5, 2, 2.5, 3, 4, 5]
R["curve"] = [{"sigma": g, "promised": round(math.erf(g / math.sqrt(2)), 5), "achieved": round(float((w * (z <= g)).sum() / w.sum()), 4)} for g in grid]
R["points"] = [[round(f["s"] * 1440, 4), round(f["miss"] * 1440, 4), round(f["z"], 3), f["planet"]] for f in test]

# is the check to blame?
R["check_much_sharper"] = summary([f for f in test if f["s2"] < f["s"] / 5])
R["without_checker"] = {c: summary([f for f in test if f["checked_by"] != c]) for c, _ in Counter(f["checked_by"] for f in test).most_common(4)}
R["only_checker"] = {c: summary([f for f in test if f["checked_by"] == c]) for c, _ in Counter(f["checked_by"] for f in test).most_common(3)}

# large misses: do two or more later papers agree with each other against the forecast?
back = {}
for p in {f["planet"] for f in test if f["z"] > 5}:
    hits = {f["checked_by"] for f in test if f["planet"] == p and f["z"] > 3 and f["by"] == max((g for g in test if g["planet"] == p), key=lambda g: g["z"])["by"]}
    back[p] = sorted(hits)
R["beyond_5"] = back

# half width of a window, in units of the stated error of forecast and check, that would have held 90% and 95% of the planets
rng, hosts = np.random.default_rng(5), sorted({f["host"] for f in F})
ix = {h: i for i, h in enumerate(hosts)}
n = Counter(f["planet"] for f in F)
W, Z, H = np.array([1 / n[f["planet"]] for f in F]), np.array([f["z"] for f in F]), np.array([ix[f["host"]] for f in F])
o = np.argsort(Z)
def q(w, x): return float(Z[o][min(len(Z) - 1, np.searchsorted(np.cumsum(w[o]) / w.sum(), x))])
boot = [np.bincount(rng.integers(0, len(hosts), len(hosts)), minlength=len(hosts))[H] * W for _ in range(2000)]
R["window"] = {str(x): {"est": round(q(W, x), 2), "ci": [round(float(c), 2) for c in np.percentile([q(b, x) for b in boot], [2.5, 97.5])]} for x in (.68, .9, .95)}

# today's default solutions, carried forward to 1 January 2030
T30, out, seen = 2462502.5, [], 0
for r in rows:
    if r["default_flag"] != "1" or r["discoverymethod"] != "Transit" or r["ttv_flag"] == "1":
        continue
    seen += 1
    v = [num(r[c]) for c in ("pl_tranmid", "pl_tranmiderr1", "pl_tranmiderr2", "pl_orbper", "pl_orbpererr1", "pl_orbpererr2")]
    if None in v or v[0] < 2.4e6 or not (v[1] > 0 and v[4] > 0):
        continue
    out.append(1440 * math.hypot((v[1] + abs(v[2])) / 2, (T30 - v[0]) / v[3] * (v[4] + abs(v[5])) / 2))
out = np.array(out)
R["year_2030"] = {"default_solutions": seen, "with_ephemeris": len(out), "median_minutes": round(float(np.median(out)), 1),
                  "over_30_min": round(float((out > 30).mean()), 4), "over_30_min_corrected": round(float((out * factor(F) > 30).mean()), 4),
                  "window95_over_60_min": round(float((out * R["window"]["0.95"]["est"] > 60).mean()), 4), "promised95_over_60_min": round(float((out * 1.96 > 60).mean()), 4)}
json.dump(R, open(sys.argv[2], "w", newline="\n", encoding="utf8"), indent=1, ensure_ascii=False)
print(json.dumps({k: R[k] for k in ("pooled_factor", "curve", "window", "year_2030", "beyond_5")}, ensure_ascii=False, indent=0)[:3500])
p = R["pooled"]; print({k: p[k] for k in ("planets", "pairs", "within_1", "within_2", "q68", "off_60_min")})
