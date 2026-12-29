"""Do published transit forecasts keep their promised accuracy?

usage: clock.py PS_CSV {explore|test} OUT_JSON [EXPLORE_JSON]
"""
import csv, hashlib, html, json, math, re, sys
from collections import Counter, defaultdict
from datetime import date

import numpy as np

SCALE = 69.2 / 86400  # largest difference between the UTC and TDB time scales since 2017, in days
BARY = {"BJD", "BJD-TDB", "BJD-TT", "BJD-UTC"}
TDB = {"BJD-TDB", "BJD-TT"}


def part(host):
    return "explore" if int(hashlib.sha256(("transit-clock:" + host).encode()).hexdigest(), 16) % 10 < 3 else "test"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def published(s):
    """Julian date of publication; a missing month or day is read as the latest possible one."""
    p = [int(x) for x in s.split("-")]
    y, m, d = p[0], (p[1] if len(p) > 1 and p[1] else 12), (p[2] if len(p) > 2 and p[2] else 0)
    nxt = date(y + m // 12, m % 12 + 1, 1).toordinal()
    return (date(y, m, d).toordinal() if d else nxt - 1) + 1721424.5


def name(ref):
    return html.unescape(re.sub("<[^>]+>", "", ref)).strip()


def solutions(rows, why):
    """Usable ephemerides per planet, one for each distinct pair of time and period (the earliest paper keeps it)."""
    out = defaultdict(dict)
    for r in rows:
        v = {k: num(r[k]) for k in ("pl_tranmid", "pl_tranmiderr1", "pl_tranmiderr2", "pl_orbper", "pl_orbpererr1", "pl_orbpererr2")}
        if None in v.values() or not (v["pl_tranmiderr1"] > 0 and v["pl_orbpererr1"] > 0) or not r["pl_pubdate"]:
            why["no complete ephemeris"] += 1
        elif r["soltype"] != "Published Confirmed":
            why["not a published confirmed solution"] += 1
        elif r["discoverymethod"] != "Transit":
            why["not found by transits"] += 1
        elif r["pl_tsystemref"] not in BARY:
            why["time system not barycentric"] += 1
        else:
            s = dict(planet=r["pl_name"], host=r["hostname"], ref=name(r["pl_refname"]), pub=r["pl_pubdate"], known=published(r["pl_pubdate"]),
                     T=v["pl_tranmid"], sT=(v["pl_tranmiderr1"] + abs(v["pl_tranmiderr2"])) / 2, P=v["pl_orbper"],
                     sP=(v["pl_orbpererr1"] + abs(v["pl_orbpererr2"])) / 2, scale=r["pl_tsystemref"], ttv=r["ttv_flag"] == "1")
            k = (s["T"], s["P"])
            if k in out[s["planet"]]:
                why["repeats an ephemeris"] += 1
            if k not in out[s["planet"]] or s["known"] < out[s["planet"]][k]["known"]:
                out[s["planet"]][k] = s
    return {p: list(d.values()) for p, d in out.items()}


def forecasts(sols, why):
    """Pairs (forecast, later measurement) where the measured transit happened after the forecast was published."""
    out = []
    for p, v in sols.items():
        ttv = any(s["ttv"] for s in v)
        for a in v:
            for b in v:
                if a["ref"] == b["ref"] or b["T"] <= a["known"]:
                    continue
                n = round((b["T"] - a["T"]) / a["P"])
                s = math.hypot(a["sT"], n * a["sP"])
                if s > a["P"] / 10:
                    why["forecast too vague to number the orbits"] += 1
                    continue
                raw = b["T"] - a["T"] - n * a["P"]
                # benefit of the doubt: if a paper does not say its time is TDB, allow the full clock difference
                slack = 0 if a["scale"] in TDB and b["scale"] in TDB else SCALE
                miss = max(0.0, abs(raw) - slack)
                out.append(dict(planet=p, host=a["host"], ttv=ttv, n=n, raw=raw, miss=miss, s=s, sT=a["sT"], sN=abs(n) * a["sP"], s2=b["sT"], P=a["P"],
                                z=miss / math.hypot(s, b["sT"]), z_raw=abs(raw) / math.hypot(s, b["sT"]), years=(b["T"] - a["T"]) / 365.25,
                                by=a["ref"], checked_by=b["ref"], pub=a["pub"], tdb=slack == 0))
    return out


def quantile(x, w, q):
    o = np.argsort(x)
    return float(x[o][min(len(x) - 1, np.searchsorted(np.cumsum(w[o]) / w.sum(), q))])


def summary(F, key="z", k=None, B=2000, seed=1):
    """Every planet has weight one. Intervals resample host stars."""
    if not F:
        return None
    n = Counter(f["planet"] for f in F)
    w = np.array([1 / n[f["planet"]] for f in F])
    z, mins = np.array([f[key] for f in F]), np.array([f["miss"] * 1440 for f in F])
    s, s2, miss = (np.array([f[c] for f in F]) for c in ("s", "s2", "miss"))
    stats = {
        "within_1": lambda w: (w * (z <= 1)).sum() / w.sum(), "within_2": lambda w: (w * (z <= 2)).sum() / w.sum(),
        "beyond_3": lambda w: (w * (z > 3)).sum() / w.sum(), "beyond_5": lambda w: (w * (z > 5)).sum() / w.sum(),
        "q68": lambda w: quantile(z, w, .6827), "q95": lambda w: quantile(z, w, .9545),
        "off_10_min": lambda w: (w * (mins > 10)).sum() / w.sum(), "off_60_min": lambda w: (w * (mins > 60)).sum() / w.sum(),
        "median_minutes": lambda w: quantile(mins, w, .5)}
    if k:
        zk = miss / np.hypot(k * s, s2)
        stats["corrected_within_1"] = lambda w: (w * (zk <= 1)).sum() / w.sum()
        stats["corrected_within_2"] = lambda w: (w * (zk <= 2)).sum() / w.sum()
    hosts = {h: i for i, h in enumerate(sorted({f["host"] for f in F}))}
    idx = np.array([hosts[f["host"]] for f in F])
    rng, boot = np.random.default_rng(seed), defaultdict(list)
    for _ in range(B):
        m = w * np.bincount(rng.integers(0, len(hosts), len(hosts)), minlength=len(hosts))[idx]
        for c, f in stats.items():
            boot[c].append(f(m))
    R = {c: {"est": round(float(f(w)), 4), "ci": [round(float(x), 4) for x in np.percentile(boot[c], [2.5, 97.5])]} for c, f in stats.items()}
    return {"pairs": len(F), "planets": len(n), "hosts": len(hosts), **R}


def factor(F):
    """Factor on the forecast error (not on the later measurement) that makes 68.27% of the planets agree within one sigma."""
    n = Counter(f["planet"] for f in F)
    w = np.array([1 / n[f["planet"]] for f in F])
    s, s2, miss = (np.array([f[c] for f in F]) for c in ("s", "s2", "miss"))
    lo, hi = .01, 1000.
    for _ in range(60):
        k = math.sqrt(lo * hi)
        lo, hi = (lo, k) if (w * (miss <= np.hypot(k * s, s2))).sum() / w.sum() >= .6827 else (k, hi)
    return round(hi, 3)


def analyse(rows, k=None):
    why = Counter()
    sols = solutions(rows, why)
    F = forecasts(sols, why)
    main = [f for f in F if not f["ttv"]]
    R = {"rows": len(rows), "planets_with_ephemeris": len(sols), "excluded": dict(why), "factor": factor(main), "main": summary(main, k=k or factor(main)),
         "raw_clock": summary(main, "z_raw"), "tdb_only": summary([f for f in main if f["tdb"]]), "known_timing_variations": summary([f for f in F if f["ttv"]]),
         "period_error_dominates": summary([f for f in main if f["sN"] > 2 * f["sT"]])}
    first = {}
    for f in sorted(main, key=lambda f: (f["planet"], published(f["pub"]), f["years"])):
        first.setdefault(f["planet"], f)
    R["one_pair_per_planet"] = summary(list(first.values()), k=k)
    for a, b in ((0, 4), (4, 8), (8, 40)):
        R[f"years_{a}_{b}"] = summary([f for f in main if a <= f["years"] < b])
    for a, b in ((2000, 2014), (2014, 2019), (2019, 2027)):
        R[f"published_{a}_{b}"] = summary([f for f in main if a <= int(f["pub"][:4]) < b])
    worst = {}
    for f in sorted(main, key=lambda f: -f["z"]):
        worst.setdefault(f["planet"], {c: (round(v, 5) if isinstance(v, float) else v) for c, v in f.items()})
    R["worst"] = list(worst.values())[:25]
    return R


if __name__ == "__main__":
    path, which, out = sys.argv[1:4]
    k = json.load(open(sys.argv[4]))["factor"] if len(sys.argv) > 4 else None
    rows = [r for r in csv.DictReader(open(path, encoding="utf8")) if part(r["hostname"]) == which]
    R = analyse(rows, k)
    json.dump(R, open(out, "w", newline="\n"), indent=1)
    print(R["excluded"], "factor", R["factor"])
    for c, v in R.items():
        if isinstance(v, dict) and "q68" in v:
            print(f"{c:24} planets {v['planets']:4} pairs {v['pairs']:4} " + " ".join(f"{m}={v[m]['est']:.2f}({v[m]['ci'][0]:.2f}-{v[m]['ci'][1]:.2f})" for m in ("within_1", "within_2", "beyond_5", "q68", "off_60_min", "corrected_within_1", "corrected_within_2") if m in v))
