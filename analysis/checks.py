"""Checks added after an independent review (exploratory). usage: checks.py PS_CSV OUT_JSON"""
import csv, json, math, sys
from collections import Counter, defaultdict

import numpy as np

from clock import SCALE, factor, forecasts, name, num, part, published, quantile, solutions, summary

CATALOGUES = {"Kokori et al. 2022", "Kokori et al. 2023", "Ivshina & Winn 2022"}  # epochs from joint fits to many transits


def weights(F):
    n = Counter(f["planet"] for f in F)
    return np.array([1 / n[f["planet"]] for f in F])


def honest(F, allowance=True):
    """What honest normal errors would give for the same pairs, scored in the same way."""
    w = weights(F); w = w / w.sum()
    s = np.array([math.hypot(f["s"], f["s2"]) for f in F])
    a = np.array([0 if f["tdb"] or not allowance else SCALE for f in F])
    inside = lambda c: float(sum(wi * math.erf(x / math.sqrt(2)) for wi, x in zip(w, (c + a) / s)))
    lo, hi = 0., 5.
    for _ in range(50):
        m = (lo + hi) / 2
        lo, hi = (lo, m) if inside(m * s) >= .6827 else (m, hi)
    return {"within_1": round(inside(s), 4), "within_2": round(inside(2 * s), 4), "beyond_5": round(1 - inside(5 * s), 8), "q68": round(hi, 3),
            "off_10_min": round(1 - inside(10 / 1440), 4), "off_60_min": round(1 - inside(60 / 1440), 4), "curve": [round(inside(k * s / 10), 4) for k in range(51)]}


def factor_ci(F, B=400, seed=2):
    by, rng, out = defaultdict(list), np.random.default_rng(seed), []
    for f in F:
        by[f["host"]].append(f)
    H = sorted(by)
    for _ in range(B):
        out.append(factor([dict(f, planet=(i, f["planet"])) for i, h in enumerate(rng.integers(0, len(H), len(H))) for f in by[H[h]]]))
    return {"est": factor(F), "ci": [round(float(x), 3) for x in np.percentile(out, [2.5, 97.5])]}


def window(F, q, key, B=2000, seed=5):
    w, z = weights(F), np.array([f[key] for f in F])
    hosts = {h: i for i, h in enumerate(sorted({f["host"] for f in F}))}
    ix, rng = np.array([hosts[f["host"]] for f in F]), np.random.default_rng(seed)
    b = [quantile(z, w * np.bincount(rng.integers(0, len(hosts), len(hosts)), minlength=len(hosts))[ix], q) for _ in range(B)]
    return {"est": round(quantile(z, w, q), 2), "ci": [round(float(x), 2) for x in np.percentile(b, [2.5, 97.5])]}


if __name__ == "__main__":
    rows = list(csv.DictReader(open(sys.argv[1], encoding="utf8")))
    S = solutions(rows, Counter())
    F = [f for f in forecasts(S, Counter()) if not f["ttv"]]
    raw = [dict(f, miss=abs(f["raw"])) for f in F]
    test, explore = ([f for f in F if part(f["host"]) == g] for g in ("test", "explore"))
    rtest = [f for f in raw if part(f["host"]) == "test"]
    R = {"honest_test": honest(test), "honest_explore": honest(explore), "honest_test_no_allowance": honest(test, False),
         "factor_explore": factor_ci(explore), "factor_test": factor_ci(test), "factor_test_no_allowance": factor_ci(rtest),
         "factor_test_tdb": factor_ci([f for f in test if f["tdb"]])}
    R["median_minutes_no_allowance"] = round(quantile(np.array([f["miss"] * 1440 for f in rtest]), weights(rtest), .5), 2)
    w = weights(test); big = np.array([f["miss"] * 1440 > 60 for f in test]); ok = np.array([f["z"] <= 2 for f in test])
    R["hour_misses_within_2"] = round(float((w * big * ok).sum() / (w * big).sum()), 4)
    R["catalogue_share_of_pairs"] = round(float(np.mean([f["checked_by"] in CATALOGUES for f in test])), 4)
    PE = "Patel & Espinoza 2022"
    R["by_source"] = {"joint fits": summary([f for f in test if f["checked_by"] in CATALOGUES]), "Patel and Espinoza": summary([f for f in test if f["checked_by"] == PE]),
                      "all other papers": summary([f for f in test if f["checked_by"] not in CATALOGUES | {PE}])}
    R["pe_no_allowance"] = summary([f for f in rtest if f["checked_by"] == PE], "z_raw")

    # forecasts that repeat the period, and nearly the time, of an earlier paper
    old = defaultdict(list)
    for r in rows:
        T, P = num(r["pl_tranmid"]), num(r["pl_orbper"])
        if T and P and r["pl_pubdate"]:
            old[r["pl_name"]].append((published(r["pl_pubdate"].split()[0]), T, P, name(r["pl_refname"])))
    T0 = {(p, s["ref"]): s["T"] for p, v in S.items() for s in v}
    rep = {(f["planet"], f["by"]) for f in test if any(k < published(f["pub"]) and P == f["P"] and abs(T - T0[f["planet"], f["by"]]) < .0015 and n != f["by"] for k, T, P, n in old[f["planet"]])}
    R["repeats"] = {"number": len(rep), "forecasts": len({(f["planet"], f["by"]) for f in test}), "without": summary([f for f in test if (f["planet"], f["by"]) not in rep])}
    odd = {"HIP 116454 b", "HD 114082 b"}
    R["without_two_odd"] = summary([f for f in test if f["planet"] not in odd])
    R["strictest"] = summary([f for f in test if f["planet"] not in odd and f["checked_by"] not in CATALOGUES and (f["planet"], f["by"]) not in rep])

    # window sizes in units of the forecast error alone, which is what an observer knows
    for f in F:
        f["zf"] = f["miss"] / f["s"]
    R["window"] = {f"{g} {int(100 * q)}": window(X, q, "zf") for g, X in (("test", test), ("pooled", F)) for q in (.9, .95)}

    # the comparison of ExoClock II, imitated with archive rows: old and new forecasts for the end of 2028
    end, G = 2462136.5, []
    for p, v in S.items():
        new = [s for s in v if s["ref"] == "Kokori et al. 2022"]
        if not new or any(s["ttv"] for s in v):
            continue
        b = new[0]; m = round((end - b["T"]) / b["P"]); tb, eb = b["T"] + m * b["P"], math.hypot(b["sT"], m * b["sP"])
        for a in v:
            if a["known"] >= b["known"]:
                continue
            n = round((tb - a["T"]) / a["P"]); s = math.hypot(a["sT"], n * a["sP"]); miss = abs(tb - a["T"] - n * a["P"])
            if s <= a["P"] / 10:
                G.append(dict(planet=p, host=a["host"], miss=miss, s=s, s2=eb, z=miss / math.hypot(s, eb)))
    R["like_exoclock"] = summary(G)

    # stated error on 1 January 2030, default solution against the most precise published one
    T30, best, default, other = 2462502.5, {}, {}, {}
    for r in rows:
        v = [num(r[c]) for c in ("pl_tranmid", "pl_tranmiderr1", "pl_tranmiderr2", "pl_orbper", "pl_orbpererr1", "pl_orbpererr2")]
        if None in v or v[0] < 2.4e6 or not (v[1] > 0 and v[4] > 0) or r["discoverymethod"] != "Transit" or r["ttv_flag"] == "1":
            continue
        e = 1440 * math.hypot((v[1] + abs(v[2])) / 2, (T30 - v[0]) / v[3] * (v[4] + abs(v[5])) / 2); p = r["pl_name"]
        if r["soltype"] == "Published Confirmed":
            best[p] = min(e, best.get(p, 1e99))
        if r["default_flag"] == "1":
            default[p] = e
    sh = lambda d: round(float(np.mean([e > 30 for e in d.values()])), 4)
    both = {p: best[p] for p in default if p in best}
    R["year_2030"] = {"default": sh(default), "default_planets": len(default), "best": sh(both), "best_planets": len(both), "default_without_kepler": sh({p: e for p, e in default.items() if not p.startswith(("Kepler", "KOI"))})}
    json.dump(R, open(sys.argv[2], "w", newline="\n", encoding="utf8"), indent=1, ensure_ascii=False)
    for k, v in R.items():
        if isinstance(v, dict) and "q68" in v and isinstance(v["q68"], dict): v = {c: v[c] if c in ("planets", "pairs") else (v[c]["est"], v[c]["ci"]) for c in ("planets", "pairs", "within_1", "within_2", "beyond_5", "q68")}
        if k == "by_source": v = {c: (x["planets"], x["within_2"], x["q68"]) for c, x in v.items()}
        if k == "repeats": v = {**v, "without": (v["without"]["within_2"], v["without"]["q68"])}
        print(k, v)
