import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parents[1] / "analysis"))
from collections import Counter
import numpy as np
from clock import SCALE, factor, forecasts, part, published, solutions, summary


def row(ref, pub, T, sT, P, sP, scale="BJD-TDB", **k):
    return {"pl_name": k.get("planet", "x b"), "hostname": k.get("host", "x"), "pl_refname": f"<a href=u>{ref}</a>", "pl_pubdate": pub, "soltype": "Published Confirmed",
            "discoverymethod": "Transit", "pl_tsystemref": scale, "ttv_flag": k.get("ttv", "0"), "pl_tranmid": T, "pl_tranmiderr1": sT, "pl_tranmiderr2": -sT,
            "pl_orbper": P, "pl_orbpererr1": sP, "pl_orbpererr2": -sP}


def run(*rows):
    why = Counter()
    return forecasts(solutions(rows, why), why), why


def test_publication_date():
    assert published("2020-01-01") == 2458849.5
    assert published("2019-12") == published("2019-12-31") == published("2019") == published("2019-12-00")


def test_only_transits_after_publication_count():
    a, b = row("A", "2010-01", 2455000, .001, 3, 1e-6), row("B", "2020-01", 2455100, .001, 3, 1e-6)
    assert run(a, b)[0] == []
    F, _ = run(a, row("B", "2020-01", 2458000.01, .001, 3, 1e-6))
    assert len(F) == 1 and F[0]["n"] == 1000 and abs(F[0]["raw"] - .01) < 1e-6
    assert abs(F[0]["s"] - np.hypot(.001, .001)) < 1e-9


def test_undeclared_clock_gets_the_benefit_of_the_doubt():
    a = row("A", "2010-01", 2455000, .0001, 3, 1e-9, scale="BJD")
    F, _ = run(a, row("B", "2020-01", 2458000 + SCALE, .0001, 3, 1e-9))
    assert F[0]["z"] < 1e-3 < F[0]["z_raw"]


def test_vague_and_repeated_forecasts():
    F, why = run(row("A", "2010-01", 2455000, .001, 3, 1e-3), row("B", "2020-01", 2458000, .001, 3, 1e-6))
    assert not F and why["forecast too vague to number the orbits"] == 1
    F, why = run(row("A", "2010-01", 2455000, .001, 3, 1e-6), row("C", "2012-01", 2455000, .001, 3, 1e-6), row("B", "2020-01", 2458000, .001, 3, 1e-6))
    assert [f["by"] for f in F] == ["A"] and why["repeats an ephemeris"] == 1


def test_honest_error_bars_pass_and_small_ones_are_corrected():
    rng = np.random.default_rng(3)
    for true in (1, 2.5):
        rows = []
        for i in range(1500):
            k = dict(planet=f"p{i}", host=f"p{i}")
            rows += [row("A", "2010-01", 2455000 + true * rng.normal(0, .002), .002, 3, 1e-9, **k), row("B", "2020-01", 2458000 + rng.normal(0, .001), .001, 3, 1e-9, **k)]
        F, _ = run(*rows)
        R = summary(F, k=factor(F), B=50)
        assert abs(factor(F) - true) < .15 and abs(R["corrected_within_1"]["est"] - .6827) < .01
        assert abs(R["corrected_within_2"]["est"] - .9545) < .02
        if true == 1:
            assert abs(R["within_2"]["est"] - .9545) < .02 and abs(R["q68"]["est"] - 1) < .08


def test_hosts_stay_in_one_part():
    x = [part(f"star {i}") for i in range(4000)]
    assert .27 < x.count("explore") / 4000 < .33


def test_honest_baseline_matches_simulation():
    from checks import honest
    rng, F = np.random.default_rng(8), []
    for i in range(4000):
        raw = rng.normal(0, .001 * np.sqrt(2)); tdb = i % 2 == 0; miss = max(0, abs(raw) - (0 if tdb else SCALE))
        F.append(dict(planet=i, host=i, s=.001, s2=.001, tdb=tdb, miss=miss, z=miss / (.001 * np.sqrt(2)), n=1))
    H, R = honest(F), summary(F, B=5)
    for c in ("within_1", "within_2", "q68"):
        assert abs(H[c] - R[c]["est"]) < .035
    assert abs(honest(F, False)["within_1"] - .6827) < .001
