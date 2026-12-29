# Protocol

Committed and pushed before any result was computed for the test stars.

## Question
A published transit time and orbital period are a forecast of every later transit, with a stated uncertainty. When a later paper measured the same planet, was the forecast right as often as its uncertainty promises?

## Data
One download of the `ps` table of the NASA Exoplanet Archive, 2026-12-29 11:17 UTC, 40,442 rows, SHA-256
`92eb4c132d0c6fa34c2314a5131a758d5fad98cf32397db9a32da53708008748`.

Host stars are split by a hash of their name (`part` in `analysis/clock.py`): about 30% for exploration, the rest for the test. Definitions, exclusions and code were developed on the exploration stars. For the test stars we have so far seen only how many there are.

## Definitions
- **Forecast**: a published, confirmed solution with a transit time, a period and both uncertainties, for a planet found by transits, in a barycentric time system. If several papers give the same time and period, the earliest keeps it.
- **Check**: a transit time from another paper that lies after the publication date of the forecast. A missing day or month counts as the latest possible one.
- **Error of the forecast**: the time uncertainty and the number of orbits times the period uncertainty, added in quadrature. Upper and lower uncertainties are averaged. If this exceeds a tenth of the period the pair is left out, because the orbits cannot be numbered safely.
- **Miss**: observed minus forecast time. Unless both papers state TDB, up to 69.2 s are subtracted in favour of the forecast.
- **z**: the miss divided by the errors of forecast and check in quadrature.
- Planets that the archive flags for transit timing variations are reported separately, not in the main result.
- Every planet has weight one, whatever its number of pairs. Intervals are 95% bootstrap intervals from 2,000 samples of host stars.

## Exploration results
83 planets, 288 pairs. Within 1 sigma 55.5%, within 2 sigma 77.6%, beyond 5 sigma 7.8%; 68.27% of the planets lie within 1.54 sigma. More than 60 minutes off: 8.6%. The forecast errors must be multiplied by 1.55 for 68.27% to agree within one sigma.

## Hypotheses for the test stars
"Supported" if the 95% interval lies wholly beyond the mark, "leaning" if only the estimate does, "not supported" otherwise.
- **H1** Fewer than 90% of forecasts agree within 2 sigma (an honest Gaussian error gives 95.4%).
- **H2** The 68.27% point of z is above 1.2 (honest: 1.0).
- **H3** More than 3% of forecasts miss by over 5 sigma (honest: fewer than one in a million).
- **H4** More than 5% of forecasts are over 60 minutes off.
- **H5** The factor from the exploration stars, applied unchanged, brings the share within 1 sigma to between 60% and 76%. Supported if the whole interval lies in this range.
- **H6** Even then fewer than 92% agree within 2 sigma, so one factor does not repair the tails.

## Planned checks
Without the clock allowance; TDB only; one pair per planet (the earliest forecast and its first check); pairs whose error comes mostly from the period; by years ahead; by publication year. The largest misses are read one by one.

## Known before the test
TESS timings of hot Jupiters have already been compared with archive forecasts (Shan et al., arXiv:2111.06678), and some of those planets are among the test stars. Later papers often reuse the data behind the forecast, which makes agreement look better than it is.

## Change log
- **2026-12-29, after an independent review of the results.** `analysis/clock.py` and `results/test.json` are unchanged, and so are all outcomes. `analysis/checks.py` was added.
  - The values called "honest" in H1 and H2 ignore the clock allowance. With it, honest errors give 96.8% within 2 sigma and a 68% point of 0.82.
  - The mark of H4 was badly chosen: honest errors would already give 7.2% over 60 minutes. H4 is no evidence about the error bars.
  - "Check" above is loosely worded. The code requires a complete ephemeris from the later paper, and many reference times come from joint fits, not from one new transit.
  - The rule for repeated forecasts misses copies whose time was converted to another scale (58 forecasts in the test group). Results without them are reported.
  - The archive's default-solution forecast for 2030, window widths, sources of checks and the imitation of the ExoClock II comparison are exploratory.
