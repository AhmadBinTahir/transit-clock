# transit-clock

Do exoplanets arrive when the published forecast says they will?

Protocol, code, tests and results for the study *Did the Planet Arrive on Time? Testing Published Transit Forecasts for Exoplanets*, by Ahmad Bin Tahir.

- [PROTOCOL.md](PROTOCOL.md): definitions and hypotheses, committed before the test stars were examined, with a log of later changes.
- `analysis/clock.py`: the analysis in the protocol. `extra.py` and `checks.py`: analyses chosen after the results were known.
- `results/`: the numbers in the paper.
- [paper/transit-clock.pdf](paper/transit-clock.pdf): the preprint.

## Run it

You need Python 3.11 or later.

```sh
pip install -r requirements.txt
python -m pytest -q tests
sh collect/download.sh ps.csv
python analysis/clock.py ps.csv explore results/explore.json
python analysis/clock.py ps.csv test results/test.json results/explore.json
python analysis/extra.py ps.csv results/extra.json
python analysis/checks.py ps.csv results/checks.json
```

The archive is updated often, so a new download will give slightly different numbers.

This research has made use of the NASA Exoplanet Archive, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program. The study is not affiliated with or endorsed by NASA.
