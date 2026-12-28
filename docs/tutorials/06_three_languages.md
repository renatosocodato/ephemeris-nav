# 6. One result, three languages

About five minutes; needs R and Julia (`ephemeris-nav doctor` says whether they are ready). The engine is written three times, in Python, R and Julia, from one specification. A mistake in one of them shows as a disagreement. You can also stay in the language you use.

```bash
Rscript r/run_navigator.R work/tutorial work/engine_r
julia --startup-file=no --project=julia/EphemerisNav julia/run_navigator.jl work/tutorial work/engine_julia
```

Compare the values with the bundle of tutorial 1, which Python wrote:

```python
import pandas as pd
K = ['track_id', 'epoch', 'reference', 'metric']
def read(f):
    d = pd.read_csv(f, low_memory=False); d['reference'] = d['reference'].fillna(''); return d.set_index(K)['value']
py = read('work/tutorial_bundle/tables/metrics/track_metrics_long.csv')
for name in ('r', 'julia'):
    x = read('work/engine_%s/track_metrics_long.csv' % name); both = pd.concat([py, x], axis=1, join='inner', keys=['py', 'x']).dropna()
    gap = ((both.py - both.x).abs() / both.py.abs().clip(lower=1)).max()
    print('%s: %d values, largest difference below 1e-9: %s' % (name, len(both), gap < 1e-9))
```

```text
r: ... values, largest difference below 1e-9: True
julia: ... values, largest difference below 1e-9: True
```

With `--noise` at the end of either command every value also gets its noise floor and the flag `recoverable`, as in the bundle; this computes the data set 40 more times.

The complete check, over all fixtures, tables and readers, is `python3 conformance/run.py` (ten to fifteen minutes). Run it after any change to an engine.

The bundle itself, with its summaries, workbooks, reports and figures, is assembled by Python; the engines in R and Julia write their tables as CSV.
