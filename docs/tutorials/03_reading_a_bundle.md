# 3. Reading a bundle

About fifteen minutes, with nothing to compute: the complete bundle of the demonstration data is in the repository, at `examples/demo_bundle`. It has six animals in two groups, 72 tips, 180 frames, and a lesion at frame 61.

Because the data are generated, we know the truth (`tools/make_demo.py`): **before the lesion the two groups follow the same rule; after it, tips on the lesion side extend towards it, in group B half as fast as in group A.** Keep that in mind.

## Where things are

| you want | open |
|---|---|
| to read | `reports/master.md` |
| the group means and intervals | `tables/summaries/summaries.csv` |
| the differences between groups | `reports/contrasts.md`, or `tables/summaries/contrasts.csv` |
| one value per tip | `tables/metrics/track_metrics_long.csv` (a row per value) or `track_metrics_wide.csv` (a row per tip) |
| what a column means | `dictionary.csv` |
| readings that depend on a model | `tables/models/` |
| what the design can resolve | `tables/quality/` |
| a figure | `figures/<level>/`, with the numbers behind each panel in `source/` |

Computed tables exist as CSV and as Parquet. A column whose meaning is unclear has a line in the dictionary, with its formula:

```python
import pandas as pd
d = pd.read_csv('examples/demo_bundle/dictionary.csv')
print(d[d['column'] == 'n6.approach_rate'].iloc[0].to_string())
```

## A contrast, against the truth

```python
import pandas as pd
c = pd.read_csv('examples/demo_bundle/tables/summaries/contrasts.csv')
s = c[(c.metric == 'n6.approach_rate') & (c.reference == 'lesion') & (c.epoch == 'post') | (c.metric == 'n3.mean_speed') & (c.epoch == 'baseline')]
for r in s.itertuples():
    print('%s, %s: %.3f (90%% interval %.3f to %.3f) %s, g %.2f, n %d and %d' % (r.metric, r.epoch, r.difference, r.difference_ci90_low, r.difference_ci90_high, r.unit, r.hedges_g, r.n_first, r.n_second))
```

```text
n3.mean_speed, baseline: 0.046 (90% interval 0.013 to 0.076) um/min, g 0.55, n 36 and 36
n6.approach_rate, post: -0.040 (90% interval -0.097 to 0.019) um/min, g -0.26, n 36 and 36
```

Both lines teach something, because we know the rule behind the data.

- **The difference that exists is not clearly seen.** Group B does approach more slowly, and the estimate points that way, but the interval includes zero. About half the tips face away from the lesion and do not respond, so the mean over all tips is diluted. An interval that includes zero says "not clearly different at this size", never "the same".
- **A difference that does not exist looks clear.** Before the lesion the groups share one rule, yet the interval of the mean speed leaves out zero. This is chance, and it is expected:

```python
import pandas as pd
c = pd.read_csv('examples/demo_bundle/tables/summaries/contrasts.csv'); b = c[c.epoch == 'baseline']
out = (b.difference_ci90_low > 0) | (b.difference_ci90_high < 0)
print('%d of %d baseline intervals leave out zero; expected when nothing differs: about %.0f' % (out.sum(), len(b), 0.1 * len(b)))
```

```text
16 of 135 baseline intervals leave out zero; expected when nothing differs: about 14
```

A bundle holds hundreds of contrasts. Decide which one answers your question from the question, not by scanning the table for intervals that leave out zero; if you do scan, say how many you looked at. The permutation p in the same table comes with `p_floor`, the smallest value the design can give; the estimate and its interval come first.

## Can this value be measured at all

Marks are placed with an error and frames have a duration, so some metrics cannot be recovered from some tracks. The software sees a synthetic copy of each track through the same instrument and writes, for every value, a `noise_floor` and a `recoverable` flag.

```python
import pandas as pd
m = pd.read_csv('examples/demo_bundle/tables/metrics/track_metrics_long.csv', low_memory=False)
for k in ('n3.mean_speed', 'n5.persistence_time'):
    v = m[m.metric == k].recoverable.value_counts(); print(k, ', '.join('%s %d' % x for x in v.items()))
```

```text
n5.persistence_time yes 95, no 48, unknown 1
```

A `no` does not mean the number is wrong. It means that this value cannot be told apart from what the marking error alone, or another draw of the same error, would give, or that the error pushes it to one side. Give such values no weight one by one. A ratio built on the path length, such as straightness, is `no` whenever its path length is. A `yes` is not a proof either ([evidence](../../evidence/README.md), section 3).

## Why a value is missing

An empty value always carries its reason in `na_reason`:

```python
import pandas as pd
m = pd.read_csv('examples/demo_bundle/tables/metrics/track_metrics_long.csv', low_memory=False)
print(m.na_reason.value_counts().to_string())
```

```text
gap_policy 731
not_defined_for_epoch 297
too_few_steps 12
```

`gap_policy`: the metric needs consecutive frames and the track has gaps. `not_defined_for_epoch`: there is no lesion before the lesion.

## Measured, and read through a model

`tables/metrics/` needs no assumption beyond the definition of the metric. `tables/models/` holds readings that are true only if their model is: their group tables name the model in `causal_use`. Two of its tables should be read before any other.

```python
import pandas as pd
p = pd.read_csv('examples/demo_bundle/tables/models/sbi_posteriors.csv')
print(p[(p.rung == 2) & (p.group == 'Group A')][['parameter', 'posterior_median', 'ci90_low', 'ci90_high', 'prior_low', 'prior_high', 'at_prior_edge']].round(3).to_string(index=False))
v = pd.read_csv('examples/demo_bundle/tables/models/invariants_summary.csv')
print(v[['invariant', 'checks', 'holds', 'violated', 'outside_validity', 'not_computable']].to_string(index=False))
```

```text
k 0.055 0.051 0.062 0.05 1.5 True
polymer_conservation 4 1 3 0 0
```

- **Prior beside posterior.** A parameter whose interval fills its prior was not learned from the data; one at the edge of its prior (`at_prior_edge`) was stopped by the prior and not by the data. In both cases the sentence is "not resolved at this size", not a value.
- **Invariants.** Physics ties the levels together: polymer cannot be created, information costs energy. A violated invariant says that a model reading and the measurements do not fit together, so do not quote that reading. Here three of four checks of polymer conservation fail, as they should: the generator knows nothing of polymer.

## The same tables from R and Julia

```r
c <- read.csv("examples/demo_bundle/tables/summaries/contrasts.csv")
print(nrow(c[c$epoch == "post" & c$reference == "lesion", ]))
```

```julia
using CSV, DataFrames
c = CSV.read("examples/demo_bundle/tables/summaries/contrasts.csv", DataFrame)
println(nrow(c))
```

```text
343
```

## The figures

Each file in `figures/<level>/` exists as PDF and SVG (vector) and PNG (preview), and `figures/atlas/` shows one panel per level. To draw one again in your own style, start from its table in `source/`. After a change to a drawing script, `ephemeris-nav figures <bundle>` redraws, and `ephemeris-nav finish <bundle>` also rebuilds the report and the manifest.

Next: [4. ImageJ](04_imagej.md), [5. Several data sets](05_several_data_sets.md) or [6. One result, three languages](06_three_languages.md).
