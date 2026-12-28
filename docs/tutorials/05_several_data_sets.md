# 5. Several data sets

About five minutes. A warehouse keeps the bundles you finish in one directory and reads across them. It lives where you say and nothing is sent anywhere; keep it outside any repository. Here it goes into `work/`.

## Keep

```bash
ephemeris-nav warehouse add work/store examples/demo_bundle work/tutorial_bundle
ephemeris-nav warehouse add work/store work/tutorial_bundle
ephemeris-nav warehouse list work/store
```

```text
demo version 1: added, ...
tutorial version 1: added, ...
tutorial version 1: the same tables are already there
```

A bundle with changed tables would become version 2, and version 1 would stay. A version leaves only through `warehouse remove`.

## Read across

One table over all data sets, for one metric:

```bash
ephemeris-nav warehouse query work/store metrics/track_metrics_long --metric n3.mean_speed --out work/speeds.csv
```

```text
184 rows: work/speeds.csv
```

The groups of one data set beside those of the others:

```bash
ephemeris-nav warehouse reference work/store tutorial --out work/reference.csv
head -3 work/reference.csv
```

Two cautions. The tutorial data are a part of the demonstration data, so their agreement here means nothing; two real data sets must share no cell. And two data sets differ in more than their name (operator, microscope, frame interval), so a difference between them is a difference between everything that changed. The `causal_use` of each data set says what its design allows.

## Do different data sets follow one curve

If two populations differ only in speed and persistence, their displacement curves fall on one another once length and time are measured in those units:

```bash
ephemeris-nav warehouse collapse work/store --out work/collapse
ls work/collapse
```

```text
collapse_curves.csv
collapse_quality.csv
```

`collapse_quality.csv` gives the distance between the curves before (`distance_before`) and after (`distance_after`); `value` is the share of the distance that the rescaling removed, 1 for a perfect collapse. Here it is negative: before the lesion the curves already lie together, because all groups share one rule, and dividing by a persistence estimated from few tips moves them apart. A negative value is a result to read, not an error. The last command also draws the figure, in R.

Next: [6. One result, three languages](06_three_languages.md).
