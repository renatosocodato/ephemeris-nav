# Commands

Written by `tools/make_command_reference.py` from the command line itself; do not edit. In a clone without installation, use
`python3 -m ephemeris_nav` from `python/`. Every command prints what it wrote and exits with 1 when it stops.

## Every day

### `ephemeris-nav doctor`

What this machine can run: core, figures, engines in R and Julia (exit 1 when the core cannot).

```
ephemeris-nav doctor [--no-julia]
```

- `--no-julia`: skip the Julia check, which compiles on the first use


### `ephemeris-nav ingest`

Read source files into canonical tables, then validate them.

```
ephemeris-nav ingest {workbook_single,workbook_pair,long_table,trackmate,mtrackj,imagej} --meta <meta> --out <out> <files> ... [--subjects <subjects>] [--faults-json <faults-json>]
```

- `--meta`: the metadata file (spec/acquisition_template.yaml)
- `--out`: directory of canonical tables to write
- `files`: the source files; workbook_pair: baseline then injury, for each subject
- `--subjects`: long_table: keep these subjects only (comma-separated, names as in the table)
- `--faults-json`: write the list of layout faults (empty when the files are read) to this file


### `ephemeris-nav validate`

Check a data set against the input contract (exit 1 on any error).

```
ephemeris-nav validate <dataset> [--json <json>]
```

- `dataset`: directory of canonical tables
- `--json`: write the report here as well


### `ephemeris-nav run`

Compute every table of a data set and write its bundle: tables, workbooks, figures, reports, manifest.

```
ephemeris-nav run <dataset> --out <out> [--profile <profile>] [--no-figures] [--no-twin]
```

- `dataset`: directory of canonical tables
- `--out`: the bundle to write; an earlier bundle there is replaced, and any other directory that is not empty is refused
- `--profile`: name of the profile, kept in the manifest (default descriptive)
- `--no-figures`: no figures: only Python is needed
- `--no-twin`: skip the instrument twin: no noise floor and no recoverability flag


### `ephemeris-nav figures`

Draw the figures of a bundle whose tables exist.

```
ephemeris-nav figures <bundle>
```


### `ephemeris-nav finish`

Draw the figures and write the manifest of a bundle whose tables exist (after a figure fix).

```
ephemeris-nav finish <bundle>
```


### `ephemeris-nav summary`

Counts of a bundle.

```
ephemeris-nav summary <bundle> [--json <json>]
```


### `ephemeris-nav example`

Write the files of the tutorials, and the metadata template, under a directory of yours.

```
ephemeris-nav example <directory>
```


## Between data sets and formats

### `ephemeris-nav export`

Write canonical tables as track files that ImageJ opens, one per unit.

```
ephemeris-nav export {mtrackj,trackmate,trackmate_simple,trackmate_csv} <dataset> --out <out> [--pixel-size <pixel-size>]
```

- `--pixel-size`: mtrackj: length units per pixel (default 1.0)


### `ephemeris-nav combine`

Join canonical data sets with the same acquisition and distinct subjects, then validate.

```
ephemeris-nav combine <datasets> ... --out <out> [--dataset-id <dataset-id>] [--causal-use <causal-use>] [--subject-order <subject-order>]
```

- `--subject-order`: a metadata file whose subjects mapping gives the order


### `ephemeris-nav compare`

Compare two canonical data sets mark by mark (track_id, frame), subject by subject.

```
ephemeris-nav compare <a> <b> [--tolerance <tolerance>] [--json <json>]
```


### `ephemeris-nav warehouse add`

Keep the tables of finished bundles, each as a new version of its data set.

```
ephemeris-nav warehouse add <store> <bundle> ...
```


### `ephemeris-nav warehouse list`

The catalogue: data sets, versions, design, units.

```
ephemeris-nav warehouse list <store>
```


### `ephemeris-nav warehouse query`

One table over data sets, for instance metrics/track_metrics_long.

```
ephemeris-nav warehouse query <store> <table> [--out <out>] [--metric <metric>] [--all-versions] [--datasets <datasets>]
```

- `--out`: collapse: a directory (tables and figure); the others: a CSV file
- `--datasets`: comma-separated


### `ephemeris-nav warehouse reference`

The group means of a data set beside those of the others.

```
ephemeris-nav warehouse reference <store> <dataset> [--out <out>]
```

- `--out`: collapse: a directory (tables and figure); the others: a CSV file


### `ephemeris-nav warehouse collapse`

Displacement curves of the data sets rescaled by speed and persistence, with the figure.

```
ephemeris-nav warehouse collapse <store> --out <out> [--datasets <datasets>]
```

- `--out`: collapse: a directory (tables and figure); the others: a CSV file
- `--datasets`: comma-separated


### `ephemeris-nav warehouse remove`

Delete one version of a data set.

```
ephemeris-nav warehouse remove <store> <dataset> <version>
```


## Reference tables of the software (only after a change of the code; most take minutes to hours)

### `ephemeris-nav sensitivity`

Recompute what the summaries say about each model (reference/sensitivity).

```
ephemeris-nav sensitivity [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav recovery`

Recompute the rung-1 recovery curves of the software (reference/recovery).

```
ephemeris-nav recovery [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav falsepositive`

Recompute the contrasts at a zero difference (reference/recovery).

```
ephemeris-nav falsepositive [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav landscape`

Recompute the rung-2 recovery of the landscape (reference/recovery).

```
ephemeris-nav landscape [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav calibration`

Recompute the simulation-based calibration (reference/recovery).

```
ephemeris-nav calibration [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav mechanics`

Recompute the rung-3 resolution map (reference/recovery).

```
ephemeris-nav mechanics [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav signalling`

Recompute the rung-4 recovery (reference/recovery).

```
ephemeris-nav signalling [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav pool`

Recompute the rung-5 recovery (reference/recovery).

```
ephemeris-nav pool [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav tissue`

Recompute the rung-6 recovery (reference/recovery).

```
ephemeris-nav tissue [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav filaments`

Recompute the rung-7 coarse-graining, emulator and recovery (reference/recovery).

```
ephemeris-nav filaments [--space]
```

- `--space`: simulate positions with z and write under reference/space


### `ephemeris-nav sbi`

Reference table and simulation-based calibration of one rung, 2 to 7 (reference/sbi).

```
ephemeris-nav sbi {2,3,4,5,6,7} [--space]
```

- `--space`: simulate positions with z and write under reference/space
