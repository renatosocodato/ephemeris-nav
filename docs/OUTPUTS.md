# The bundle

What `ephemeris-nav run` writes, for those who read it, or who write a program that does. [Tutorial 3](tutorials/03_reading_a_bundle.md) walks through one. The machine-readable form is `spec/outputs.yaml`; words are explained in the [glossary](GLOSSARY.md).

```
my_bundle/
├── README.md          what this bundle is
├── manifest.json      every file with its SHA-256; versions, parameters, seeds, levels run
├── dictionary.csv     the columns of the tables of metrics: definition, unit, card
├── tables/            the numbers: computed tables as CSV and as Parquet, input tables as CSV
├── workbooks/         one Excel workbook for each level with values, for reading
├── figures/<level>/   PDF, SVG and PNG, with the table behind each panel in source/
└── reports/           master.md first; contrasts.md, the differences between groups; one summary per level; methods.md, summary.json
```

`run` replaces an earlier bundle at the same place. It stops, and deletes nothing, when the directory holds anything else, so keep your own files outside the bundle.

A bundle can be read without the software: tables join by the identifiers of the [data contract](../spec/DATA_CONTRACT.md), and the dictionary explains the columns.

## Tables

| directory | tables | one row per |
|---|---|---|
| `ingest/` | `observations`, `tracks`, `subjects`, `events`; `metrology`; `acquisition.json`, `validation_report.json` | mark, track, subject, event; quantity |
| `primitives/` | `steps`, `steps_reference` | step; step and reference |
| `metrics/` | `track_metrics_long`, `unit_metrics_long`, `field_metrics_long` | value |
| | `track_metrics_wide` | track, epoch and reference |
| `curves/`, `distributions/` | displacement and correlation curves; distributions of steps, turns, rates and gaps | point or bin |
| `summaries/` | `summaries`, `contrasts`; `equivalence` when a margin is declared | group and metric; pair of groups and metric |
| `models/` | readings that depend on a model | varies; group tables name the model in `causal_use`, and tables per track, cell or field follow the group table of the same name |
| `synthetic/` | the data seen again through the instrument twin | mark |
| `quality/` | noise floors, recoverability, recovery and calibration at the design of the data | varies |

### Columns to know

| column | meaning |
|---|---|
| `metric`, `value`, `unit` | the metric is named by its card, for instance `n3.mean_speed` |
| `epoch`, `reference` | part of the track (`baseline` before the event and `post` after it; `all` when there is no event), and the point it is measured from (`soma`, `lesion`, or empty) |
| `n_steps` | steps behind the value |
| `noise_floor`, `recoverable` | what the marking error alone would give; `yes`, `no` or `unknown`: whether the value can be told from it at this design; a value built on the length of the steps needs a recoverable path length too (tables of `metrics/`) |
| `na_reason` | why a value is missing (tables of `metrics/`; elsewhere a missing value is empty) |
| `difference`, `difference_ci90_low`, `difference_ci90_high`, `hedges_g` | a contrast, second group minus first |
| `permutation_p`, `p_floor` | permutation p, and the smallest p the design can give |
| `data_kind` | `empirical`, `in_silico`, `hybrid` or `re_estimated` |
| `causal_use` | what the data set, or the model, allows one to conclude |

### Model tables

| tables of `models/` | reading |
|---|---|
| `landscape_*`, `response_radius` | drift, diffusion and effective potential of the distance to each reference; how far a tip responds |
| `speed_length_tracks`, `rung3_evidence` | speed against length, and which limit of growth describes it best |
| `signalling_*` | onset, adaptation and effective diffusivity of the cue |
| `pool_*`, `tissue_*` | tips that share one polymer pool; cells that share a territory |
| `filament_groups` | filament parameters read back through an emulator |
| `physical_*` | the motion in units of filaments, energy and force, under the constants of `spec/physics.yaml` |
| `ensemble_*`, `fingerprints`, `fit_*`, `system_*` | group-level cards, fitted models of a track, control and coverage |
| `declared_*` | capture and detection, only when a target is declared |
| `sbi_posteriors`, `sbi_predictive` | posterior beside prior for rungs 2 to 7, and whether the fitted model reproduces the summaries |
| `invariants`, `invariants_summary` | the eight checks between levels |

A table is absent when the data cannot feed it: no event, no response tables.

## What a consumer can rely on

- **Every number has an address.** What a report or a figure shows is a cell of a table.
- **The same input gives the same tables.** Data, parameters and seed are in the manifest, and nothing depends on the machine beyond the last bits of a number.
- **The dictionary says what a value is.** The model layers write in `tables/models/`. The group means and contrasts of some of them (tether, speed against length, response to the event) are repeated in `tables/summaries/`; their entries in `dictionary.csv` say from which table they come.
- **Names are stable within a version.** Until version 1.0 a table or column can change between versions; the changelog says so.

## Figures

Every figure is drawn in R from tables of the bundle, one plot per panel, with 90% intervals. `ephemeris-nav figures <bundle>` redraws them; a figure whose table is absent is skipped and named. `spec/outputs.yaml` lists 61 panels; the demonstration bundle holds 59, and the other two need traced processes.

## Several bundles

`ephemeris-nav warehouse` keeps finished bundles as versions in one local directory and reads across them ([tutorial 5](tutorials/05_several_data_sets.md)). Layout: `tables/<directory>/<table>/dataset=<id>/version=<n>/part.parquet`, `bundles/<id>/<n>/`, and `catalog.csv`. A version is never overwritten, and leaves only through `warehouse remove`.

## Size

The demonstration data (six subjects, 72 tips, 180 frames) give about 60 MB, most of it tables and figures. `--no-figures` leaves tables, workbooks and Markdown reports.
