# Using the software from a program

Most work needs only the [command line](COMMANDS.md), and a bundle can be read by any program that reads CSV or Parquet ([OUTPUTS.md](OUTPUTS.md)). This page is for those who call the engines themselves.

Version 0.1: names can still change before 1.0, and the changelog will say so. What is not listed here is internal.

## Python

```python
from ephemeris_nav import core, ingest

report = ingest.validate('examples/demo_dataset')
print(ingest.summary(report).splitlines()[0])

ds = core.read_dataset('examples/demo_dataset')
res = core.compute(ds)
M = res['track_metrics_long']
print(M[(M.metric == 'n3.mean_speed') & (M.epoch == 'baseline')].value.mean().round(3))
```

```text
validation: PASS ...
0.784
```

`core.compute` gives the metric engine's tables. The model readings, the noise floors and the bundle are added by `bundle.build`, or by `ephemeris-nav run`.

To see what a coarser instrument would have measured, record the data again with one frame in two and more error on every mark:

```python
from ephemeris_nav import core, twin

ds = core.read_dataset('examples/demo_dataset')
for name, d in (('as recorded', ds), ('coarser', twin.observe(ds, dict(frame_step=2, sigma=0.3)))):
    M = core.compute(d, summaries=False)['track_metrics_long']
    print(name, M[M.metric == 'n3.mean_speed'].value.mean().round(3))
```

```text
as recorded 0.825
coarser 0.669
```

<!-- functions -->
### Reading and checking

**`ingest.read_long_table(files, meta, out)`**

A long table, one row per mark (CSV or Parquet): subject, unit, label, frame, x, y, with the column names given in the metadata (`long_table.columns`), and z with n_dim 3; a row with all its coordinates empty is an absent mark. Labels take their role as in the workbooks (`labels` in the metadata). `long_table.include_subjects` keeps some subjects only; `long_table.subject_map` renames them. Every fault is listed with its file and row (1 = first data row) and nothing is written.

**`ingest.read_workbook_single(files, meta, out)`**

One workbook per subject (`<subject>.xlsx`), one sheet per unit, three header rows; see spec/DATA_CONTRACT.md, section 4.

**`ingest.read_workbook_pair(pairs, meta, out)`**

A baseline and an injury workbook per subject ({subject: (baseline.xlsx, injury.xlsx)}); same sheets in both. The injury workbook's frames continue the baseline's or restart at one: the metadata states which (`injury_frames: continue` or `injury_frames: {restart_at: <first injury frame>}`), and the reader never infers it.

**`imagej.read_imagej(files, meta, out, forms=None)`**

MTrackJ and TrackMate files to canonical tables; the section imagej of the metadata gives each file its subject and unit and each track its role. Every fault is listed and nothing is written when there is one.

**`imagej.write_imagej(dataset, out, form, pixel_size=1.0)`**

One file per unit, readable by ImageJ, and the metadata file that reads it back (imagej_metadata.yaml). Tracks are numbered from 1 in the order of the tables; a subject-scope reference is written in the file of every unit of the subject.

**`ingest.validate(path, tol=None)`**

Check a directory of canonical tables against the contract. Returns a report (dict): status is pass or fail, issues lists each rule broken with its table, count and first rows, canonical_sha256 is the fingerprint of the tables. tol is the largest allowed movement of a fixed reference.

**`ingest.summary(rep)`**

The report of validate as text.

**`ingest.combine(datasets, out, dataset_id=None, causal_use=None, subject_order=None)`**

Canonical data sets with the same acquisition and distinct subjects -> one data set, validated; the acquisition records each part (its reader, sources and fingerprint). `subject_order` (a list of subject ids) orders the subjects table, which orders the groups and so the sign of every contrast (later minus earlier).

**`core.read_dataset(path)`**

Canonical tables of a directory: a dict with obs, tracks, subjects, events (data frames) and acq (the metadata).

### Computing

**`core.compute(ds, eps=1e-09, summaries=True)`**

Every table of the metric engine from a data set of read_dataset: a dict of data frames (steps, steps_reference, track_metrics_long, unit_metrics_long, field_metrics_long, curves, distributions, metrology, summaries, contrasts, selftest). eps is the numerical zero in data units.

**`bundle.build(dataset, out, spec_dir=None, profile='descriptive', with_twin=True, say=None)`**

Validate a data set, compute every table and write the bundle without its figures: tables, dictionary, workbooks, Markdown reports. dataset and out are directories; spec_dir is the directory spec/, by default the one of the software; say is called with a line of text as each part begins. Call finalize after the figures, or at once when there are none. An earlier bundle at out is replaced; a directory that holds anything else stops the run.

**`bundle.finalize(out, spec_dir=None)`**

Write README and the manifest with checksums, after figures exist.

**`invariants.run(bundle, spec_dir=None)`**

The eight invariants of a bundle, from its tables: one row per check, group, epoch and reference, with both sides, a margin and a status.

### Simulated instruments

**`twin.observe(ds, params)`**

The data set as an instrument would record it. params may hold frame_step, sigma, sigma_reference, quantum, p_gap, seed and replicate; what is left out keeps its value in DEFAULTS, which changes nothing.

**`twin.freeze(ds)`**

Every tracked point held at its mean observed position: the data set that marking error alone would turn into tracks.

**`twin.write(ds, path)`**

Write a data set as canonical tables.

### Several bundles

**`warehouse.add(store, bundle)`**

Keep a finished bundle as a new version of its data set. Returns its row of the catalogue and whether it is new: the same tables again add nothing. The tables are written before the catalogue, so that a run cut short leaves no version behind.

**`warehouse.catalog(store)`**

The catalogue of a warehouse: one row per version of a data set.

**`warehouse.query(store, table, datasets=None, metric=None, all_versions=False)`**

One table over the data sets of a warehouse, for instance 'metrics/track_metrics_long': the latest version of each unless all_versions.

**`warehouse.reference(store, dataset)`**

Each group mean of `dataset` beside the group means of the other data sets, for the same metric, epoch, reference and unit. The unit of inference stays the track inside each data set; across data sets a group mean counts once. position: share of the other means below.

**`warehouse.collapse(store, datasets=None)`**

(curves, quality). A curve is the mean squared displacement of one group and epoch of a data set, against lag, in um and min; rescaled, it is divided by (S P)^2 and the lag by P, S the mean speed and P the persistence time of the same group and epoch. quality = 1 - D / D0, D the mean distance of the pairs of curves from different data sets after rescaling and D0 before it: 1 when the curves fall on one another, 0 when the rescaling brings nothing, below 0 when it drives them apart.

**`warehouse.remove(store, dataset, version)`**

Delete one version of a data set from the warehouse.

<!-- end -->

A function that cannot go on stops with `SystemExit` and a message meant for a person; catch it if your program should continue.

## R

As a package ([installation](INSTALL.md)), one call computes every table:

```
library(ephemerisnav)
all <- nav_run("my_data", "tables", noise = 20)   # also written as CSV; ?nav_run
```

In a copy of the repository the same functions can be loaded from their files:

```r
for (f in c("space", "core", "cards")) source(file.path("r/ephemerisnav/R", paste0(f, ".R")))
ds <- nav_read("examples/demo_dataset")
res <- nav_compute(ds)
m <- res$track_metrics_long
cat(round(mean(m$value[m$metric == "n3.mean_speed" & m$epoch == "baseline"], na.rm = TRUE), 3), "\n")
```

```text
0.784
```

| function | what it does |
|---|---|
| `nav_run(dataset, out, noise, parquet)` | everything below in one call |
| `nav_read(path)`, `nav_compute(ds)`, `nav_write(res, out)` | read canonical tables, compute the engine's tables, write them as CSV |
| `nav_twin(ds, params)` | the instrument twin |
| `nav_noise(ds, res, replicates)`, `nav_attach_noise(res, N)` | the noise floor and the flag `recoverable` of every value |
| `nav_landscape`, `nav_mechanics`, `nav_signalling`, `nav_pool`, `nav_tissue`, `nav_filaments`, `nav_ensemble`, `nav_physical`, `nav_fits`, `nav_systems`, `nav_declared` | the model readings, from `ds` and `res` |
| `nav_invariants(bundle)` | the eight checks of a bundle |

`Rscript r/run_navigator.R <data set> <output>` computes the engine's tables and the model readings, and shows how the files are loaded; with `--noise` it adds the noise floor and the flag `recoverable` of every value; `r/run_twin.R` and `r/run_invariants.R` run the other two.

## Julia

Installed as a package ([installation](INSTALL.md)), or in a copy of the repository with `--project=julia/EphemerisNav`:

```julia
using EphemerisNav, DataFrames, Statistics
ds = read_dataset("examples/demo_dataset")
res = compute(ds)
m = res.track_metrics_long
println(round(mean(m[(m.metric .== "n3.mean_speed") .& (m.epoch .== "baseline"), :value]), digits=3))
```

```text
0.784
```

| function | what it does |
|---|---|
| `read_dataset`, `compute`, `write_tables`, `run_dataset` | read, compute, write; `run_dataset(dataset, out)` does all three and adds the model readings |
| `twin`, `write_twin` | the instrument twin |
| `noise_quality`, `attach_noise` | the noise floor and the flag `recoverable` of every value; `run_dataset(...; noise=20)` or `--noise` on the command line does both |
| `simulate`, `simulate_two_centre`, `simulate_protrusion`, `simulate_signalling`, `simulate_pool`, `simulate_tissue`, `simulate_filaments` | the models of rungs 1 to 7 ([MODELS.md](MODELS.md)) |
| `write_simulation` | a simulation as canonical tables, ready for any engine |
| `landscape`, `mechanics`, `signalling`, `pool`, `tissue`, `filaments`, `ensemble`, `physical`, `fits`, `systems`, `declared`, `invariants` | the model readings and the eight checks |

`julia --project=julia/EphemerisNav julia/run_simulator.jl` runs the simulators from a file of parameters; its header gives the format.
