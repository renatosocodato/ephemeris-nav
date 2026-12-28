# 1. From a table of marks to a bundle

About five minutes, plus the installation (`docs/INSTALL.md`). You start from what a person who tracked cells would hand over, a table with one row per mark, and finish with a bundle: every metric, summary and contrast, each with its unit and definition. All commands are run from the root of the repository; what they write goes into `work/`, which Git ignores.

The data are generated (`data_kind: in_silico`), so nothing here says anything about real cells. That is their use: we know the rule that made them, and tutorial 3 compares the readings with it.

## The two files you need

`examples/tutorial/marks.csv` holds the marks: four animals, two cells each, 180 frames.

```bash
head -4 examples/tutorial/marks.csv
```

```text
animal,cell,point,frame,x_um,y_um
S1,Cell1,cell center,1,129.362,67.308
...
```

The column `point` says what was marked: `cell center` (the soma), `Laser Injury center` (the lesion), and `protrusion 1`, `protrusion 2` and so on (the tips).

`examples/tutorial/metadata.yaml` holds what a table cannot say: the time between frames and who confirmed it, the units, the groups, the event that separates the two epochs, and what the data may be used to claim. Nothing is guessed: a required field that is empty stops the reader.

## Read and check

```bash
ephemeris-nav ingest long_table --meta examples/tutorial/metadata.yaml --out work/tutorial examples/tutorial/marks.csv
```

```text
validation: PASS  (0 errors, 2 warnings)  canonical sha256 8a3cdd5045a8eec6
W01 warning [observations] n=16  gaps inside a track ...
W03 warning [observations] n=1  coordinates on a lattice ...
canonical tables: work/tutorial
```

`work/tutorial` now holds the canonical tables: `observations.csv`, `tracks.csv`, `subjects.csv`, `events.csv`, and `acquisition.json` with the metadata and the checksum of the source. The two warnings are facts to know, not faults: 16 tracks miss some frames, which are never filled, and the coordinates sit on a grid of 0.142 µm, the size of a pixel. The number at the end of the first line is the fingerprint of the tables: the same marks and metadata give the same one on any machine.

## Run

```bash
ephemeris-nav run work/tutorial --out work/tutorial_bundle --no-figures
```

```text
bundle written: work/tutorial_bundle (192 files)
```

This takes one to two minutes on a free machine and needs only Python. Without `--no-figures` the same command also draws the figures in R; that takes longer and needs the optional parts that `ephemeris-nav doctor` lists.

## Look

```bash
ls work/tutorial_bundle work/tutorial_bundle/reports
```

```text
README.md
dictionary.csv
manifest.json
reports
tables
workbooks
...
contrasts.md
master.md
methods.md
...
```

Open `work/tutorial_bundle/reports/master.md` first. The metrics are sorted into *levels*, from N0 (the quality of the marks) to N20 (dimensionless numbers); N3, for instance, holds speed and pauses. The report has one section per level, by group and epoch. `reports/contrasts.md` holds the differences between the groups. Then the workbooks in `workbooks/`, one per level. The mean speed of the tips, for instance:

```bash
grep "Mean speed" work/tutorial_bundle/reports/N3.md
```

```text
| Mean speed |  | baseline | Group A | 10 | 0.765 | 0.741 to 0.789 | um/min |
...
```

The other three rows are group B, and both groups after the lesion.

Read it as: in group A before the lesion, ten tips moved at 0.765 µm/min on average, with a 90% interval from 0.741 to 0.789. The unit of inference is the tip. The interval comes from resampling the tips.

Baseline and post-lesion are always two separate rows. The software never pools them.

Next: [2. Your own data](02_your_own_data.md), or [3. Reading a bundle](03_reading_a_bundle.md) to learn what the numbers can and cannot carry.
