# Input checklist: from the microscope to the software

One page for whoever acquires, marks and hands over data to NAVIGATOR. Each step has a check that the software runs; nothing is
guessed, and a fault stops the run with its rule, its file and its row. The contract is `spec/DATA_CONTRACT.md` and
`spec/data_contract.yaml`; the code is `python/ephemeris_nav/ingest.py`; the tests are `conformance/input_contract.py`.

## 1. Before marking

- [ ] Write down the frame interval from the acquisition protocol, with its unit and who confirmed it. Never use a rate printed in a
      file name or a video identifier (such tokens are often wrong or refer to another setting).
- [ ] Write down the length unit of the coordinates as they will be marked (µm or pixels). The software takes µm and minutes: pixels are multiplied
      by the pixel size before reading, except in ImageJ files, where it is declared.
- [ ] Write down the projection (maximum-intensity projection of n planes, single plane) and whether y grows downward.
- [ ] For marks with z: write down the distance between two slices, whether z grows into the sample, and any correction for the refractive index (`docs/THREE_DIMENSIONS.md`).
- [ ] Mark one still point about twenty times over, without looking at the earlier marks. The SD of x and of y is your marking error: declare it as
      `localization_error`. It decides which values the software calls recoverable; without it, the software estimates it from the stillest
      reference that was marked anew in every frame; with neither, W10 says so and no value is called recoverable. A reference whose mark is often
      carried over from the frame before does not count: its repeated positions hide the error.
- [ ] Give each subject (animal) and each unit (cell) a stable name. The workbook name is the subject; the sheet name is the unit.

## 2. While marking (single-workbook layout)

- [ ] One workbook per subject, one sheet per unit.
- [ ] Row 1: the video identifier (kept as the session; no number is read from it).
- [ ] Row 2: the label of each point over its x column: `cell center`, `Laser Injury center`, `protrusion 1`, `protrusion 2`, ...
      Any other label is declared in the metadata file (`labels`), or the reader stops.
- [ ] Row 3: `Frames`, then `x`, `y` under every label.
- [ ] Column A: the real frame number, one row per frame, increasing, never repeated. A frame that was not marked keeps its row
      with empty cells; never delete or duplicate a row.
- [ ] x and y of a point are both filled or both empty.
- [ ] The lesion centre is copied identically into every sheet of the animal, from the first frame after the lesion on.

## 2a. A table with one row per mark

- [ ] Six columns, in any order and with any name: subject, unit, label, frame, x, y. Their names go in the section `long_table` of the metadata.
- [ ] One row per mark. A frame that was not marked has no row, or a row with x and y empty.
- [ ] The same labels as above; another label is declared under `labels`.
- [ ] Save the table as `CSV UTF-8`. When Excel separates the columns with semicolons and writes decimal commas, declare it:
      `long_table: {separator: ";", decimal: ","}`.

## 2b. While tracking in ImageJ (MTrackJ or TrackMate)

- [ ] One file per cell, named by animal and cell (`S1_Cell1.mdf`); or one MTrackJ file per animal with one cluster per cell.
- [ ] Keep one track number for the soma and one for the lesion in every file (for instance 1 and 2); then one line of metadata names them all.
      In TrackMate the name of a track can be the label itself (`cell center`, `protrusion 3`).
- [ ] MTrackJ: write down the length units per pixel; the file is in pixels. Frames count from 1.
- [ ] TrackMate: set the calibration of the image before tracking; save the session (it keeps names and links). Frames count from 0 there and become
      the numbers that ImageJ shows, from 1.
- [ ] A track must not divide or fuse, and has one mark per frame.
- [ ] The pixel size and the interval in the file are recorded and never used: both are declared in the metadata.

## 3. The metadata file (once per data set)

Copy `spec/acquisition_template.yaml` and fill every field marked REQUIRED: data set name, frame interval, its unit and its source,
length unit, dimension, axis orientation, tracking method and `causal_use` (what the data set supports, and the aliases of the
design, such as genotype with imaging series). Give every subject its group under
`subjects` (`S1: {group: wt}`), with any other factor of the design, and any exclusion decided before analysis
with its rule and who decided. When nothing happened during the recording, write `event: null`.

## 4. Reading and checking

```
ephemeris-nav ingest workbook_single --meta metadata.yaml --out my_dataset  path/to/*.xlsx
ephemeris-nav ingest long_table --meta metadata.yaml --out my_dataset  marks.csv      # one row per mark
ephemeris-nav ingest imagej --meta metadata.yaml --out my_dataset  tracks/*.mdf          # MTrackJ or TrackMate; roles in the section imagej
ephemeris-nav export mtrackj my_dataset --out tracks --pixel-size 0.25                # back to ImageJ, to look at the marks on the movie
ephemeris-nav combine part_a part_b --out my_dataset                                    # distinct subjects, same acquisition
ephemeris-nav validate my_dataset --json my_dataset/validation_report.json
ephemeris-nav run my_dataset --out my_bundle
```

`ingest` writes nothing when a workbook breaks the layout; it lists every fault with its file, sheet and row. `run` validates
first and stops on any error. The bundle keeps `tables/ingest/validation_report.json`, the SHA-256 of every source workbook, and
the fingerprint of the canonical tables (`canonical_sha256`): the same workbooks and metadata give the same fingerprint on any machine.

## 5. When the reader stops

Correct the source, or declare the correction in the metadata file under `source_corrections`, one entry per fault (a range of rows, `row` to `to_row`, for a numbering slip; `column`, a label of row 2, for one mark: `drop` removes that mark only, `split` starts a second track for that label from that row on):

```yaml
source_corrections:
  - {file: S1.xlsx, sheet: "*", row: 45, action: drop, rule: "second copy of frame 41", decided_by: "A. Author"}
  - {file: S2.xlsx, sheet: Cell1, row: 41, action: {set_frame: 38}, rule: "one frame label mistyped", decided_by: "A. Author"}
  - {file: S3.xlsx, sheet: "*", row: 60, to_row: 90, action: {shift_frames: 1}, rule: "numbering slip in the frame column", decided_by: "A. Author"}
  - {file: S4.xlsx, sheet: Cell1, row: 4, column: cell center, action: drop, rule: "first soma mark misplaced", decided_by: "A. Author"}
  - {file: S5.xlsx, sheet: Cell2, row: 20, column: protrusion 3, action: split, rule: "two objects under one label", decided_by: "A. Author"}
```

Each correction applied is recorded in `acquisition.json` with the row, the value found, the rule and who decided. A correction
is a decision of the person responsible for the data; the software never chooses one.

## 6. The rules

| id | level | rule |
|---|---|---|
| E01 | error | a required table or column is absent |
| E02 | error | a value does not have the type or one of the values the contract states; a subject without a group, a contrast that names no group, a unit name shared by two subjects, a coordinate beyond 100 m, no tip marked in two frames in a row, `n_dim` other than 2 or 3, or z filled with `n_dim: 2` |
| E03 | error | duplicate key in any table |
| E04 | error | a mark with some of its coordinates and not all of them (x and y; x, y and z with `n_dim: 3`) |
| E05 | error | a track or subject in the observations is absent from its table |
| E06 | error | an event's reference or scope is absent from the data |
| E07 | error | frame not an integer, or frames not increasing within a track |
| E08 | error | a required metadata field is absent (frame interval, units, dimension, axis orientation, ...) |
| E09 | error | a subject-scope reference (the lesion) differs between the units of a subject |
| E10 | error | an observation disagrees with its track on role, unit or subject |
| E11 | error | an empirical or hybrid row without its source file and cell, or a data set without source checksums; a generated data set without its generator or seed |
| E12 | error | an exclusion whose target is absent from the data |
| W01 | warning | gaps inside a track, reported as a spectrum (never filled) |
| W02 | warning | a track with fewer than two observations in an epoch |
| W03 | warning | coordinates on a lattice (quantisation step); lists them when recordings have different ones, each treated with its own |
| W04 | warning | a reference moves more than the stated jitter |
| W05 | warning | the declared frame interval equals the one a header token implies |
| W06 | warning | a header carries a rate or interval token; recorded, never used |
| W07 | warning | a step of a tip or soma between consecutive frames beyond the median plus 10 robust SD of all such steps in the data set: a possible mis-placed mark, listed with track, frames and source cell |
| W08 | warning | a field shift: at one frame step at least half of the somas of a subject (two or more) move beyond the W07 tip limit in one direction; the whole field moved, and the tips with it |
| W09 | warning | a subject without the event that others have (no mark of the lesion, for instance): its whole tracks form the epoch `all`, apart from `baseline` and `post` |
| W10 | warning | the marking error is neither declared nor told by the data: every reference repeats its position more often than independent marks would (more than 10 points above chance), or never moves, or there is none. No value will be called recoverable; declare `localization_error` |
| W11 | warning | a subject of the metadata file that no mark names: a label may be misspelled |
| W12 | warning | `n_dim: 3` without `z_orientation`: the sign of every handedness assumes right-handed axes |
| W13 | warning | `n_dim: 3` and the marking error along z neither declared nor told by a reference that moves along z: that of the plane stands in; declare `localization_error_z` |

The workbook readers also stop on: an unnamed column with values, a label without a role, x and y headers missing, a frame that is
not an integer, a repeated frame (with its rows, and whether the copies are identical), frame numbers absent next to a repeated
one (a possible numbering slip), and a lesion that differs between sheets.

Every reader also stops on: a subject of the data without an entry under `subjects`, a mark present in two files, a coordinate that is not a finite
number, a mark without its subject, unit or label, and a file that is not in UTF-8.

The ImageJ readers also stop on: a file of another kind or cut short, a file whose animal or cell is not declared, a track without a role, a
declared track that is absent, two marks of a track at one frame, a TrackMate track that divides or fuses, a frame or coordinate that is not a number,
coordinates in pixels without a declared pixel size, a pixel size in the file that differs from the declared one by more than 0.1%, a table without
its unit, and an MTrackJ reference point without a role. Spots outside any track and tracks hidden in TrackMate are left out and counted in
`acquisition.json` (`source_calibration`).

## Targets and margins (optional, only you can set them)

- [ ] `declared.target_radius` per reference, `declared.detection_radius`, `declared.equivalence_margin` with `equivalence_reason`: see `spec/acquisition_template.yaml`. Nothing is computed for what is left out.
- [ ] `physics`: any constant of `spec/physics.yaml` that is known better for this preparation, and the cue (`cue_uM`, `cue_diffusion_um2_min`, `cue_gradient_per_um`, `sensing_time_min`) if the sensing limit is wanted.
