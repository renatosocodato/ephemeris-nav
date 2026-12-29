# Data contract: how empirical input is read and formatted

Reader: `python/ephemeris_nav/ingest.py`; checklist: `docs/INPUT_CHECKLIST.md`; metadata template: `spec/acquisition_template.yaml`. The machine-readable form is `data_contract.yaml`; `tools/check_spec.py` checks it. This text explains it.

The same tables hold measured data and simulated data. That is what lets one metric engine measure both and lets a model be tested against data with the same code.

## 1. What wide workbooks teach

Tracked points often arrive as wide workbooks: one sheet per cell, three header rows, one column pair per tracked point. These problems come from that layout or from how it is read:

| practice | consequence | rule that replaces it |
|---|---|---|
| a point is identified by its column position, and a distance series by its position in a list | a series can be stored under the wrong label | identity by name and role, in every table |
| metadata inside file names and header strings | a wrong frame rate can travel with every file | declared metadata, with its source and certainty |
| unit, frame interval and epoch implicit | the same number means different things in two data sets | explicit, typed, and required |
| a missing frame is an empty cell, later deleted | steps across gaps counted as one frame; late tracks paired with early references | the real frame index is kept; gaps are derived, never closed |
| cells and animals dropped by editing the analysis code | the selection cannot be read from the data | an `exclusions` table with rule and author |
| the same variable names reused across animals, files appended | results depend on evaluation order | no hidden state; every table is keyed |

## 2. Reading principles

1. **The source file is immutable.** It is stored as received with its SHA-256.
2. **Read by name and role, never by position.** Header rows are parsed into names; a reader that cannot name a column stops.
3. **Never compress.** The frame index of the source is kept. A missing observation is an absent row.
4. **Every value is traceable.** Each canonical row records the file and the sheet and cell (or row) it came from.
5. **One reader per source format**, all writing the same canonical tables and an ingestion report.
6. **Nothing is guessed.** Frame interval, units, dimension and axis orientation are declared, or ingestion fails.

## 3. The canonical tables

Long format. References are entities like tips, told apart by `role`.

| table | one row per | what it carries |
|---|---|---|
| `observations` | tracked point per frame | ids, role, frame, coordinates, optional covariates, source locator, `data_kind` |
| `tracks` | tracked entity | role, scope of a reference, original label, parent (for trees), annotator |
| `subjects` | subject | session, design factors, subject covariates, blinding code |
| `events` | event | name, scope, first frame after the event, the reference it brings, boundary policy |
| `exclusions` | exclusion | what, which frames, the rule, who decided, where it applies |
| `acquisition` | data set | frame interval and its source, units, dimension, projection, axis orientation, tracking method, localisation error, `causal_use`, checksums |
| `steps` (optional) | movement vector | displacement between two frames, for sources that have no positions |

Identifiers are stable and unique within a data set: `subject_id`, `unit_id` (a cell), `track_id` (a protrusion tip, or a reference). A tip keeps its `track_id` across an event.

**References and their scope.** A soma is a reference of scope `unit`: it applies to the tips of its cell and may move. A lesion is a reference of scope `subject`: it applies to every cell of that animal. A reference can be a tracked point (rows in `observations`) or a fixed point (one row, valid from the frame of its event).

**Epochs** are not files and not columns. They are derived from `events`: the frames before the first frame of an event and the frames from it on. The step that crosses the event follows the declared `boundary_policy` and is never dropped silently.

**Time.** `frame` is an integer. Time is `frame × frame_interval`. Irregular time stamps are not read: the interval must be constant.

**Units.** Coordinates are in µm (`length_unit: um`) and the frame interval in minutes (`time_unit: min`): the grids, bins, windows and priors of the software are stated in them, so any other unit is stopped (E02). Every value is written with its unit.

**Axis orientation.** Image coordinates have y growing downward. Signed quantities about a reference (tangential rate, handedness, winding) change sign with it, so the orientation is required.

**Covariates.** Any number of named per-observation columns (fluorescence, biosensor ratio) and per-subject columns (stimulus strength). They stay in the tables; no metric uses them yet.

**Labels.** `data_kind` on every row (`empirical`, `in_silico`, `hybrid`, `re_estimated`) and `causal_use` on every data set (what readings it supports, and the aliases of its design).

## 4. Mapping of the workbook layout

Reader `workbook_single` (one workbook per animal, one sheet per cell):

| in the workbook | goes to |
|---|---|
| file name `<Group>_<Sex>_<n>.xlsx` | `subjects.subject_id`; group and sex only as a cross-check against declared factors |
| sheet name | `unit_id` |
| header row 1 (video identifier string) | `subjects.session_id`; no number is parsed out of it |
| header row 2 (entity labels) | `tracks.label_original` and `role`: "cell center" to `reference:soma` (scope unit), "Laser Injury center" to `reference:lesion` (scope subject), "protrusion k" to `tip` |
| header row 3 (`x`, `y`) | checked, not stored |
| column 1 | `frame` |
| each column pair, each data row with both values | one row of `observations` |
| each column pair, a row with both values empty | no row |
| a row with one value of a pair | error |
| first frame with a lesion coordinate | one row of `events` (name `lesion`, scope subject) |

Reader `workbook_pair` (baseline workbook and injury workbook) maps the same way, with the two files joined on the frame index.

The ingestion report lists: counts per table; duplicate keys; non-increasing frames; half-filled pairs; the gap spectrum of every track; the quantisation step found; whether the lesion position agrees between the sheets of an animal; tracks with fewer than two observations in an epoch.

## 4b. Validation and readers

- `python -m ephemeris_nav validate <dataset>` applies the contract as data (columns, types, enumerations and keys read from
  `data_contract.yaml`) and the rules E01 to E12 (errors) and W01 to W10 (warnings) listed in `docs/INPUT_CHECKLIST.md`. `run`
  validates first and stops on any error; the bundle keeps `tables/ingest/validation_report.json`.
- `canonical_sha256`, the fingerprint of the canonical tables: the same sources and metadata give the same value.
- `python -m ephemeris_nav ingest workbook_single|workbook_pair --meta <metadata.yaml> --out <dataset> <files>` reads the workbooks in
  place, records the SHA-256 of each and the sheet and cells of every value (`source_file`, `source_locator`), and writes nothing
  when the layout is broken: every fault is listed with file, sheet and row.
- Every acquisition value comes from the metadata file. A rate token in a header is recorded (`header_rate_tokens`) and never
  used; W05 fires if the declared interval equals the one the token implies.
- A fault in a source is resolved by the person responsible for the data, either in the source or as a `source_corrections`
  entry (drop a row, set the frame of one row, shift the frames of a range of rows, `row` to `to_row`, or, with `column`, drop one mark or split one track in two from a row on) with rule and author; each correction applied is recorded in `acquisition.json`.
- Provenance columns are required on empirical and hybrid rows; a generated data set records its generator or seed instead.
- Round trip through the single-workbook layout is exact to 15 significant digits, the precision a workbook keeps.
- `python -m ephemeris_nav ingest long_table --meta <metadata.yaml> --out <dataset> <table.csv|table.parquet>` reads a long table,
  one row per mark (subject, unit, label, frame, x, y; the column names in `long_table.columns` of the metadata); a row with both
  coordinates empty is an absent mark; `include_subjects` keeps some subjects, `subject_map` renames them. Every fault (x without
  y, a frame that is not an integer, a repeated mark, a label without a role) is listed with its row and nothing is written. The
  source locator of a mark is its row (`row N`, 1 = first data row). A long table written from workbook-read tables gives the
  same canonical tables (conformance).
- `python -m ephemeris_nav ingest trackmate|mtrackj|imagej --meta <metadata.yaml> --out <dataset> <files>` reads the track files of ImageJ
  (`python/ephemeris_nav/imagej.py`): MTrackJ `.mdf`, and the TrackMate session, export of tracks and table of spots; `imagej` takes any of
  them, told apart by content. The section `imagej` of the metadata gives each file its subject and unit and each track its role
  (`spec/acquisition_template.yaml`). TrackMate frames, from 0, become 1, 2, ...; MTrackJ frames, from 1, stay. Coordinates in pixels
  need a declared `pixel_size`. The calibration written in a file is kept in `source_calibration` of the sidecar and never used.
- `python -m ephemeris_nav export mtrackj|trackmate|trackmate_simple|trackmate_csv <dataset> --out <directory>` writes one file per unit and
  the metadata section that reads it back.
- `python -m ephemeris_nav combine <dataset> <dataset> ... --out <dataset>` joins canonical data sets with the same acquisition and
  distinct subjects, validates the whole, and records each part (reader, sources, fingerprint) under `combined_from`.
- `--subjects A,B` (long table) reads some subjects only; `--faults-json <file>` writes the list of layout faults, empty when the
  files are read, so that a stopped read leaves a record.
- `python -m ephemeris_nav compare <dataset_a> <dataset_b>` compares two canonical data sets mark by mark (track_id, frame), subject
  by subject: marks in both, the largest difference, marks in one only, and the tracks that differ.
- `python -m ephemeris_nav summary <bundle>` gives the counts of a bundle.
- `acquisition.contrasts` (a list of `{first, second}`) restricts the contrasts to those declared, each second minus first, in the
  three engines; with none declared every pair of groups is computed, the later group (order of `subjects`) minus the earlier.
  `acquisition.group_colours` sets the colour of each group in the figures.

Validation on a real cohort is run outside this repository, with these commands and a metadata file kept with the data.

## 5. Formats

- **Parquet (Arrow)** for the tables: read natively by Python, R and Julia, typed, compact.
- **CSV** as a readable fallback, one file per table.
- **JSON or YAML** for `acquisition` and for the ingestion report.
- A data set is a folder holding the tables, the sidecar, the report and the checksums of its sources.

## 6. Tests of the contract

1. **Round trip**: canonical tables written back to the single-workbook layout and read again are identical.
2. **Provenance**: every observation resolves to a value in a source file with a matching checksum.

## 7. For those who acquire the data

The largest gain is to remove the copy-and-paste into a spreadsheet: read the tracker's results table directly, and ask for one metadata sheet filled once per session (frame interval, units, calibration, who marked, blinding code, events). The readers of MTrackJ and TrackMate files do this.

## 8. Open points

- The workbook pair (baseline; injury) is tested on generated files only; whether the injury frames continue or restart is declared in the metadata.
- Irregular time stamps (column `t`) have a place in the contract and are stopped (E02) in this version, so that they are never ignored in silence.
- Positions with z are computed with `n_dim: 3`; with `n_dim: 2` a filled z is stopped (E02) unless `z: project` asks for the projection.
