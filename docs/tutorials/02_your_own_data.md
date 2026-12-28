# 2. Your own data, and what happens when a file has a fault

About ten minutes. You fill a metadata file, meet three common faults on purpose, and correct them. The tables come from tutorial 1; `docs/INPUT_CHECKLIST.md` is the one-page list to keep beside the microscope.

## Which reader

| you have | reader |
|---|---|
| one table, one row per mark (CSV or Parquet) | `long_table` |
| an Excel workbook per animal, a sheet per cell | `workbook_single` |
| two workbooks per animal, before and after the event | `workbook_pair` |
| tracks made in ImageJ with MTrackJ or TrackMate | `imagej` (tutorial 4) |

## The metadata file

Copy the template and fill the fields marked REQUIRED.

```bash
mkdir -p work && cp spec/acquisition_template.yaml work/my_metadata.yaml
grep -c REQUIRED work/my_metadata.yaml
```

Three fields deserve thought, because no software can check them:

- `frame_interval`: the time between two frames in minutes, from the protocol, with who confirmed it in `frame_interval_source`. Every speed scales with it. A rate found in a file name is recorded and never used.
- `causal_use`: what the design supports. If one genotype was imaged in one series and the other in another, write it here; the sentence travels with every table.
- `contrasts`: which groups are compared, each read as second minus first. Left empty, every pair is.

If you leave a required field empty, the reader stops before reading anything:

<!-- stops -->
```bash
ephemeris-nav ingest long_table --meta work/my_metadata.yaml --out work/mine examples/tutorial/marks.csv
```

```text
nothing was written: the metadata file lacks dataset_id, frame_interval, frame_interval_source, length_unit, tracking_method, causal_use: nothing is guessed
```

A finished file is `examples/tutorial/metadata.yaml`. 
## The table

The table has one row per mark and six columns: the subject (an animal or a dish), the unit (a cell), the label of the point, the frame, x and y. If your columns have other names, map them in the section `long_table` of the metadata, as the finished file does. The label is `cell center`, `protrusion 1`, `protrusion 2` and so on; any other name needs a role under `labels`.

- Time is in minutes and length in micrometres: 30 seconds is `frame_interval: 0.5`, and coordinates in pixels are multiplied by the pixel size first. Anything else is stopped, because the constants of the software are stated in these units.
- If something happened during the recording, such as a lesion, the section `event` names the point that marks it. If nothing happened, write `event: null`; the whole track is then one epoch, called `all`.

## Three faults

Take the marks and damage them as a tired person would: one mark entered twice, one label misspelled, one y left out.

```python
import pandas as pd
m = pd.read_csv('examples/tutorial/marks.csv')
m.loc[500, 'point'] = 'protusion 1'
m.loc[700, 'y_um'] = None
m = pd.concat([m.iloc[:301], m.iloc[300:]])      # row 301 twice
m.to_csv('work/faulty.csv', index=False)
```

<!-- stops -->
```bash
ephemeris-nav ingest long_table --meta examples/tutorial/metadata.yaml --out work/mine work/faulty.csv
```

```text
the source files do not meet the layout; nothing was written:
faulty.csv row 702: x and y not both present
faulty.csv: label 'protusion 1' has no role (add it to labels in the metadata file)
faulty.csv rows 301, 302: ...
```

All faults are listed at once, each with its row (1 is the first row of data). Correct the table and read it again. For workbooks, where the original should stay untouched, the correction can be declared in the metadata instead, with its rule and who decided it (`source_corrections`, `docs/INPUT_CHECKLIST.md` section 5).

The software never chooses a correction. Which of two marks is right is a decision of the person who made them.

## Leaving marks out

A mark that is well formed but should not count is not deleted from the table. It is excluded by a rule, in the metadata, before the analysis:

```bash
cat examples/tutorial/metadata.yaml - > work/with_exclusion.yaml <<'YAML'

exclusions:
  - {exclusion_id: X1, level: track, target_id: "S1|Cell1|protrusion 2", rule: "tip leaves the field", decided_by: "you"}
YAML
ephemeris-nav ingest long_table --meta work/with_exclusion.yaml --out work/excluded examples/tutorial/marks.csv
cat work/excluded/exclusions.csv
```

```text
validation: PASS ...
...X1,track,S1|Cell1|protrusion 2,...tip leaves the field,you...
```

The observations stay in the tables, the exclusion stands beside them, and the bundle carries both.

## Checking again

`validate` repeats the check at any time, for instance after editing a canonical table by hand:

```bash
ephemeris-nav validate work/excluded
```

The codes (E01 to E12 stop the run, W01 to W11 inform) are explained in section 6 of `docs/INPUT_CHECKLIST.md`. W07 is worth reading for every new data set: it lists steps so long that a mark may be in the wrong place. W10 says that nothing in the data tells the marking error; declare `localization_error`, or every `recoverable` will read `unknown`.

Next: [3. Reading a bundle](03_reading_a_bundle.md).
