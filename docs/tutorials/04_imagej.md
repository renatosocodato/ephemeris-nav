# 4. Tracks from ImageJ, and back

About five minutes. MTrackJ and TrackMate files hold positions and track numbers, but not which animal, which cell, or which track is the soma. You say so once, in the metadata. This tutorial needs no ImageJ: it writes the canonical tables of tutorial 1 as MTrackJ files and reads them back.

## Write

```bash
ephemeris-nav export mtrackj work/tutorial --out work/mtrackj --pixel-size 0.142
ls work/mtrackj
```

```text
8 files, and imagej_metadata.yaml that reads them back: work/mtrackj
```

One file per cell. Open one over its movie in ImageJ (MTrackJ, Load) to look at the marks: this is the quickest way to find a misplaced one. MTrackJ works in pixels, so `--pixel-size` gives the length units per pixel.

## Declare what each track is

`work/mtrackj/imagej_metadata.yaml` was written with the files. In your own work you write this part, in the section `imagej`:

```bash
sed -n '/^imagej/,/^[a-hj-z]/p' work/mtrackj/imagej_metadata.yaml | head -20
```

A track that is not declared stops the reader. If you always give the soma track 1 and the lesion track 2, three lines name every file at once: `tracks: {"1": cell center, "2": Laser Injury center}`, `other_tracks: protrusion`, and a `file_pattern` that reads animal and cell from the file name. The template (`spec/acquisition_template.yaml`) shows each option.

## Read back, and compare

```bash
ephemeris-nav ingest imagej --meta work/mtrackj/imagej_metadata.yaml --out work/from_imagej work/mtrackj/*.mdf
ephemeris-nav compare work/tutorial work/from_imagej --tolerance 1e-6 --json work/compare.json
```

```text
validation: PASS ...
4 of 4 subjects identical
```

`compare` puts two data sets side by side, mark by mark. Use it also when the same movie was tracked twice, or when a table was exported again and you want to know what changed.

For TrackMate the steps are the same with `trackmate` in place of `mtrackj`. Set the calibration of the image before tracking and save the session, which keeps the names of the tracks and their links. TrackMate counts frames from 0; the reader turns them into the numbers that ImageJ shows, from 1. The same command reads both kinds of file.

Next: [5. Several data sets](05_several_data_sets.md).
