# Changelog

## 0.1.0-rc3 (release candidate)

The first complete version.

- **Reads** long tables, Excel workbooks, MTrackJ and TrackMate files, against one input contract; faults are listed with file and row.
- **Computes** 228 of the 243 metrics of the catalogue from positions in the plane and 229 from positions in space, in 22 levels; 11 need data beyond tip positions (`spec/coverage.yaml`).
- **Two or three dimensions**: marks with z are measured in space (`n_dim: 3`), with the marking error along z apart; a source with z is never flattened unless you ask for it (`docs/THREE_DIMENSIONS.md`).
- **Three engines**, Python, R and Julia, that agree to 1e-9 on the fixtures and the demonstration data, model rungs 2 to 7 included, and stop with the same message on data that would give a wrong number.
- **Difficult but correct data** are read and drawn: names such as 009, accents, a byte-order mark, decimal commas, rows out of order, tips without any reference, very short tracks.
- **Quality of every value**: 90% intervals, noise floor, recoverability at the design, reason of each missing value; the marking error is taken only from what tells it, and is `unknown`, with a warning, when nothing does; eight invariants tie the levels together.
- **Bundle**: tables, dictionary, workbooks, 87 figures and an atlas for the demonstration data, Markdown reports, manifest with checksums; a warehouse reads across bundles.
- **Packages**: `ephemeris-nav` for Python installs as a wheel that holds everything it reads; the engines in R (`ephemerisnav`, `nav_run`) and Julia (`EphemerisNav`, `run_dataset`) also install by themselves, with their own tests.
- **Your files are safe**: `run` replaces an earlier bundle only; a directory that holds anything else, or the data set, stops it before anything is deleted.
- **Literature**: the 35 cards that take a law from it have sources and a verdict; 32 cards are tested by simulation or numerical solution.
- **Evidence**: two public data sets of real tracks, compared with celltrackR, TrackMate and CellTracksColab by one command (`evidence/`).
- **Documentation**: installation, `ephemeris-nav doctor`, six tutorials and the examples of the API that run as a test, command reference, models and what a design can resolve, verification.

Known limits

- Two of the 61 figure panels and 11 cards wait for traced processes or other data.
- Recovery curves against a known truth, over designs, exist for eight metrics of rung 1; the other metrics carry the noise floor and flag of the instrument twin.
- The TrackMate reader is tested on files written to its format; a session saved by TrackMate 7 with links has not been read yet.
- The flag `recoverable` is a guide, not a proof: some accepted values lie far from the truth, more often for metrics of turning such as sinuosity (`evidence/README.md`, section 3).
- In space, the slices of a stack are taken to be recorded at one time.
- In space, the overlap of territories tells tiling cells from independent ones with about ten tips a cell; with three it is 0 in both cases.
- On Windows the tutorials, written for a Unix shell, are not run as a test; everything else is.
