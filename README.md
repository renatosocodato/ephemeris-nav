# NAVIGATOR-Ephemeris

[![tests](https://github.com/renatosocodato/ephemeris-nav/actions/workflows/tests.yml/badge.svg)](https://github.com/renatosocodato/ephemeris-nav/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/ephemeris-nav?include_prereleases)](https://pypi.org/project/ephemeris-nav/)
[![licence](https://img.shields.io/badge/licence-Apache--2.0-blue)](https://github.com/renatosocodato/ephemeris-nav/blob/main/LICENSE)

You tracked points over time: the tips of cell protrusions, cells, organelles. NAVIGATOR-Ephemeris (NAVIGATOR for short) turns those positions into one folder that holds every metric, comparison, figure and report, each number with its unit, its definition, and a statement of what your design can resolve.

An ephemeris is the table of the positions of a celestial body over time, from which its motion is understood. Here too: tracked positions in, the physics of motion out.

```
python3 -m pip install ephemeris-nav

ephemeris-nav example my_folder && cd my_folder                    # the files of the first tutorial
ephemeris-nav ingest long_table --meta examples/tutorial/metadata.yaml --out my_data examples/tutorial/marks.csv     # read and check
ephemeris-nav run my_data --out my_bundle                          # compute, draw, report
```

Python 3.11 or later is enough for every table and report; R draws the figures. [INSTALL.md](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/INSTALL.md) covers both, and the engines in R and Julia, which also install by themselves.

![Change of speed around an event, two groups of generated tracks, mean and 90% interval](https://raw.githubusercontent.com/renatosocodato/ephemeris-nav/main/examples/demo_bundle/figures/N12/N12_event_response.png)

*One of the 87 figures of the demonstration bundle: the change of speed around an event in two groups of generated tracks.*

**Start here:** the [first tutorial](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/tutorials/01_first_bundle.md), five minutes with the files above. To see a result first, open the [report of the demonstration bundle](https://github.com/renatosocodato/ephemeris-nav/blob/main/examples/demo_bundle/reports/master.md).

## What you give, and what you get

You give one table with a row per mark (or Excel workbooks, or MTrackJ or TrackMate files) and a short metadata file: the time between frames, the units, the groups. You get a *bundle*:

- **Measurements** of each track, cell and field: geometry, speed, pauses, persistence, direction, approach to a target, coordination. 228 of the 243 metrics of the [catalogue](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/METRIC_CATALOGUE.md) are computed from positions in the plane and 229 from [positions in space](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/THREE_DIMENSIONS.md); the others need data beyond positions.
- **Comparisons between groups**, with 90% intervals and effect sizes. Intervals describe the variation between tracks: tracks of one animal count as separate observations. The time before and after an event is never mixed.
- **Readings through models** of what could move the points, kept apart from the measurements and named as such.
- **Figures, workbooks and reports** made from the same tables.

## What is different

- **It says when a value cannot be trusted.** The software records your tracks again through a simulated instrument with your frame interval and marking error, and marks each value of a metric that marking error alone could have produced, or would change too much. The mark is a guide, not a proof.
- **It does not guess.** A misspelled label or a repeated frame stops the reader with the file and the row. A missing metric carries its reason.
- **It checks itself.** Three engines, in Python, R and Julia, are written from one specification and agree to 1e-9 on every value compared in the test and demonstration data. Agreement shows that the code is consistent; [VERIFICATION.md](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/VERIFICATION.md) says how the definitions were checked.

## Is it for you

It suits point tracks in two or three dimensions, in micrometres, with a constant frame interval, from tens to thousands of tracks, best with a reference to measure from, such as a cell body or a lesion. It was designed on the processes of microglia; nothing in the engine depends on that.

It does not find or link points in images. [Other tools](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/RELATED_SOFTWARE.md) may fit better.

It is tested on Linux, macOS and Windows. The data in `examples/` and `fixtures/` are generated; `evidence/data` holds two public data sets of real tracks, under their own licences. [VERIFICATION.md](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/VERIFICATION.md) says what has been checked and what has not.

## Documentation

[docs/README.md](https://github.com/renatosocodato/ephemeris-nav/blob/main/docs/README.md) lists everything by what you want to do: tutorials, commands, metrics, models, programming, architecture. Questions, faults and contributions: [CONTRIBUTING.md](https://github.com/renatosocodato/ephemeris-nav/blob/main/CONTRIBUTING.md).

| directory | content |
|---|---|
| `spec/` | the specification: metrics, tables, architecture, constants, sources |
| `python/`, `r/`, `julia/` | the engines; Python also holds the command line, R the figures, Julia the simulators |
| `examples/` | demonstration data, its bundle, and the files of the tutorials |
| `conformance/`, `fixtures/` | the tests |
| `reference/` | how well metrics and models recover a known truth |
| `tools/` | checks and generators of this repository |

## Licence, citation and related work

Conception, modelling and production: Renato Socodato, sole author.

Apache License 2.0 (`LICENSE`, `NOTICE`), copyright 2026 Renato Socodato. To cite the software, use `CITATION.cff`.

Six of the 243 metrics (planar speed, distance to a reference, its rate, its acceleration, its sign, and the approach rate) also appear in three small Mathematica notebooks received from Inês Mendes Pinto, which hold short analyses of tracked tips. The notebooks are not part of this repository, and the six definitions were written anew here. They are computationally and architecturally related to the paper *Profilin 1 controls a microglial cytoskeleton checkpoint to prevent senescence and premature synaptic decline*, Journal of Neuroinflammation 22, 264 (2025), [doi:10.1186/s12974-025-03588-z](https://doi.org/10.1186/s12974-025-03588-z). All the rest was conceived and built for NAVIGATOR-Ephemeris.
