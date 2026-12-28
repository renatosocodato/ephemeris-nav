# Architecture

How the software is built, for those who want to change it, check it or build on it. To use it, start with the [tutorials](README.md). The same content as data, which the tools check, is `spec/architecture.yaml`.

## One contract, one engine

Measured positions and simulated positions are stored in the same tables, the *canonical tables* ([data contract](../spec/DATA_CONTRACT.md)). One metric engine therefore measures both. A model can be compared with data because both pass through the same instrument and the same definitions.

```
 source files ─► readers ─► CANONICAL TABLES ─► metric engine ─► inference ─► bundle ─► figures, report, warehouse
                                 ▲                    │              │
                                 │                    ▼              ▼
                          instrument twin ◄───── simulators ◄── model parameters
```

| component | what it does | where |
|---|---|---|
| readers | turn tables, workbooks and ImageJ track files into canonical tables, or stop with a list of faults | `python/ephemeris_nav/ingest.py`, `imagej.py` |
| metric engine | turns positions into steps, and steps into metrics | `core.py`, `cards.py` and their ports |
| inference | summaries, contrasts, 90% intervals, and the readings that depend on a model | `core.py`, `landscape.py` to `systems.py` and their ports |
| simulators | the seven models of `spec/architecture.yaml`, called rungs | `julia/EphemerisNav` |
| instrument twin | what a microscope and an annotator would record of a set of positions | `twin.py` and its ports |
| simulation-based inference | posteriors of the parameters of rungs 2 to 7 | `sbi.py` |
| invariants | eight checks that tie the levels together by physics | `invariants.py` and its ports |
| bundle | assembles tables, dictionary, workbooks, reports, figures and manifest | `bundle.py`, `r/figures/` |
| warehouse | keeps bundles and reads across them | `warehouse.py` |

## Levels and cards

Every metric has a *card* in `spec/metrics.yaml`: its question, formula, unit, sign, reference, the number of steps it needs, what it means when it is missing, and its source when it takes a law from the literature. The 240 cards are grouped in 22 levels, N0 to N21 ([catalogue](METRIC_CATALOGUE.md)):

| family | levels | question |
|---|---|---|
| measure | N0, N1 | how good are the marks, and what is a step |
| describe | N2 to N6, N9, N10, N16, N21 | how do the points move, alone, together and towards a reference |
| test | N13, N15, N20 | do groups differ, and does a track differ from chance |
| infer | N7, N8, N11, N12, N17, N18, N19 | which forces, biochemistry, information or control could produce it |
| validate | N14 | could this design have seen it |

Positions become quantities in one place only, the step (level N1). Every other level reads steps, which keeps small the part where three languages must agree exactly.

## Rules of the engine

- **The track is the unit of inference** for track metrics, the unit (a cell) for metrics of a cell, the subject for metrics of a field. Every table names it.
- **Epochs are never pooled.** An event, such as a lesion, splits each track; both parts keep the same `track_id`.
- **Gaps are never closed.** A step exists only between two consecutive frames that both hold a mark.
- **Range rates are positive away from the reference.** An approach rate is positive towards it.
- **A contrast is the second group minus the first**, in the order of the subjects table or as declared.
- **Intervals are 90%**: by bootstrap over the units of inference for metrics and contrasts, from the posterior for model parameters, and calibrated on held-out simulations for rung 7. A p-value comes with `p_floor`, the smallest value the design can give, and decides nothing by itself.
- **A missing value is never a zero.** In the tables of metrics it carries its reason; elsewhere it is empty.
- **Lengths are in µm and times in minutes.** Grids, bins, windows and priors are stated in them, so other units are stopped.

## Three languages, one result

The metric engine, the inference, the twin and the invariants are written in Python, R and Julia from the specification. `conformance/run.py` runs the three on the same data and compares every cell at 1e-9. What each language has:

| | Python | R | Julia |
|---|---|---|---|
| metrics, summaries, contrasts and intervals | yes | yes | yes |
| readings through models (levels N7 to N19) | yes | yes | yes |
| instrument twin, noise floor, flag `recoverable` | yes | yes | yes |
| the eight invariants | yes | yes | yes |
| reads the canonical tables (CSV) and stops on what would give a wrong number | yes | yes | yes |
| validation with the full list of faults, rows and warnings | `ephemeris-nav validate` | | |
| readers of long tables, workbooks and ImageJ files; export to ImageJ | yes | | |
| tables as Parquet | yes | with `nanoparquet` | |
| bundle: workbooks, reports, dictionary, manifest; warehouse | yes | | |
| figures | | yes | |
| simulators of the seven models | | | yes |
| simulation-based inference | yes | | the check of the exact tether posterior |

So a laboratory that works in R or Julia needs Python once, to turn its files into canonical tables and check them; from there on each engine stands by itself.

Agreement to that tolerance needs conventions, all in the specification:

- **Numerical zero.** Two languages can compute the same distance with a difference in the last bit. Tests of sign and equality on range rates and other computed quantities use 1e-9 in data units (1e-18 for second moments); a pause, by definition, is a step of exactly zero length; a turn of exactly half a circle is +π.
- **Bin edges.** In the distributions, a value within that zero of an edge belongs to the upper bin. Grid cells have a side that is a power of two, so that the division is exact.
- **Random numbers.** The engine carries its own generator, MRG32k3a of L'Ecuyer, so that resamples, permutations and marking errors are the same in every language. Values are sorted before they are resampled.
- **Fits** run a fixed number of passes from fixed starting values.

## Changing or adding a metric

1. Write or change the card in `spec/metrics.yaml`; run `python3 tools/check_spec.py`, which also rewrites the catalogue.
2. Add an expected value, derived without the engines, to a data set in `fixtures/analytic/`.
3. Implement it in the three languages.
4. Run `python3 conformance/run.py`.

A definition that comes from a paper also needs an entry in `spec/verification.yaml` ([verification](VERIFICATION.md)). [CONTRIBUTING.md](../CONTRIBUTING.md) holds the rest.
