# Verification

Why a number of this software can be believed, and how to check it yourself.

| question | answer | command |
|---|---|---|
| Is the code right? | three engines, written separately from one specification, agree at 1e-9 on every cell compared of the test and demonstration data; analytic data sets hold values derived by hand | `python3 conformance/run.py` |
| Is the input read faithfully? | files made to break each rule are stopped by that rule; data written to each format come back unchanged | `python3 conformance/input_contract.py`, `imagej_contract.py`, `mistakes_contract.py`, `faults_contract.py` |
| Are difficult data drawn? | names such as 009, accents, three cells per group, tips without references, two marks in a row: every figure is drawn | `python3 conformance/figures_contract.py` |
| Are the laws right? | each has a source and a verdict; the laws of 32 cards are tested against simulations or numerical solutions written without the engines | `python3 conformance/literature_contract.py` |
| Do the metrics recover a known truth? | bias and error over frame interval, marking error and track length, for data simulated from known parameters | [MODELS.md](MODELS.md) |
| Are the intervals honest? | coverage measured on simulated data, with and without a true difference | [MODELS.md](MODELS.md) |
| Do the documents say what the software does? | the tutorials run as a test; the command, function and model tables are written from the code and its results | `python3 conformance/tutorials_contract.py`, `python3 tools/make_docs.py --check` |

`python3 conformance/run.py` runs these tests, except the studies of recovery and coverage, whose results are stored in `reference/`. It takes 10 to 15 minutes and needs R and Julia. With Python alone, `python3 conformance/run.py --only python --sets circle,cell` gives a first look.

## The laws and their sources

35 of the 240 cards take a formula, a law or a constant from the literature. `spec/verification.yaml` gives each a verdict, the statement checked, its conditions and its citations, 82 works in all; four more cards have an entry for context.

| verdict | cards | meaning |
|---|---|---|
| confirmed | 18 | right as first written, with its conventions recorded |
| conditional | 11 | right under conditions that are written on the card |
| corrected | 10 | changed after the source was read |

`python3 tools/check_dois.py` resolves every DOI at Crossref and compares first author and year. `python3 tools/check_spec.py` stops when a card that takes a law from the literature has no entry.

Conditions that matter in practice:

- The bound on entropy production is zero when there is no net current, and it does not hold while the system is changing, as in the minutes after a lesion.
- The laws of records and of the arcsine hold for continuous jumps. For the number of records, their asymmetry and the largest excursion, the software also gives the p of a null made by flipping the signs of the increments, which holds on a pixel lattice too. The arcsine statistics are compared with the continuous law only, which is approximate there.
- The ratio of fluctuation to response needs a measured response to a known force. Passive tracks do not hold it, so the card is not computed.
- An event shorter than two frames cannot be seen in the tracks, whatever the metric.

Five primary papers were read as abstracts only (two on the Brownian ratchet, two on dynamic instability, one on the effective sample size). Their equations were taken from open papers or code that quote them, named in the entries, and tested by simulation. The radius of the tip in `spec/physics.yaml` is an assumption, and says so.

## What is not verified

- **Models on real data.** Metrics were compared with other programs on two public data sets ([evidence](../evidence/README.md)). No test shows that a model describes a cell.
- **The tutorials on Windows.** The complete check, the three engines and the figures run on Linux, macOS and Windows; the tutorials, which use a Unix shell, run on the first two.
- **TrackMate sessions of version 7 with links.** The reader follows the format; it was tested on files written to that format, not on one saved by the program.
- **Recovery for every metric.** Curves over designs exist for eight metrics of the simplest models and for the parameters of rungs 2 to 7. The other metrics carry the noise floor and the flag computed on the data at hand.
