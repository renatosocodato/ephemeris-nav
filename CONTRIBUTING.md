# Contributing

Reports of faults, questions and corrections are welcome, from people who use the software as much as from those who write code.

## Report a fault

Open an issue with:

- what you ran, and the whole message it printed;
- the output of `ephemeris-nav doctor`;
- the smallest input that shows it. Do not attach unpublished data: a few invented marks usually show the same fault.

If a number looks wrong, say which metric (its name, such as `n3.mean_speed`), what you expected, and why.

## Correct a definition

Every metric is defined by a card in `spec/metrics.yaml`, and the engines follow the card. If a formula, a condition or a citation is wrong, the card is the place to discuss it. Bring the source.

## Change the code

1. Open an issue first when the change alters a number or a name.
2. Set up as in [docs/INSTALL.md](docs/INSTALL.md); R and Julia are needed for the complete check.
3. Read [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md): the rules of the engine and how to add a metric.
4. Run the checks:

```
python3 tools/check_spec.py                                    # the specification: seconds
python3 conformance/run.py --only python --sets circle,cell    # one engine on a few data sets: a first look
python3 conformance/run.py                                     # everything: 10 to 15 minutes
```

5. When the change touches the command line, a function of [docs/API.md](docs/API.md) or a reference table, run `python3 tools/make_command_reference.py` and `python3 tools/make_docs.py`.

A change to the metric engine is made in Python, R and Julia. If you know only one of the three, say so in the issue: the port can be done together.

What a change is expected to hold:

- an expected value that was derived without the engines;
- no guess where the data are silent: the reader stops, or the value is missing with a reason;
- no test of equality on a computed number: use the numerical zero of the specification;
- no unpublished data; public data only with their source and licence.

## Licence of contributions

The software is under the Apache License 2.0. As its section 5 says, a contribution you submit is under the same terms unless you state otherwise.

Everyone who takes part follows the [code of conduct](CODE_OF_CONDUCT.md).
