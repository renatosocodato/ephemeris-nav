# Making a release

For the maintainer. Nothing is published by a push or by a tag: the workflow `release` is started by hand, and it alone publishes.

## Once

On [pypi.org](https://pypi.org/manage/account/publishing/) and on [test.pypi.org](https://test.pypi.org/manage/account/publishing/), with two-factor login, add a *pending publisher* for GitHub:

| field | value |
|---|---|
| PyPI project name | `ephemeris-nav` |
| owner | `renatosocodato` |
| repository name | `ephemeris-nav` |
| workflow name | `release.yml` |
| environment name | `pypi` (`testpypi` on the test index) |

In the settings of the repository, under *Environments*, create `testpypi` and `pypi`, and make yourself a required reviewer of `pypi`: each publication then waits for a click. No password or token is stored anywhere.

## Each time

1. `python3 tools/set_version.py 0.2.0` writes the version everywhere; `python3 tools/check_spec.py` confirms it. Describe the release in `CHANGELOG.md`.
2. Run the complete check (`python3 conformance/run.py`), push, and start the workflow `tests` on all systems.
3. Start the workflow `release` with `check`: the files are built and used, and nothing is published.
4. Start it with `testpypi`: the files go to the test index and are installed from there on Linux, macOS and Windows. A version can be sent to an index only once, so a trial uses a candidate, such as 0.2.0rc1.
5. Tag the commit (`git tag -a v0.2.0 -m "0.2.0"`, `git push origin v0.2.0`), then start `release` from that tag with `pypi`.
6. Write the release on GitHub from the tag. When the repository is connected to Zenodo, this also archives the version and gives it a DOI, which goes into `CITATION.cff`.

A published version cannot be replaced. If it has a fault, *yank* it on PyPI, which hides it from new installations, and release the next one.
