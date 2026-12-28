# Installation

Tested on Linux, macOS (Apple silicon) and Windows, with Python 3.11 to 3.14 (`.github/workflows/tests.yml`). The commands below are for a Unix shell; on Windows, use PowerShell and activate the environment with `.venv\Scripts\Activate.ps1`.

| part | needs | what it gives |
|---|---|---|
| core | Python 3.11 or later (tested 3.14.7) and the packages that pip installs with it (`requirements.txt` has the versions tested) | reading, checking, every table, workbooks, Markdown reports |
| figures | R (tested 4.5), its packages, the font Arial; on macOS also XQuartz | figures as PDF, SVG and PNG |
| engine in R | R 4.1 or later and `jsonlite` (and `nanoparquet` for Parquet) | the tables computed in R |
| engine in Julia | Julia 1.10 or later (tested 1.10 and 1.13) | the tables computed in Julia |

Only the core is required.

## Core

```
python3 -m venv .venv && source .venv/bin/activate
python3 -m pip install ephemeris-nav
ephemeris-nav doctor
ephemeris-nav example my_folder && cd my_folder
```

A release candidate is installed only when asked for: `python3 -m pip install --pre ephemeris-nav`. The package and the command are called `ephemeris-nav`; in Python the module is `ephemeris_nav`. Activate the environment (`source .venv/bin/activate`) in every new terminal.

`ephemeris-nav doctor` prints the version, where the files of the software are, each part, whether it is ready, and the command that supplies what is missing. `ephemeris-nav example my_folder` writes the files of tutorials 1 and 2 and the metadata template into a folder of yours. Tutorials 3 to 6 also use the demonstration bundle and the engines in R and Julia, so follow them in a copy of the repository.

To upgrade, `python3 -m pip install --upgrade ephemeris-nav`; to remove it, `python3 -m pip uninstall ephemeris-nav`. The bundles you made stay.

## From the repository

For all tutorials, for the tests, and for changing the code:

```
git clone https://github.com/renatosocodato/ephemeris-nav.git && cd ephemeris-nav
python3 -m venv .venv && source .venv/bin/activate
python3 -m pip install -e .
```

With `-e` the software is used in place, so keep the directory where it is.

## Figures

In R:

```
install.packages(c("ggplot2", "patchwork", "scales", "svglite", "ragg", "systemfonts", "jsonlite", "yaml", "ggrepel", "farver", "nanoparquet"))
```

## The engines in R and Julia, by themselves

Each engine is also a package of its language. It reads canonical tables ([data contract](../spec/DATA_CONTRACT.md)) and needs no Python.

In R (4.1 or later):

```
install.packages("remotes")
remotes::install_github("renatosocodato/ephemeris-nav", subdir = "r/ephemerisnav")
```

In Julia (1.10 or later):

```
using Pkg
Pkg.add(url="https://github.com/renatosocodato/ephemeris-nav", subdir="julia/EphemerisNav")
```

[API.md](API.md) shows how to call them. Inside a copy of the repository, or in an installed Python package, they are used in place: R needs nothing more, and Julia needs its packages once,

```
julia --project=julia/EphemerisNav -e 'using Pkg; Pkg.instantiate()'
```

For an installed Python package, `ephemeris-nav doctor` prints the command with its path. The first start of Julia compiles and takes some minutes.

## Time, memory and space

Without figures, the data of tutorial 1 (4 subjects, 180 frames) take one to two minutes, about 310 MB of memory and 12 MB on disk. Most of the time goes into the noise floor, for which the data are recorded again forty times; `--no-twin` leaves it out. The figures add about a minute. Time grows with the number of marks.

## Is it right

In a copy of the repository:

```
python3 conformance/tutorials_contract.py     # every command of the tutorials; needs R and Julia
python3 conformance/run.py                    # the complete check, 10 to 15 minutes; needs R and Julia
```

## When something stops

| message | meaning |
|---|---|
| `ephemeris-nav: command not found` | the environment is not active, or the installation step was not run |
| `nothing was written: the metadata file lacks ...` | a required field is empty (tutorial 2) |
| `the source files do not meet the layout` | the faults follow, each with its file and row (tutorial 2) |
| `no figures: ...` | R, one of its packages or cairo is absent, as named; the bundle is complete without them |
| `... exists and holds what is not a bundle` | `--out` names a directory with files of yours; nothing was deleted, give another name |

A run that is interrupted leaves an incomplete directory; the same command replaces it. When only the figures failed, `ephemeris-nav finish my_bundle` draws them and writes the manifest. If the message does not help, [CONTRIBUTING.md](../CONTRIBUTING.md) says how to report it.
