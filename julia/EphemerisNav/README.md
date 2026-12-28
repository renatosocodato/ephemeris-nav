# EphemerisNav

The metric engine, the simulators and the instrument twin of [NAVIGATOR-Ephemeris](https://github.com/renatosocodato/ephemeris-nav) in Julia (1.10 or later).

```julia
using Pkg; Pkg.add(url="https://github.com/renatosocodato/ephemeris-nav", subdir="julia/EphemerisNav")

using EphemerisNav
example = joinpath(pkgdir(EphemerisNav), "data", "fixtures", "groups")
run_dataset(example, "tables")                  # every table as CSV; noise=20 adds the noise floor of every value
compute(read_dataset(example)).contrasts        # or in memory
```

A data set is a directory of canonical tables; the command `ephemeris-nav ingest` of the Python package writes one from long tables, workbooks and ImageJ files, and `ephemeris-nav validate` lists every fault in it. `read_dataset` stops on the faults that would give a wrong number. Names and identifiers are kept as text, so 009 stays 009. `Pkg.test("EphemerisNav")` compares the engine with values derived without it.
