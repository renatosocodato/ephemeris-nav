# ephemerisnav

The metric engine of [NAVIGATOR-Ephemeris](https://github.com/renatosocodato/ephemeris-nav) in R (4.1 or later).

```r
remotes::install_github("renatosocodato/ephemeris-nav", subdir = "r/ephemerisnav")

library(ephemerisnav)
example <- system.file("extdata", "fixtures", "groups", package = "ephemerisnav")
res <- nav_run(example)          # a list of tables; give a second argument to write them as CSV
res$contrasts
```

A data set is a directory of canonical tables; the command `ephemeris-nav ingest` of the Python package writes one from long tables, workbooks and ImageJ files, and `ephemeris-nav validate` lists every fault in it. `nav_read` stops on the faults that would give a wrong number. Names and identifiers are kept as text, so 009 stays 009.
