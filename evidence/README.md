# Evidence on real tracks

Two public data sets, three other programs, one command:

```
python3 evidence/run.py            # about three minutes; needs R with ggplot2, patchwork, yaml and celltrackR
```

`--celltrackr <directory>` names the place of the R package when it is not in the usual library; `--no-figures` writes the tables only. The
tables and figures below are in `evidence/results/`.

## The data

| | cells in an electric field | tips of filopodia |
|---|---|---|
| article | Arocena, Rajnicek and Collinson 2017, [10.1098/rsos.170625](https://doi.org/10.1098/rsos.170625) | Gómez-de-Mariscal and co-workers 2024, [10.1371/journal.pbio.3002740](https://doi.org/10.1371/journal.pbio.3002740) |
| data | [10.5061/dryad.53512](https://doi.org/10.5061/dryad.53512), CC0 1.0 | [zenodo.org/records/11285514](https://zenodo.org/records/11285514), CC BY 4.0 |
| what | 1,372 neural progenitor cells, wild type and Pax6 deficient, marked every 5 min | 2,240 of the 57,487 tracks of MYO10 spots: up to 20 of each of 112 movies, among those with 10 spots or more |
| changes made | one table instead of blocks of columns | the sample, chosen by the hash of the track identifiers; columns renamed |

`evidence/build_data.py` makes `evidence/data` from the files of the archives, whose checksums it verifies.

Read from the files, and used here:

- **Length unit.** The table of the cells names no unit. Its steps are multiples of 0.62 and its field is 430 wide, which fits micrometres and
  pixels of 0.62 um; it is read so. Directedness does not depend on it.
- **A date.** One title says 25-3-10; the authors' summary has that value under 25-2-10, which is used.
- **Four experiments** of the authors' summary have no tracks in the deposit, so 20 of 24 can be computed again.
- **Frame interval.** The record of the filopodia says 5 s. The times in the tables give each movie its own interval, 5.0 to 8.6 s; those are used.
- **One movie** (`M048`) carries, in the published table, the TrackMate columns of other tracks: its counts of spots are not those of its positions.
  It is left out of the comparison with the published values, and kept in the one with celltrackR.

## 1. The same tracks give the same values

`agreement.csv`, `Fig_agreement`. On tracks without a missing frame, path length, net displacement, speeds, straightness, tortuosity, hull area, anisotropy and
mean squared step are the same as in celltrackR, TrackMate and CellTracksColab on every track (relative difference below 1e-7).

Where values differ, the definition differs. With the other program's definition applied to the same marks, every value agrees but one:

| | here | there |
|---|---|---|
| a missing frame | no step is made across it, and ratios that need the whole path are not given | the two marks around it are joined by a straight step |
| farthest distance | between any two positions | from the first position |
| spread of speed | divided by n - 1 | divided by n (CellTracksColab) |
| turn next to a step of length zero | not defined, left out | counted by TrackMate; the one difference left, in 96 of 2,220 tracks |

40% of the sampled filopodia miss a frame, and their path is then a median 10% shorter here than where the gap is bridged.

## 2. A published result, and what is added to it

`published_directedness.csv`, `group_means.csv`, `contrasts.csv`, `Fig_published`. The directedness of the article is found again in all 20 experiments, to the four decimals of
the authors' table. The field enters as a reference point one metre away on the cathode side, so that every metric relative to a point becomes one relative to a direction.

Differences between groups below are means over cells, with 90% bootstrap intervals over cells.

- On the flat surface the field raises the directedness of wild-type cells by 0.65 (0.57 to 0.73), and their mean speed by 0.03 um/min (-0.01 to 0.07).
- Speed alone hides two opposite changes: steps toward the cathode become faster (0.32 to 0.46 um/min) and steps away from it slower (0.29 to 0.10 um/min).
- In Pax6-deficient cells the same two changes are smaller, and the mean speed falls by 0.05 um/min (0.02 to 0.07).

The two genotypes were recorded on different days, and for different times; a difference between genotypes carries both.

## 3. A known truth

`truth_speed.csv`, `truth_summary.csv`, `truth_tracks.csv`, `Fig_truth`. 150 persistent random walks at the design of the article (a mark every 5 min for 3 h, pixels of 0.62 um),
marked with an error of 0 to 4 um per axis.

- With an error of 1 um the median speed is 0.44 um/min where the truth is 0.23, here and in celltrackR alike: the error enters through the marks, not through the program. The noise floor shows it, 0.36 um/min.
- **The flag `recoverable` keeps the values near the truth.** A value is recoverable when it stands clear of its noise floor and, under one more dose of the same
  error, neither scatters nor drifts; a value built on the length of the steps needs in addition the path length of its track to be recoverable. Over the ten metrics of the table, 94% of the
  values accepted at 1 um lie within half a standard deviation of the truth. For mean speed 4 of 150 values are accepted at 1 um and none from 2 um on.
- **What the condition on drift does.** It was added after this comparison. Without it, and without the next one, the flag accepted 57% of the values at 1 um, 71% of them near the truth; with
  it, 35% and 86%.
- **What the condition on the path does.** Straightness passed the first three conditions when it should not: at 1 um 78 of 150 values, 40% of them near the truth. The error lengthens the path,
  and one more dose changes the ratio little where the first has done most of the harm. With the condition 4 are accepted, all near the truth, and over the ten metrics 30% of the values, 94% of
  them near. It was chosen on other simulated tracks of three kinds (persistent, pausing, tethered), then applied here. It covers the 13 metrics whose definition divides or multiplies by the
  length of the steps (`BUILT_ON_PATH` in `noise.py`).
- **What stays fragile.** In those other tracks the metrics of turning (mean cosine of the turns, sinuosity, fractal dimension) still pass with values far from the truth, about half of them or more.
  Read them with the size of the marking error in mind, not with the flag alone.

The tables keep every version of the flag (`without_drift_condition`, `without_path_condition`). The thresholds are the one already used for scatter, a quarter of the standard deviation
between tracks, and were not tuned.

## Three engines on these data

`python3 conformance/run.py --also <data set>` compares Python, R and Julia on any data set. On the cells of the electric field 14.7 million cells of the tables were compared.
Differences above 1e-9 remain in six families of quantities (`n6.orthokinesis_index`, `n7.force_law.coefficient`, `n15.adjusted_drift_test`, `n15.increment_autocorrelation`,
`n15.maximum_excursion`, `n20.peclet_number`) and in their summaries, by at most about 2 parts in a million: they are ill-conditioned when the reference is a million length units away, as it is here.
For the same reason the noise floor of the orthokinesis index is 0 in one language and undefined in another for 213 values; the flag `recoverable` is the same in all.
