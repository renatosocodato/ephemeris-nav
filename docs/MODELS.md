# Models, and what a design can resolve

Words such as *rung*, *tether* or *posterior* are explained in the [glossary](GLOSSARY.md).

Which models the software holds, what they are for, and how well their parameters come back when the truth is known. Everything on this page was measured on simulated data; the tables are written by `tools/make_docs.py` from the files in `reference/`.

Three ideas run through it.

- **A model reading is conditional.** It is true only if the model is. The model layers write in `tables/models/`; the group table of each names its model in `causal_use`.
- **An instrument sits between the cell and the numbers.** The *instrument twin* takes simulated positions and records them as a microscope and an annotator would: one frame in so many, a random error on every mark, a pixel lattice, missing marks. Models are compared with data after the twin, never before.
- **Resolution comes before conclusion.** A parameter that does not come back from simulated data of your size will not come back from yours.

σ below is the marking error, the standard deviation of a mark along each axis.

## The seven rungs

| rung | model | question |
|---|---|---|
| 1 | kinematic walks: persistent, run and pause, tethered, biased | what do the metrics read when the truth is known |
| 2 | a tip tied to its soma and pulled by a target | which drift and diffusion act at each distance |
| 3 | growth and shrinkage of a protrusion, limited by polymerisation, by supply or by load | what limits the length |
| 4 | a tip that senses a diffusing cue and adapts | how fast it responds, and whether it stops by itself |
| 5 | tips of one cell that grow from one polymer pool | do they compete |
| 6 | cells of a tissue whose tips avoid each other | do territories tile |
| 7 | filaments under the membrane, born and capped at random | which filament rates give the observed motion |

Simulators are in `julia/EphemerisNav`. Parameters, priors and discriminators are in `spec/architecture.yaml` and `python/ephemeris_nav/sbi.py`.

## Can one metric be trusted at my design

Relative bias of eight metrics whose truth is known, at one frame a minute and 60 frames. Bias is relative to the size of the truth: −103% on a negative correlation means about twice as negative. All designs (0.5 to 4 min between frames, tracks of 15 to 60 frames) are in `reference/recovery/recovery_curves.csv`.

<!-- table: recovery -->
| metric | model | σ 0 µm | σ 0.05 µm | σ 0.1 µm | σ 0.2 µm | σ 0.4 µm |
|---|---|---|---|---|---|---|
| Mean squared displacement, lag 1 | persistent walk | +1% | +2% | +6% | +20% | +77% |
| Anomalous exponent | persistent walk | 0% | −1% | −2% | −7% | −22% |
| Velocity autocorrelation, lag 1 | persistent walk | 0% | −2% | −8% | −27% | −73% |
| Mean speed | persistent walk | 0% | +1% | +3% | +9% | +33% |
| Pause fraction | run and pause | −5% | −100% | −100% | −100% | −100% |
| Lag-1 autocorrelation of range increments | tethered tip | +1% | −1% | −10% | −37% | −103% |
| Radius of gyration | tethered tip | −7% | −7% | −7% | −5% | +1% |
| Approach rate | biased walk | −6% | −6% | −6% | −6% | −6% |
<!-- end -->

What to take from it:

- **Marking error inflates speed and displacement, and adds a negative correlation between consecutive steps**, which hides persistence and exaggerates reversals. Two independent errors on consecutive marks look like a movement and its reversal.
- **A pause cannot be read as an exact zero.** Any continuous error of the marks turns a tip that stands still into one that moves a little in every frame. Only marks set on a pixel grid coarser than their error can repeat a position exactly, and make a pause visible; the study has no such design, so take this as an argument, not a measurement.
- **Unbiased is not precise.** The approach rate is right on average, but one track of an hour misses it by two thirds of its value. Read it in groups.

## Can two groups look different when they are not

Two groups drawn from the same model, 36 tracks each: how often the 90% interval of the difference holds zero. It should be 90%. The error is σ 0.05 µm, doubled to 0.10 µm in one group. The pause fraction is left out: any error makes it zero in every track.

<!-- table: falsepos -->
| metric | same marking error | error doubled in one group |
|---|---|---|
| Velocity autocorrelation, lag 1 | 92% | 9% |
| Anomalous exponent | 90% | 64% |
| Mean speed | 92% | 81% |
| Mean squared displacement, lag 1 | 92% | 81% |
| Radius of gyration | 88% | 85% |
| Lag-1 autocorrelation of range increments | 88% | 88% |
| Approach rate | 88% | 92% |
<!-- end -->

If one group was imaged or marked with twice the error of the other, the velocity autocorrelation differs in nearly every experiment although the cells move alike, and more tracks make it worse. When a condition coincides with a session, a microscope or an annotator, measure the marking error of each. In groups of 8 tracks, the intervals are somewhat narrow even with equal errors: they hold zero in 78% to 90% of cases.

## Do posteriors mean what they say

The stiffness and the diffusion of a tethered tip, inferred with an exact likelihood in 300 simulated data sets per row:

<!-- table: sbc -->
| simulated data | truth inside the 90% interval, stiffness | diffusion |
|---|---|---|
| 5 tracks of 60 frames, no marking error | 94% | 91% |
| the same, σ 0.2 µm, included in the inference | 90% | 92% |
| the same, σ 0.2 µm, ignored by the inference | 62% | 23% |
| 1 track of 15 frames, σ 0.2 µm, included | 90% | 91% |
<!-- end -->

An inference that ignores the marking error is as sure of itself as one that includes it, and wrong. The width of a posterior does not show whether the model of the instrument is right.

## Which model parameters come back

Rungs 2 to 7 are fitted by approximate Bayesian computation with regression adjustment ([Beaumont 2002](https://doi.org/10.1093/genetics/162.4.2025), [Fearnhead and Prangle 2012](https://doi.org/10.1111/j.1467-9868.2011.01010.x)): 1000 simulated data sets per design, one frame a minute, and 120 more held out for calibration. *Coverage* is the share of truths inside the 90% interval. *Learned* is the share of the prior variance that the data remove: 0 means the posterior is the prior, 1 that the value is known.

<!-- table: sbi -->
| rung | parameter | coverage, σ 0 | coverage, σ 0.3 µm | learned, σ 0 | learned, σ 0.3 µm |
|---|---|---|---|---|---|
| 2 | stiffness of the tether | 77% | 84% | 0.94 | 0.92 |
| 2 | diffusion | 87% | 88% | 0.98 | 0.97 |
| 2 | pull of the target | 89% | 86% | 0.54 | 0.55 |
| 2 | reach of the pull | 90% | 88% | 0.70 | 0.69 |
| 3 | growth speed | 85% | 82% | 0.96 | 0.93 |
| 3 | shrinkage speed | 81% | 88% | 0.93 | 0.85 |
| 3 | catastrophe rate | 87% | 90% | 0.97 | 0.89 |
| 3 | rescue rate | 89% | 92% | 0.76 | 0.62 |
| 4 | activation time | 90% | 92% | 0.36 | 0.35 |
| 4 | inhibition time | 91% | 89% | 0.80 | 0.79 |
| 4 | gain | 86% | 83% | 0.68 | 0.71 |
| 5 | growth speed | 88% | 95% | 0.95 | 0.91 |
| 5 | half-saturation | 88% | 88% | 0.35 | 0.26 |
| 5 | size of the pool | 85% | 86% | 0.86 | 0.78 |
| 6 | stiffness of the tether | 88% | 91% | 0.96 | 0.96 |
| 6 | diffusion | 86% | 82% | 0.99 | 0.98 |
| 6 | strength of the avoidance | 92% | 93% | 0.88 | 0.88 |
| 7 | nucleation rate | 92% | 90% | 0.65 | 0.56 |
| 7 | capping rate | 88% | 90% | 0.78 | 0.71 |
| 7 | load | 93% | 93% | 0.87 | 0.79 |
<!-- end -->

Parameters learned to less than about a half, such as the activation time of rung 4 and the half-saturation of rung 5, come back in favourable conditions only: a strong response for the first, a small pool for the second (`tables/quality/sbi_resolution.csv` of a bundle).

In a bundle, look at `at_prior_edge` first. A posterior at the edge of its prior says that the model does not fit these data, not that the parameter has that value. In the demonstration data, which none of these models generated, many are.

## How many tracks, for which question

**Rung 3: what limits the length.** Share of simulated data sets in which the evidence names the right limit:

<!-- table: rung3 -->
| limit | protrusions | 1 min, σ 0 µm | 1 min, σ 0.1 µm | 1 min, σ 0.2 µm | 2 min, σ 0 µm | 2 min, σ 0.2 µm |
|---|---|---|---|---|---|---|
| polymerisation | 10 | 99% | 99% | 99% | 98% | 98% |
| polymerisation | 40 | 100% | 100% | 100% | 99% | 98% |
| supply | 10 | 99% | 98% | 100% | 99% | 99% |
| supply | 40 | 100% | 100% | 100% | 100% | 100% |
| load | 10 | 96% | 89% | 38% | 45% | 32% |
| load | 40 | 100% | 98% | 11% | 8% | 3% |
<!-- end -->

At two minutes a frame, or with σ of 0.2 µm, a load limit is mistaken for a supply limit, and more often with more protrusions: 40 of them name it correctly in 3% to 11% of data sets. When more data make the wrong answer more certain, the fault is in the instrument, not in the number of tracks.

**Rung 5: do the tips of a cell compete.** Share of data sets in which the coupling between tips is called, from the worst to the best design (1 or 2 min between frames, σ from 0 to 0.3 µm):

<!-- table: rung5 -->
| cells | one shared pool | independent tips (false calls) |
|---|---|---|
| 10 | 73% to 99% | 2% to 12% |
| 20 | 91% to 100% | 4% to 5% |
| 50 | 100% | 2% to 11% |
<!-- end -->

**Rung 6: do territories tile.** Share of data sets in which tiling cells are told from independent ones, from the worst to the best of the same designs:

<!-- table: rung6 -->
| cells | tiling cells called | false calls |
|---|---|---|
| 16 | 50% to 70% | 3% to 7% |
| 32 | 77% to 81% | 2% to 5% |
| 64 | 95% to 99% | 2% to 9% |
<!-- end -->

**Rung 4: how fast the cue spreads.** The diffusivity of the cue read from response times is an effective value: 2.6 to 2.9 times the true one when the tip adapts, 1.3 to 1.4 times when it does not, because a sensitive tip responds before the peak arrives. The adaptation index, one minus the late approach rate over the peak rate, tells the two kinds of tip apart, about 0.8 against 0.1.

**Rung 7: the filaments.** A frame sees a phase of growth or shrinkage only when it lasts. The growth velocity read from tracks is right in the median. The shrinkage velocity comes out at 21% to 34% of the truth, and the rates of catastrophe (growth turning into shrinkage) and rescue (the reverse) at 24% to 65%, medians over designs. The emulator, a fast approximation of the simulator, corrects for it. Its calibrated 90% intervals hold the truth in 91% (nucleation), 92% (capping) and 85% (load) of held-out data sets. An interval that only resamples the tracks holds it in fewer than half.

## Physical checks

Eight statements tie the levels together. Each is computed, for the groups and epochs where it is defined, in `tables/models/invariants.csv`, with both sides, a margin, and a status: `holds`, `violated`, `outside_validity` or `not_computable`.

| check | statement |
|---|---|
| energy covers dissipation | the energy of polymerisation is at least what the directed motion dissipates |
| information within cost | the directional information in the motion stays within what that energy can pay for |
| polymer conservation | the polymer in the tips of a cell stays within the fitted pool |
| activity consistency | the asymmetry of the steps in time agrees with the fitted passive tether |
| geometry consistency | distances to two references obey the triangle inequality |
| sensing within physics | the direction is not read better than diffusion of the cue allows (needs a declared cue) |
| load within mechanics | the load stays below stall, and the length below buckling |
| control matches response | the fitted response model reproduces the measured one |

The constants are in `spec/physics.yaml`, each with its range and source. A data set can declare its own under `acquisition.physics`.

A violation says that a model reading and the measurements do not fit together. It does not say which of the two is wrong.

## Computing the reference tables again

They are computed once and shipped, because some take hours. After a change to an engine or a simulator, the commands under *Reference tables* in [COMMANDS.md](COMMANDS.md) write them again; Julia is needed. With `--space` they simulate positions with z and write under `reference/space`.
