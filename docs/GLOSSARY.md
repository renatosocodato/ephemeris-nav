# Glossary

Words that the documents, tables and reports use, in plain terms.

## The data

| word | meaning |
|---|---|
| mark | one position: one point in one frame |
| track | the marks of one point over time |
| tip | the tracked point whose motion is measured, such as the end of a cell protrusion |
| soma | the cell body |
| reference | a point that distances are measured from: the soma, or a target such as a lesion |
| range | the distance from a tip to a reference; a *range increment* is its change from one frame to the next |
| subject | an animal, or a dish |
| unit | in the data, a cell; in a column named `unit`, the unit of measurement |
| event | something that happened at a known frame, such as a lesion |
| epoch | a part of the recording: `baseline` before the event, `post` after it, `all` when there is no event |
| step | the move between two consecutive frames that both hold a mark |
| lattice | the grid that coordinates sit on when marks were placed on pixels |

## The bundle

| word | meaning |
|---|---|
| bundle | the folder that `ephemeris-nav run` writes |
| level | a family of metrics, from N0 (quality of the marks) to N21; the [catalogue](METRIC_CATALOGUE.md) lists them. A level that needs something your data lack has no report |
| card | the written definition of one metric: formula, unit, conditions, sources |
| primitives | the steps, from which every metric is computed |
| metrology | what the data say about the measurement itself: marking error, gaps, lattice |
| field metric | a metric of the whole field of view, not of one track or cell |
| warehouse | a local directory that keeps several bundles and reads across them |
| Parquet | a compact file format for tables, read by Python, R and Julia; NAVIGATOR writes it from Python and R |
| `in_silico`, `re_estimated` | made by simulation; computed again from published values |

## Numbers

| word | meaning |
|---|---|
| 90% interval | the values that agree with the data. For groups it comes from resampling the tracks (*bootstrap*) |
| Hedges g | a difference divided by the spread of the tracks, corrected for small samples |
| permutation p | how often a difference this large appears when the group labels are shuffled; `p_floor` is the smallest value possible with your number of tracks |
| marking error, σ | how far repeated marks of the same still point scatter, along x or y |
| noise floor | the value a metric takes when nothing moves and only the marking error remains |
| recoverable | whether a value stands clear of its noise floor, survives another draw of the error and does not drift under it; a ratio built on the path length needs that length to be recoverable too |
| mean squared displacement | how far a point gets, on average and squared, after a given time |
| anomalous exponent | how that distance grows: 1 for a random walk, 2 for straight motion, below 1 when held back |
| velocity autocorrelation | whether a point keeps its direction and speed from one step to the next: 1 fully, 0 not at all, negative when it turns back |
| radius of gyration | how widely a track spreads around its centre |

## Models

| word | meaning |
|---|---|
| rung | one of the seven models of the software, from simple walks (1) to filaments (7) |
| instrument twin | a simulated microscope and annotator: it records known positions again with the frame interval, error and gaps of your data |
| prior | the values a parameter may have before the data are seen |
| posterior | the values it may have after; `at_prior_edge` warns that it ran into the limit allowed |
| simulation-based inference (`sbi`) | finding the parameters whose simulated data look like yours |
| coverage | how often a 90% interval holds the truth when the truth is known; it should be 90% |
| tether, stiffness | a pull back to the soma that grows with distance, like a spring, and its strength |
| drift, diffusion | the directed and the random part of a motion |
| effective potential | the landscape of hills and valleys in which a random walker would move like these tips |
| growth and shrinkage limits | what stops a protrusion from growing: how fast filaments assemble (*polymerisation*), how fast material arrives (*supply*), or a force that resists (*load*) |
| catastrophe, rescue | words borrowed from microtubules: here, a protrusion switching from growth to shrinkage, and back |
| half-saturation | the amount at which a process runs at half its full speed |
| emulator | a fast approximation of a slow simulator |
| stall, buckling | the force at which filaments stop growing; the length at which they bend under it |
