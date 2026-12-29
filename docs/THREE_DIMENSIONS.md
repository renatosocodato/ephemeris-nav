# Positions in space

The software reads marks with two coordinates or with three. With three, every length, angle and shape is that of space; nothing is projected behind your back. One field of the metadata file decides:

```yaml
acquisition:
  n_dim: 3                       # x, y and z on every mark
  z_orientation: into_sample     # or out_of_sample: where z grows
  localization_error: 0.10       # per axis in the plane
  localization_error_z: 0.25     # along z, usually larger
```

## Which of the two is yours

| your data | write |
|---|---|
| one image per frame, marks with x and y | `n_dim: 2` |
| a projection of a stack at every frame, marks with x and y | `n_dim: 2`, and note the projection |
| a stack at every frame, marks with x, y and z | `n_dim: 3` |
| marks with z, but you want the metrics of the projection | `n_dim: 2` and `z: project` |

A source that holds z is never flattened in silence: with `n_dim: 2` and without `z: project` the reader stops and says so. A mark with x and y but no z stops the run with `n_dim: 3` (E04): positions are never filled.

## What to write for z

- **z is a length**, in the unit of x and y. Where a file gives the number of the slice, declare `slice_spacing`, the distance between two slices; MTrackJ always needs it. An optical section is thicker than a pixel, and a metric computed with z in slices is wrong without any sign of it.
- **The refractive index matters.** The distance that the stage or the objective moves is not the depth reached in the sample when the immersion medium and the sample differ in index. Correct z before reading, and note the factor.
- **The marking error along z** is asked for separately, because it is usually several times that of the plane. When it is not declared, it is estimated from a reference marked anew in every frame that moves along z; when no reference tells it, the error of the plane stands in and W13 warns that it is probably too small.
- **`z_orientation`** gives the signs of handedness and of tip depth. In most images y grows downward; with z into the sample the axes are then right-handed. With `axis_orientation: y_up` they are left-handed, and the signs are turned. Without `z_orientation`, W12 warns and right-handed axes are assumed.
- **All axes at one time.** The slices of a stack are recorded one after the other. A tip that moves during the stack is seen at a time that depends on its depth; the software gives every mark of a frame the time of the frame.

## What changes in the metrics

The catalogue has 243 cards. In the plane 228 are computed; in space 229 are. Most keep their definition, because they use only distances, inner products and times. `spec/three_dimensions.yaml` lists every one that does not; the ones met most often are:

| metric | in the plane | in space |
|---|---|---|
| planar speed | length of the step in x, y | length of the step in x, y, z; the column keeps its name |
| turning angle | from −π to π, with a sign | from 0 to π, without a sign |
| heading | one angle | azimuth, and an `elevation` beside it |
| hull | area and perimeter | surface (`convex_hull_area`) and volume (`convex_hull_volume`) |
| explored area rate | area | `explored_volume_rate` |
| handedness | turning left or right in the image | true chirality, the same from every point of view |
| diffusion coefficient | MSD = 4 *K* *t*^α | MSD = 6 *K* *t*^α |
| tip depth | not available | mean z and its rate, positive into the sample |

Two consequences to keep in mind when you read the numbers:

- **A right angle is the common angle in space.** Of all directions in space few point along a given axis and many lie across it, so an angle drawn by chance is near 90° far more often than near 0° or 180°. The figures of turning and bearing angles draw this chance curve dashed. Compare with it, not with a flat line.
- **Values in the plane and in space are not on one scale.** A projection shortens every step: for a step in a random direction the projected length is on average π/4 of the true one. Never put a data set with z and one without z in the same contrast; to compare them, read the first again with `z: project`.

Metrics that count cells of a lattice (territory coverage and overlap, revisit rate, search efficiency) use cubes aligned with the axes. Their values change a little when the sample is turned.

## What a design resolves in space

The studies of [MODELS.md](MODELS.md) were repeated with z, on simulated data with the same designs and the same marking error on each axis:

<!-- table: space_designs -->
| question | in the plane | in space |
|---|---|---|
| bias of mean speed, σ 0.1 µm | +3% | +4% |
| bias of mean squared displacement, lag 1, σ 0.1 µm | +6% | +8% |
| 90% interval holds the truth, stiffness and diffusion of the tether, marking error known | 90% to 92% | 90% to 92% |
| one of two equal groups marked with twice the error: 90% interval of their difference holds zero, 36 tracks a group | 9% to 100% | 0% to 100% |
| rung 3: supply named as the limit, 40 protrusions, 1 min, σ 0.1 µm | 100% | 100% |
| rung 3: load named as the limit, 40 protrusions, 1 min, σ 0.1 µm | 98% | 100% |
| rung 4: diffusivity of the cue read over the true one, tip that adapts | 2.7 | 2.2 |
| rung 5: one shared pool called, 20 cells | 91% to 100% | 92% to 100% |
| rung 6: tiling called, 4 fields, 3 tips a cell | 95% to 99% | 0% |
| the same, 10 tips a cell (1 to 4 fields); false calls | not run | 100%; 0% |
| the same, 30 tips a cell (1 to 4 fields); false calls | not run | 100%; 11% to 17% |
| models fitted by simulation, rungs 2 to 7: 90% interval holds the truth | 77% to 95% | 80% to 95% |
<!-- end -->

- **Most questions keep their answer.** Metrics, posteriors and the limit of a protrusion come back about as well as in the plane.
- **Unequal marking error misleads more.** The error of a third axis enters every length, so a group marked with less care looks different more easily. Mark all groups in the same way, and declare the error along z.
- **Tiling needs more tips.** The overlap of territories counts cubes of 2 length units. In space three tips a cell almost never enter a cube that a neighbour visited, and the overlap is 0 with and without avoidance: a value of 0 then says nothing about tiling. With ten tips a cell or more it tells the two apart. The fitted strength of avoidance is also less sharp: with three tips a cell its typical error is 0.3 in space and 0.2 in the plane, on a scale from 0 to 4. With thirty tips, two independent samples are called different more often than a 90% interval should allow.

## Models, noise and figures

The simulators, the instrument twin and the model layers work in space. The twin adds the marking error of the plane to x and y and that of z to z, and rounds each to its own lattice. The studies of what a design can resolve have their own tables under `reference/space`; a data set with z is never read against those of the plane. Those studies give the three axes the same error, and your data are read at the root mean square of your three.

Maps are views along z and say so in the title; `N2_trajectory_depth` shows the same tips from the side.
