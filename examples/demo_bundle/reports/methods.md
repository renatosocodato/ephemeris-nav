# Methods text generated from the cards used

Positions were read from canonical tables (one row per tracked point per frame). The frame interval was 1.0 min and coordinates were in um. A step was defined only between two consecutive frames that both carried a position; the step crossing an event belonged to neither epoch. A range rate was counted as zero when its absolute value was at most 1e-09 um/min. Ratios that need the whole path (straightness, chemotactic index, search efficiency) were computed only for tracks without gaps in the epoch. Visited area was counted on a square grid of side 2 um; curves were computed for lags up to 20 frames; the surveillance time is the time at which a unit has visited 0.5 of the grid cells it visits in the epoch. Distributions were counted per subject and epoch in bins of 0.5 um for lengths and pi/12 for angles; a value within the numerical zero below a bin edge was counted in the upper bin. The sign-flip null of the record statistics enumerated every sign pattern for up to 10 increments and otherwise used 999 patterns drawn with the generator MRG32k3a (seed 12345 plus the number of increments), with p = (1 + count) / (999 + 1); the smallest attainable p is reported beside each p.

Summaries are means over tracks with 90% percentile bootstrap intervals (999 resamples drawn with the generator MRG32k3a, seed 12345). Contrasts between groups report the difference of means, Hedges g, the difference of medians and the Wasserstein-1 distance, with a two-sided permutation p of the difference of means: every relabelling when there are at most 10000, otherwise 999 random relabellings with p = (1 + count) / (999 + 1); the smallest attainable p is reported beside each p. The unit of inference is the track for track metrics, the unit for unit metrics and the subject for field metrics. Every value carries a noise floor and a recoverability flag from an instrument twin that adds an isotropic Gaussian marking error of SD 0.041 um per axis (declared in acquisition.json) and rounds coordinates to a lattice of 0.142 um. The noise floor is the mean of the metric over 20 replicates in which every tracked point is held at its mean position; the data were also seen through the twin 20 more times. A value is recoverable when it is unchanged in both families, or when it lies more than 2 floor SDs from its floor and both its SD over the second family and the distance of the mean of that family from the value are at most 0.25 of the SD of the metric between units of the same epoch and reference. A value built on the length of the steps, such as straightness, needs the path length of its track to be recoverable too.

| quantity | definition | unit |
|---|---|---|
| Mean squared displacement | MSD(k) = mean_i \|\|p[i+k] - p[i]\|\|^2, time-averaged per track and ensemble-averaged; lags 1 to 20 frames (0 to 20 for the autocorrelation) | um^2 |
| Velocity autocorrelation | C(k) = mean_i dot(u[i], u[i+k]) / dt^2; lags 1 to 20 frames (0 to 20 for the autocorrelation) | um^2/min^2 |
| Displacement distribution | G(r, k): counts of the displacements at lag k (1, 5 and 10 frames) in bins of 0.5 length units, per subject and epoch | um |
| Turning angle distribution | distribution of phi; mean cosine and circular variance | rad |
| Gap length spectrum | counts of the lengths, in frames, of the runs of missing frames, per subject and epoch | frame |
| Range rate | rho[i] = (d[i+1] - d[i]) / dt | um/min |
| Bearing to a reference | psi[i] = wrap(angle(q[i] - p[i]) - theta[i]) | rad |
| Territory overlap | visited grid cells shared by two units / grid cells visited by either, averaged over all pairs of units of a subject | 1 |
| Spatial autocorrelation of speed | Moran's I of track mean speed over the tips of a subject, with weights the inverse distance between track centroids | 1 |
| Divergence of the velocity field | trace of the matrix A of the least-squares affine fit u = c + A * (p - mean p) to all steps of the tips of a subject in the epoch, divided by dt; negative is convergence | 1/min |
| Recruitment front speed | slope of the range of a tip at the start of the epoch on its commitment time, over the tips of a subject: the speed at which commitment spreads outward from the reference | um/min |
| Active protrusion count | number of tips with s > c per frame | count |
| Protrusion birth rate | track starts per cell per unit time | 1/min |
| Protrusion death rate | track ends per cell per unit time | 1/min |
| Polarity vector | \|\|sum_k (p_k - q)\|\| / sum_k \|\|p_k - q\|\| over the tips of a cell | 1 |
| Polarisation order parameter | \|mean_k exp(i * beta_k)\| over tip polar angles, or over headings | 1 |
| Angular coverage | 1 - largest angular gap between tips / (2 * pi) | 1 |
| Cross-correlation between tips | correlation of rho (or s) between two protrusions of one cell at lag k | 1 |
| Synchrony index | mean pairwise agreement of the state sequences of the tips of a cell, against chance | 1 |
| Extension-retraction compensation | Var(sum_k rho_k) / sum_k Var(rho_k) across the protrusions of a cell; below 1 is compensation | 1 |
| Soma-tip coupling | regression of the soma step on the mean tip step of the cell | 1 |
| Territory coverage | area visited by the tips of a unit in the epoch (number of visited cells of a grid of side g, times g^2) / area of the convex hull of all its tip positions; g defaults to 2 length units | 1 |
| Time to full surveillance | time from the start of the epoch at which a unit has visited the fraction f of the grid cells it visits in the epoch; f defaults to 0.5 | min |
| Gap fraction | missing frames / (last frame - first frame + 1), per track | 1 |
| Track completeness | observed frames of a track / frames of its epoch | 1 |
| Path length | L = sum_i \|\|u[i]\|\| | um |
| Net displacement | D = \|\|p[last] - p[first]\|\| | um |
| Global velocity | D / (t[last] - t[first]) | um/min |
| Straightness | D / L | 1 |
| Trajectory amplitude | max over pairs i, j of \|\|p[i] - p[j]\|\| | um |
| Radius of gyration | Rg = sqrt(mean_i \|\|p[i] - mean(p)\|\|^2) | um |
| Mean speed | mean_i s[i], zero steps included | um/min |
| Median speed | median_i s[i] | um/min |
| CV of speed | SD(s) / mean(s), sample SD | 1 |
| Pause fraction | share of steps with s[i] <= c; c = 0 by default | 1 |
| Fraction of steps with zero radial rate | share of steps with \|rho[i]\| <= eps | 1 |
| Radial persistence | R = 1 - share of consecutive step pairs whose state differs | 1 |
| Growth velocity | mean rho over outward steps | um/min |
| Shrink velocity | mean \|rho\| over inward steps | um/min |
| Approach rate | a = mean_i (d[i] - d[i+1]) / dt = -mean(rho) | um/min |
| Chemotactic index | CI = (d[first] - d[last]) / path_length | 1 |
| Taxis index | mean directional cosine <c>; zero without directional bias | 1 |
| Sign test of drift | exact binomial test of the share of positive among non-zero rho; the recommended test of drift for independent steps | 1 |
| Lag-1 autocorrelation of range increments | r1 = sum_i (rho[i] - m)(rho[i+1] - m) / sum_i (rho[i] - m)^2 | 1 |
| Tortuosity | L / D | 1 |
| Convex hull area | area of the convex hull of the positions | um^2 |
| Convex hull perimeter | perimeter of the convex hull of the positions | um |
| Outreach ratio | max_i d[i] / mean_i d[i] | 1 |
| Fano factor of step length | Var(l) / mean(l) with l[i] = \|\|u[i]\|\| | um |
| Duty cycle | time moving / total observed time | 1 |
| Run durations (mean) | lengths of maximal runs of consecutive moving steps | min |
| Pause durations (mean) | lengths of maximal runs of consecutive pause steps | min |
| Time irreversibility | mean((s[i+1] - s[i])^3) / mean((s[i+1] - s[i])^2)^1.5; zero for a reversible series | 1 |
| State occupancy (outward) | share of steps in each state | 1 |
| State occupancy (inward) | share of steps in each state | 1 |
| Catastrophe frequency | switches from outward to inward (directly or through zero) / time spent outward | 1/min |
| Rescue frequency | switches from inward to outward / time spent inward | 1/min |
| Dwell time distribution (mean outward) | distribution of run lengths per state; exponential against heavier-tailed fits | min |
| Dwell time distribution (mean zero) | distribution of run lengths per state; exponential against heavier-tailed fits | min |
| Dwell time distribution (mean inward) | distribution of run lengths per state; exponential against heavier-tailed fits | min |
| Entropy rate | h = -sum_a pi[a] * sum_b P[a,b] * log2(P[a,b]) | bits/step |
| Cycle flux | J[a,b] = pi[a] * P[a,b] - pi[b] * P[b,a]; a non-zero net flux breaks detailed balance | 1/step |
| Drift velocity | v_d = mean_i u[i] / dt, vector and norm | um/min |
| Mean squared displacement (lag1) | MSD(k) = mean_i \|\|p[i+k] - p[i]\|\|^2, time-averaged per track and ensemble-averaged | um^2 |
| Anomalous exponent | alpha from MSD(k) ~ k^alpha over a stated lag window | 1 |
| Velocity autocorrelation (lag1) | C(k) = mean_i dot(u[i], u[i+k]) / dt^2 | 1 |
| Turning angle distribution (mean cosine) | distribution of phi; mean cosine and circular variance | 1 |
| Non-Gaussian parameter | alpha2(k) = <r^4> / (2 * <r^2>^2) - 1 in two dimensions | 1 |
| Forward migration index | FMI = sum_i dot(u[i], e) / path_length, e the unit vector from the start to the target | 1 |
| Orthokinesis index | slope of s against d: speed depends on the distance to the reference | 1/min |
| Velocity along a reference axis | y[i] = dot(w[i], e[i]) / dt, e the unit vector from the anchor reference to the target reference | um/min |
| Off-axis rate | component of w[i] perpendicular to the q1-q2 axis / dt | um/min |
| Tug-of-war index | (rho1[i] + rho2[i]) / (\|rho1[i]\| + \|rho2[i]\|); zero for motion along the axis between the two centres | 1 |
| Record count | new maxima plus new minima of d (a record must exceed the previous extreme by more than the numerical zero, 1e-9), against the null made by flipping the sign of each of the track's own increments: every sign pattern for up to 10 increments, otherwise 999 patterns from the generator MRG32k3a with p = (1 + count) / 1000, upper tail; the smallest attainable p is reported; continuous limit E = (2n+1) * C(2n,n) / 4^n per side | count |
| Record asymmetry | new minima minus new maxima of d, against the same sign-flip null; separates net drift from persistence | count |
| Record count (expected continuous) | new maxima plus new minima of d (a record must exceed the previous extreme by more than the numerical zero, 1e-9), against the null made by flipping the sign of each of the track's own increments: every sign pattern for up to 10 increments, otherwise 999 patterns from the generator MRG32k3a with p = (1 + count) / 1000, upper tail; the smallest attainable p is reported; continuous limit E = (2n+1) * C(2n,n) / 4^n per side | count |
| Arcsine occupation | share of time with d above its starting value; density 1 / (pi * sqrt(x * (1 - x))) under a symmetric walk | 1 |
| Time of the maximum | t_max / T_obs; arcsine-distributed under a symmetric walk | 1 |
| Runs test of signs (z) | Wald-Wolfowitz runs test on the non-zero signs of rho; the recommended test of serial structure | 1 |
| Maximum excursion | signed maximum max_i (d[i] - d[first]) / sigma, against E[M_n] = (1 / sqrt(2 * pi)) * sum_{k=1..n} k^(-0.5) for n Gaussian steps of SD sigma, and against the sign-flip null | 1 |
| Rotational isotropy (resultant length) | Rayleigh test of uniformity of headings | 1 |
| Mirror asymmetry of turning | skewness of the turning-angle distribution about zero | 1 |
| Angular momentum about a reference | l[i] = cross(p[i] - q[i], u[i]) / dt; mean and sign | um^2/min |
| Winding number | sum_i wrap(beta[i+1] - beta[i]) / (2 * pi) about the reference | turns |
| Signed swept area | 0.5 * sum_i cross(p[i] - q[i], p[i+1] - q[i+1]) | um^2 |
| Handedness index | (n_ccw - n_cw) / (n_ccw + n_cw) over steps by the sign of tau; depends on the recorded axis orientation | 1 |
| Sinuosity | S = 2 / sqrt(m * ((1 + c) / (1 - c) + b^2)), m mean step length, c mean cosine of turning angles, b CV of step length | um^-0.5 |
| Burstiness | B = (sd - m) / (sd + m) of the intervals between movement events; finite-n form B_n = (sqrt(n+1) * r - sqrt(n-1)) / ((sqrt(n+1) - 2) * r + sqrt(n-1)), r = sd / m and n the number of intervals | 1 |
| Memory coefficient | correlation between consecutive intervals between movement events | 1 |
| Autocorrelation time of speed | sum_k acf_s(k) * dt up to the first non-positive lag | min |
| Permutation entropy | Shannon entropy of the ordinal patterns of order m in s, divided by ln(m!); two speeds within the numerical zero are tied and ties are ranked by order of appearance | 1 |
| Convex hull perimeter ratio | convex_hull_perimeter / (sqrt(2 * pi) * sigma * sum_{k=1..n} k^(-0.5)), the expectation for n isotropic Gaussian steps of per-axis SD sigma | 1 |
| Convex hull area ratio | convex_hull_area / ((sigma^2 / 2) * sum_{i=1..n} sum_{j=1..n-i} (i * j)^(-0.5)), the expectation for n isotropic Gaussian steps of per-axis SD sigma | 1 |
| Klinokinesis index | slope of \|phi\| against the sign of rho: turning depends on progress | rad |
| Commitment time | first time at which the cumulative approach reaches one half of its final value; censored otherwise | min |
| Peclet number | Pe = v_d * L / D with a stated length L (range to the target or to the soma) | 1 |
| Transition matrix (outward to outward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (outward to zero) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (outward to inward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (zero to outward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (zero to zero) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (zero to inward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (inward to outward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (inward to zero) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Transition matrix (inward to inward) | P[a,b] = count(c[i] = a and c[i+1] = b) / count(c[i] = a) | 1 |
| Search efficiency | area visited by a track (number of visited cells of a grid of side g, times g^2) / path length; g defaults to 2 length units | um |
| Revisit rate | share of steps ending in a grid cell the track has already visited; grid of side g, default 2 length units | 1 |
| Response gain | mean planar speed after the event / mean planar speed before it, minus 1, per track | 1 |
| Response latency | time after the event of the first step whose planar speed leaves the range of the pre-event speeds of the same track | min |
| Runs test of signs (p) | Wald-Wolfowitz runs test on the non-zero signs of rho; the recommended test of serial structure | 1 |
| Drift test with effective sample size (t) | t = mean(rho) / (SD(rho) / sqrt(n_eff)), n_eff = n * (1 - r1) / (1 + r1) limited to the interval from 2 to n, r1 the lag-1 autocorrelation of rho; two-sided p from Student's t with n_eff - 1 degrees of freedom; for steps with a positive lag-1 correlation of the first-order kind; liberal in short tracks (at a nominal 5%, 7% of 30-step tracks for r1 = 0.3 and 11% for r1 = 0.6) | 1 |
| Drift test with effective sample size (n eff) | t = mean(rho) / (SD(rho) / sqrt(n_eff)), n_eff = n * (1 - r1) / (1 + r1) limited to the interval from 2 to n, r1 the lag-1 autocorrelation of rho; two-sided p from Student's t with n_eff - 1 degrees of freedom; for steps with a positive lag-1 correlation of the first-order kind; liberal in short tracks (at a nominal 5%, 7% of 30-step tracks for r1 = 0.3 and 11% for r1 = 0.6) | count |
| Drift test with effective sample size (p) | t = mean(rho) / (SD(rho) / sqrt(n_eff)), n_eff = n * (1 - r1) / (1 + r1) limited to the interval from 2 to n, r1 the lag-1 autocorrelation of rho; two-sided p from Student's t with n_eff - 1 degrees of freedom; for steps with a positive lag-1 correlation of the first-order kind; liberal in short tracks (at a nominal 5%, 7% of 30-step tracks for r1 = 0.3 and 11% for r1 = 0.6) | 1 |
| Survival without return (steps) | n = steps during which d stays on the side of its start taken at its first non-zero excursion; reported with the null probability of at least n such steps, 2 * C(2n, n) / 4^n (1 for n = 0), for any symmetric continuous jump law | count |
| Survival without return | n = steps during which d stays on the side of its start taken at its first non-zero excursion; reported with the null probability of at least n such steps, 2 * C(2n, n) / 4^n (1 for n = 0), for any symmetric continuous jump law | 1 |
| Record count (p signflip) | new maxima plus new minima of d (a record must exceed the previous extreme by more than the numerical zero, 1e-9), against the null made by flipping the sign of each of the track's own increments: every sign pattern for up to 10 increments, otherwise 999 patterns from the generator MRG32k3a with p = (1 + count) / 1000, upper tail; the smallest attainable p is reported; continuous limit E = (2n+1) * C(2n,n) / 4^n per side | 1 |
| Record asymmetry (p signflip) | new minima minus new maxima of d, against the same sign-flip null; separates net drift from persistence | 1 |
| Maximum excursion (p signflip) | signed maximum max_i (d[i] - d[first]) / sigma, against E[M_n] = (1 / sqrt(2 * pi)) * sum_{k=1..n} k^(-0.5) for n Gaussian steps of SD sigma, and against the sign-flip null | 1 |
| Record count (p floor) | new maxima plus new minima of d (a record must exceed the previous extreme by more than the numerical zero, 1e-9), against the null made by flipping the sign of each of the track's own increments: every sign pattern for up to 10 increments, otherwise 999 patterns from the generator MRG32k3a with p = (1 + count) / 1000, upper tail; the smallest attainable p is reported; continuous limit E = (2n+1) * C(2n,n) / 4^n per side | 1 |
| Angular concentration | kappa of a von Mises distribution with the mean resultant length R of the bearing psi, by Fisher's approximation (2R + R^3 + 5R^5/6 below 0.53; -0.4 + 1.39R + 0.43/(1-R) below 0.85; 1/(R^3 - 4R^2 + 3R) above); reported with R and the one-sided p of the V test toward the reference, 1 - Phi(mean(cos psi) * sqrt(2n)) | 1 |
| Angular concentration (resultant length) | kappa of a von Mises distribution with the mean resultant length R of the bearing psi, by Fisher's approximation (2R + R^3 + 5R^5/6 below 0.53; -0.4 + 1.39R + 0.43/(1-R) below 0.85; 1/(R^3 - 4R^2 + 3R) above); reported with R and the one-sided p of the V test toward the reference, 1 - Phi(mean(cos psi) * sqrt(2n)) | 1 |
| Angular concentration (v test p) | kappa of a von Mises distribution with the mean resultant length R of the bearing psi, by Fisher's approximation (2R + R^3 + 5R^5/6 below 0.53; -0.4 + 1.39R + 0.43/(1-R) below 0.85; 1/(R^3 - 4R^2 + 3R) above); reported with R and the one-sided p of the V test toward the reference, 1 - Phi(mean(cos psi) * sqrt(2n)) | 1 |
| Gyration anisotropy | (l1 - l2)^2 / (l1 + l2)^2 with l1 >= l2 the eigenvalues of the gyration tensor | 1 |
| Generalised diffusion coefficient | K from MSD = 2 * n_dim * K * t^alpha, the log-log fit of the anomalous exponent (lags 1 to 4) | um^2/min^alpha |
| Moment scaling spectrum (q1) | exponents zeta(q) of <\|r(k)\|^q> ~ k^zeta(q) for q = 1, 2, 4 over lags 1 to 4; linear in q for self-similar motion | 1 |
| Moment scaling spectrum (q2) | exponents zeta(q) of <\|r(k)\|^q> ~ k^zeta(q) for q = 1, 2, 4 over lags 1 to 4; linear in q for self-similar motion | 1 |
| Moment scaling spectrum (q4) | exponents zeta(q) of <\|r(k)\|^q> ~ k^zeta(q) for q = 1, 2, 4 over lags 1 to 4; linear in q for self-similar motion | 1 |
| Spectral slope | slope of log power against log frequency of s, over the Fourier frequencies below the Nyquist frequency on the longest gap-free run of steps (16 or more) | 1 |
| Hurst exponent | H from detrended fluctuation analysis of s: slope of log F(w) against log w, linear detrending, windows w of 4 to n / 4 steps, on the longest gap-free run (24 steps or more); 0.5 for an uncorrelated series | 1 |
| Change points (count) | number of change points of the mean of s and time of the first from the start of the epoch; optimal partitioning with penalty 3 * log(n) * V per change, V the long-run variance from the differences at one and two steps, segments of 2 steps or more, on the longest gap-free run (10 steps or more) | count |
| Change points (first time) | number of change points of the mean of s and time of the first from the start of the epoch; optimal partitioning with penalty 3 * log(n) * V per change, V the long-run variance from the differences at one and two steps, segments of 2 steps or more, on the longest gap-free run (10 steps or more) | min |
| Stationary distribution (outward) | left eigenvector of P for eigenvalue 1, over the radial states visited; not defined when a visited state is never left | 1 |
| Stationary distribution (zero) | left eigenvector of P for eigenvalue 1, over the radial states visited; not defined when a visited state is never left | 1 |
| Stationary distribution (inward) | left eigenvector of P for eigenvalue 1, over the radial states visited; not defined when a visited state is never left | 1 |
| Semi-Markov memory | P(leave) after two steps or more in a state minus P(leave) after one, averaged over the radial states with Mantel-Haenszel weights; dwells whose start was not seen are left out; 0 without memory | 1 |
| Predictive information | I(past k steps; next step) of the radial state sequence, k = 1, with the Miller-Madow correction (10 step pairs or more); can fall below 0 when there is no information | bits |
| Fisher information about the target direction | kappa * A(kappa) for a von Mises bearing distribution of concentration kappa | 1/rad^2 |
| Path fractal dimension | divider method: strides of k steps have mean length eps(k) and there are N ~ 1 / k of them; the slope of log N against log(1 / eps) over k = 1 to 4, held between 1 (straight) and 2 (the plane) | 1 |
| Explored area rate | area of the union of discs of radius r = 2 length units around visited positions (counted on a lattice of side 0.2) / duration | um^2/min |
| Persistence time | P from MSD = 2 * S^2 * P * (t - P * (1 - exp(-t / P))) + localisation term, S^2 the mean squared instantaneous speed (any dimension); solved from the increments of the MSD between lags 1, 2 and 3, which are free of the localisation term; 0 without persistence, not defined on a straight path | min |
| Persistence length | S * P | um |
| Persistence length of the path | decay length of the tangent correlations along the tracked path, from successive steps: -mean step / (2 ln <cos phi>), 0 when <cos phi> is not positive | um |
| Persistence number | S * P / L, L the radius of gyration | 1 |
| Observation Deborah number | P / T_obs | 1 |
| Activity ratio | time in directed runs / total observed time; a directed run is two or more successive steps that each turn by less than a quarter turn | 1 |
| Step vector | u[i] = p[i+1] - p[i] | um |
| Planar speed | s[i] = \|\|u[i]\|\| / dt | um/min |
| Heading | theta[i] = atan2(u_y[i], u_x[i]) | rad |
| Turning angle | phi[i] = wrap(theta[i+1] - theta[i]) to (-pi, pi]; a reversal (within 1e-9 of pi in absolute value) is reported as +pi, because its sign is not defined | rad |
| Range to a reference | d[i] = \|\|p[i] - q[i]\|\| | um |
| Range rate | rho[i] = (d[i+1] - d[i]) / dt | um/min |
| Tangential rate | tau[i] = cross(e_r[i], u[i]) / dt with e_r = (p[i] - q[i]) / d[i]; signed | um/min |
| Directional cosine | c[i] = dot(u[i], q[i] - p[i]) / (\|\|u[i]\|\| * d[i]); +1 is straight toward the reference | 1 |
| Bearing to a reference | psi[i] = wrap(angle(q[i] - p[i]) - theta[i]) | rad |
| Radial state sequence | c[i] = outward if rho[i] > eps; zero if \|rho[i]\| <= eps; inward if rho[i] < -eps; eps defaults to 1e-9 in data units (numerical zero), because exact floating equality of a derived range is not portable across implementations | categorical |
| Noise floor | mean of the metric over 20 replicates of the data with every point held at its mean position and seen through the instrument twin (marking error and coordinate lattice of the data set) | metric unit |
| Recoverable | yes when the value is immune to marking error, or stands more than 2 floor SDs from its noise floor and, when the data are seen through the twin again, neither scatters nor drifts by more than 0.25 of the between-unit SD; a value built on the length of the steps, such as straightness, needs the path length of its track to be recoverable too; no otherwise; unknown with fewer than two defined replicates | yes, no, unknown |
| Onset of the approach | time after the event at which the approach to the lesion first reaches half of its maximum; tips whose maximal approach stays below five length units carry none | min |
| Adaptation index | 1 - late approach rate / peak approach rate, the peak over sliding windows of ten minutes and the late rate over the last window, on the part of the approach before the tip comes within the near radius of the lesion | 1 |
| Maximal approach | largest decrease of the range to the lesion from its value at the event | um |
| Speed-length exponent, outward steps | least-squares slope of log \|rate\| on log range to the soma at the start of the step, over the outward steps of a track and epoch that start beyond one frame of shrinkage from its minimum range (at least five) | 1 |
| Speed-length exponent, inward steps | least-squares slope of log \|rate\| on log range to the soma at the start of the step, over the inward steps of a track and epoch that start beyond one frame of shrinkage from its minimum range (at least five) | 1 |
| Tether stiffness | k = -ln(r1*) / dt, r1* = r1 + (1 + 3 r1) / n the lag-1 autocorrelation of d corrected to first order for its small-sample bias, n the number of pairs; missing unless 0 < r1* < 1; range to the soma, epoch by epoch, at least ten steps | 1/min |
| Tether relaxation time | 1 / k; range to the soma, epoch by epoch, at least ten steps | min |
