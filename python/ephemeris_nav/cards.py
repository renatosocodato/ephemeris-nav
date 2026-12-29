"""Track metrics computed from the tables alone, with no declared constant. The engine calls the two functions
inside its loops; r/ephemerisnav/R/cards.R and julia/EphemerisNav/src/cards.jl hold the same code (conformance).

kinematic  no reference: gyration anisotropy; the prefactor K and the exponents zeta(q) of the displacement moments (lags 1 to 4);
           and, on the longest gap-free run of the speed series (the first when several are as long), the spectral slope, the
           exponent of detrended fluctuation analysis and the change points of the mean speed.
radial     per reference, from the radial states: stationary distribution of the transition matrix, semi-Markov memory,
           predictive information of one step, and the Fisher information of the bearing.
Each returns rows (metric, value, unit, n, need); the value is NaN when it is not defined.
"""
import math

import numpy as np
import pandas as pd
import scipy.special as _sp

from . import space

NAN = float('nan')
MIN_SPECTRUM, MIN_DFA, MIN_CHANGE, MIN_PAIRS = 16, 24, 10, 10       # shortest series of each estimator, in steps (or step pairs)
QS = (1, 2, 4)
SMALL = 1e-18                                                       # a mean square at or below this counts as zero


def slope(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); xc = x - x.mean()
    return float((xc * (y - y.mean())).sum() / (xc * xc).sum())


def longest_run(consec):
    """First and last index of the longest run of consecutive step indices."""
    best = (0, -1); a = 0
    for j in range(1, len(consec) + 1):
        if j == len(consec) or consec[j] != consec[j - 1] + 1:
            if j - 1 - a > best[1] - best[0]:
                best = (a, j - 1)
            a = j
    return best


def spectral_slope(s):
    """Slope of log power on log frequency over the Fourier frequencies below the Nyquist frequency; an empty bin is left out."""
    n = len(s); x = s - s.mean(); tot = float((x * x).sum())
    if n < MIN_SPECTRUM or tot / n <= SMALL:
        return NAN
    k = np.arange(1, (n - 1) // 2 + 1); a = 2 * math.pi * (np.outer(k, np.arange(n)) % n) / n
    p = (np.cos(a) @ x) ** 2 + (np.sin(a) @ x) ** 2; ok = p > 1e-12 * n * tot
    return slope(np.log(k[ok]), np.log(p[ok])) if ok.sum() >= 5 else NAN


def dfa(s):
    """Exponent of detrended fluctuation analysis: linear detrending in windows of 4 to n/4 steps laid from the start."""
    n = len(s)
    if n < MIN_DFA:
        return NAN
    y = np.cumsum(s - s.mean()); w_, f_ = [], []
    for w in range(4, n // 4 + 1):
        m = n // w; Y = y[:m * w].reshape(m, w); t = np.arange(w) - (w - 1) / 2.0
        Yc = Y - Y.mean(axis=1, keepdims=True); b = Yc @ t / float((t * t).sum())
        f2 = float(((Yc - np.outer(b, t)) ** 2).mean())
        if f2 <= SMALL:
            return NAN
        w_.append(math.log(w)); f_.append(0.5 * math.log(f2))
    return slope(w_, f_)


def change_points(s):
    """Change points of the mean by optimal partitioning: squared error plus 3 log(n) V per change, segments of two steps or more.
    V is the long-run variance, which counts the short memory of the series: with D1 and D2 half the mean squared differences at
    one and two steps (a change of mean hardly touches them), r = D2 / D1 - 1 is the lag-1 correlation, held between 0 and 0.5,
    and V = D1 (1 + r) / (1 - r)^2. Returns the indices at which a new segment starts."""
    n = len(s)
    if n < MIN_CHANGE:
        return None
    tol = 1e-9 * (1 + float((s * s).sum()))
    if float(((s - s.mean()) ** 2).sum()) <= tol:
        return []
    d1, d2 = float(((s[1:] - s[:-1]) ** 2).mean()) / 2, float(((s[2:] - s[:-2]) ** 2).mean()) / 2
    r = min(max(d2 / d1 - 1, 0.0), 0.5); pen = 3 * math.log(n) * d1 * (1 + r) / (1 - r) ** 2
    c1 = np.concatenate([[0.0], np.cumsum(s)]); c2 = np.concatenate([[0.0], np.cumsum(s * s)])
    F = np.full(n + 1, np.inf); F[0] = -pen; prev = np.zeros(n + 1, int)
    for t in range(2, n + 1):
        a = np.arange(0, t - 1); v = F[a] + (c2[t] - c2[a]) - (c1[t] - c1[a]) ** 2 / (t - a) + pen
        j = int(np.flatnonzero(v <= v.min() + tol)[0]); F[t] = v[j]; prev[t] = j           # the earliest start among ties
    out = []; t = n
    while prev[t] > 0:
        t = int(prev[t]); out.append(t)
    return out[::-1]


def kinematic(xy, fr, consec, sp, dt, L, T):
    rows = []; n_obs, ns = len(fr), len(consec)
    v = NAN
    if n_obs >= 2:
        c = xy - xy.mean(axis=0); sxx, syy, sxy = float((c[:, 0] ** 2).mean()), float((c[:, 1] ** 2).mean()), float((c[:, 0] * c[:, 1]).mean())
        if xy.shape[1] == 3:
            v = space.gyration_anisotropy(xy)
        elif sxx + syy > SMALL:
            v = ((sxx - syy) ** 2 + 4 * sxy ** 2) / (sxx + syy) ** 2
    rows.append(('n2.gyration_anisotropy', v, '1', ns, 1))
    at = {int(f): i for i, f in enumerate(fr)}; mom = {q: [] for q in QS}
    for k in (1, 2, 3, 4):
        r2 = np.array([((xy[at[f + k]] - xy[i]) ** 2).sum() for f, i in at.items() if f + k in at])
        for q in QS:
            mom[q].append(float((r2 ** (q / 2)).mean()) if len(r2) else NAN)
    ok = all(m > 0 for m in mom[2]); lk = np.log([1.0, 2.0, 3.0, 4.0]); K = NAN
    if ok:
        al = slope(lk, np.log(mom[2])); K = math.exp(float(np.log(mom[2]).mean()) - al * float((lk + math.log(dt)).mean())) / (2.0 * xy.shape[1])
    rows.append(('n5.generalized_diffusion_coefficient', K, L + '^2/' + T + '^alpha', ns, 4))
    for q in QS:
        rows.append(('n5.moment_scaling_spectrum.q%d' % q, slope(lk, np.log(mom[q])) if ok else NAN, '1', ns, 4))
    a, b = longest_run(consec); s = np.asarray(sp[a:b + 1], float); n = len(s)
    rows.append(('n3.spectral_slope', spectral_slope(s) if n else NAN, '1', n, MIN_SPECTRUM))
    rows.append(('n3.hurst_exponent', dfa(s) if n else NAN, '1', n, MIN_DFA))
    cp = change_points(s) if n else None
    rows.append(('n3.change_points.count', NAN if cp is None else float(len(cp)), 'count', n, MIN_CHANGE))
    rows.append(('n3.change_points.first_time', float(fr[consec[a + cp[0]]] - fr[0]) * dt if cp else NAN, T, n, MIN_CHANGE))
    return rows


def _q(x):
    return x + math.exp(-x) * math.expm1(-x)


def persistence(m1, m2, m3, dt):
    """Persistence time P and length S P of a persistent random walk from the mean squared displacements at 1, 2 and 3 steps. The
    two increments m2 - m1 and m3 - m2 are free of the localisation term; their ratio rises from 1 (no persistence, P = 0) to 5/3 (a
    straight path, P not defined) and is inverted for x = dt / P between 0.001 and 50."""
    if not (m2 - m1 > max(SMALL, 1e-12 * m1)):                         # equal but for rounding: no increment to read
        return NAN, NAN
    R = (m3 - m2) / (m2 - m1); f = lambda x: (x + math.exp(-2 * x) * math.expm1(-x)) / _q(x); lo, hi = 1e-3, 50.0
    if R <= f(hi):
        return 0.0, 0.0
    if R >= f(lo):
        return NAN, NAN
    for _ in range(60):
        m = math.sqrt(lo * hi)
        lo, hi = (m, hi) if f(m) > R else (lo, m)
    x = math.sqrt(lo * hi); P = dt / x
    return P, P * math.sqrt((m2 - m1) / (2 * P * P * _q(x)))


DISC, LATTICE = 2.0, 0.2                                           # radius of the visited disc and side of the lattice that measures it


def explored_area(xy):
    """Area of the union of discs of radius DISC about the positions, by counting the centres of a lattice of side LATTICE."""
    k = int(math.ceil(DISC / LATTICE)) + 1; o = np.arange(-k, k + 1); out = []
    for x, y in np.unique(xy, axis=0):
        i, j = math.floor(x / LATTICE), math.floor(y / LATTICE)
        dx = (i + o + 0.5) * LATTICE - x; dy = (j + o + 0.5) * LATTICE - y; I, J = np.nonzero(dx[:, None] ** 2 + dy[None, :] ** 2 <= DISC ** 2 + 1e-9)
        out.append((i + o[I]) * 4194304 + (j + o[J]))
    return len(np.unique(np.concatenate(out))) * LATTICE ** 2


def kinematic2(xy, fr, consec, ln, turn, dt, L, T):
    """Divider dimension, explored area, persistence of the walk, directed runs and stiffness of the path."""
    rows = []; ns = len(consec); n_obs = len(fr); at = {int(f): i for i, f in enumerate(fr)}; m1 = []; m2 = []
    for k in (1, 2, 3, 4):
        r2 = np.array([((xy[at[f + k]] - xy[i]) ** 2).sum() for f, i in at.items() if f + k in at])
        m1.append(float(np.sqrt(r2).mean()) if len(r2) else NAN); m2.append(float(r2.mean()) if len(r2) else NAN)
    D = NAN
    if all(m > 0 for m in m1):
        z = slope(np.log([1.0, 2.0, 3.0, 4.0]), np.log(m1)); top = float(xy.shape[1]); D = min(max(1 / z, 1.0), top) if z > 1e-9 else top
    rows.append(('n2.path_fractal_dimension', D, '1', ns, 4))
    dur = float(fr[-1] - fr[0]) * dt
    rows.append(('n2.explored_area_rate', explored_area(xy) / dur if dur > 0 and xy.shape[1] == 2 else NAN, L + '^2/' + T, ns, 1))
    P, SP = persistence(m2[0], m2[1], m2[2], dt) if not any(math.isnan(v) for v in m2[:3]) else (NAN, NAN)
    rows.append(('n5.persistence_time', P, T, ns, 3)); rows.append(('n5.persistence_length', SP, L, ns, 3))
    rg = math.sqrt(float(((xy - xy.mean(axis=0)) ** 2).sum(axis=1).mean()))
    rows.append(('n20.persistence_number', SP / rg if rg > 1e-9 else NAN, '1', ns, 3))
    rows.append(('n20.observation_deborah_number', P / dur if dur > 0 else NAN, '1', ns, 3))
    small = [not math.isnan(t) and math.cos(t) > 1e-9 for t in turn]          # step j and the next turn by less than a quarter turn
    run = [small[j] or (j > 0 and small[j - 1]) for j in range(ns)]
    rows.append(('n20.activity_ratio', sum(run) / ns if ns else NAN, '1', ns, 2))
    c = [math.cos(t) for t in turn if not math.isnan(t)]; mv = [v for v in ln if v > 0]; lp = NAN
    if c:
        mc = sum(c) / len(c)
        if mc <= 1e-9:
            lp = 0.0
        elif mc < 1 - 1e-9:
            lp = -(sum(mv) / len(mv)) / ((4 - xy.shape[1]) * math.log(mc))
    rows.append(('n17.bundle_persistence_length', lp, L, ns, 2))
    return rows


def step_extras(u, consec, turn, ln, dt):
    """Per step: acceleration (this step to the next), jerk (over the next two) and curvature of the path, where the steps follow on."""
    n = len(consec); A = np.full(u.shape, NAN); J = np.full(u.shape, NAN); k = np.full(n, NAN)
    for j in range(n - 1):
        if consec[j + 1] == consec[j] + 1:
            A[j] = (u[j + 1] - u[j]) / dt ** 2
            if not math.isnan(turn[j]):
                k[j] = abs(turn[j]) / (0.5 * (ln[j] + ln[j + 1]))
    for j in range(n - 1):
        if consec[j + 1] == consec[j] + 1:
            J[j] = (A[j + 1] - A[j]) / dt
    return A, J, k


def field_drift(obs, dt, AX=('x', 'y')):
    """Per subject and pair of consecutive frames, the mean step of the marks present in both (three or more): the root mean square of its
    speed over all pairs, and the mean over subjects of the speed of the net drift."""
    v, net = [], []
    for _, g in obs.groupby('subject_id', sort=True):
        g = g.sort_values(['track_id', 'frame']); same = (g['track_id'].to_numpy()[1:] == g['track_id'].to_numpy()[:-1]) & (np.diff(g['frame'].to_numpy()) == 1)
        D = pd.DataFrame({'f': g['frame'].to_numpy()[:-1][same], **{c: np.diff(g[c].to_numpy(float))[same] for c in AX}}).groupby('f'); n = D.size(); D = D.mean()[n >= 3]
        if len(D):
            v += list(sum(D[c] ** 2 for c in AX) / dt ** 2); net.append(float(space.norm(D[list(AX)].mean().to_numpy(float))) / dt)
    return (math.sqrt(float(np.mean(v))), float(np.mean(net)), len(v)) if v else (NAN, NAN, 0)


def stationary(cnt):
    """Stationary distribution of the row-normalised counts over the states visited (Markov chain tree theorem); None when a visited
    state is never left or the visited states hold more than one closed class."""
    seen = [i for i in range(3) if cnt[i].sum() + cnt[:, i].sum() > 0]
    if not seen or any(cnt[i].sum() == 0 for i in seen):
        return None
    P = cnt / np.maximum(cnt.sum(axis=1, keepdims=True), 1); w = np.zeros(3)
    if len(seen) == 1:
        w[seen[0]] = 1.0
    elif len(seen) == 2:
        i, j = seen; w[i], w[j] = P[j, i], P[i, j]
    else:
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            w[i] = P[j, i] * P[k, i] + P[j, i] * P[k, j] + P[j, k] * P[k, i]
    return w / w.sum() if w.sum() > 0 else None


def radial(cls, chain, kappa, nr, d3=False):
    """cls: radial state of each step (1, 0, -1); chain: True where a gap-free chain starts; kappa: concentration of the bearing."""
    rows = []; code = {1: 0, 0: 1, -1: 2}; cnt = np.zeros((3, 3)); at_risk = np.zeros((3, 2)); left = np.zeros((3, 2)); age = 0
    for j in range(nr):
        if chain[j]:
            age = 0                                       # the first dwell of a chain began before it was seen: its age is unknown
        elif cls[j] != cls[j - 1]:
            age = 1
        elif age:
            age += 1
        if j + 1 < nr and not chain[j + 1]:
            a, b = code[int(cls[j])], code[int(cls[j + 1])]; cnt[a, b] += 1
            if age:
                g = int(age > 1); at_risk[a, g] += 1; left[a, g] += a != b
    pi = stationary(cnt)
    for i, lab in enumerate(('outward', 'zero', 'inward')):
        rows.append(('n4.stationary_distribution.' + lab, NAN if pi is None else float(pi[i]), '1', nr, 2))
    num = den = 0.0
    for i in range(3):
        n1, n2 = at_risk[i]
        if n1 > 0 and n2 > 0:
            w = n1 * n2 / (n1 + n2); den += w; num += w * (left[i, 1] / n2 - left[i, 0] / n1)
    rows.append(('n4.semi_markov_memory', num / den if den else NAN, '1', nr, 2))
    n = cnt.sum(); mi = NAN
    if n >= MIN_PAIRS:
        def H(c):
            c = c[c > 0]; p = c / n
            return -float((p * np.log(p)).sum()) + (len(c) - 1) / (2 * n)
        mi = (H(cnt.sum(axis=1)) + H(cnt.sum(axis=0)) - H(cnt.ravel())) / math.log(2)
    rows.append(('n11.predictive_information', mi, 'bits', nr, MIN_PAIRS + 1))
    fi = NAN if math.isnan(kappa) else kappa * space.langevin(kappa) if d3 else kappa * float(_sp.ive(1, kappa) / _sp.ive(0, kappa))
    rows.append(('n11.direction_fisher_information', fi, '1/rad^2', nr, 3))
    return rows
