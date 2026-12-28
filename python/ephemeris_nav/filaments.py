"""Filaments under the tip (rung 7, levels N8 and N17): from the effective rung-3 parameters of the tracks back to filament parameters.

Two operators of the architecture:
  coarse_graining (upward)  predict(nu, kc, F): the rung-3 parameters a filament model implies. The number of uncapped filaments is a
                            birth-death process (nucleation nu, capping kc each), Poisson with mean nu / kc at steady state; growth
                            velocity is the mean over N >= 1 of delta (kon exp(-F delta / (N kT)) - koff); catastrophe is the rate of
                            losing the last filament per unit time of growth, kc P(N = 1) / P(N >= 1); rescue is nu; shrink is v_r.
  inference_down            an emulator, a quadratic polynomial in log nu, log kc and log F fitted per design (frame interval, marking
                            error) to the medians of four engine metrics over rung-7 simulations (log growth velocity, log shrink
                            velocity, log catastrophe frequency, log rescue frequency), inverted by least squares over a grid of the
                            three parameters. Applied to a data set it gives filament parameters per group and epoch.
  interval                  calibrated 90% interval: tracks are resampled and, in each resample, the emulator residual is drawn into the
                            summaries before inversion; the half-width of that interval on the log scale is then scaled by a factor per
                            design and parameter, fitted by split-conformal calibration on held-out filament simulations (the 90% quantile of
                            |log estimate - log truth| / half-width over the calibration sets). The emulator and its calibration factors
                            live in reference/recovery/rung7_emulator.json.
"""
import itertools
import math
import json
import os

import numpy as np
import pandas as pd

from . import core

FIXED = dict(delta=0.0027, kon=600.0, koff=10.0, kT=4.1, v_r=1.2)          # delta in um, kon and koff per min, kT in pN nm, v_r in um/min
SUMMARIES = ['n4.growth_velocity', 'n4.shrink_velocity', 'n4.catastrophe_frequency', 'n4.rescue_frequency']
PHASE = ['n4.dwell_time_distribution.mean_outward', 'n4.dwell_time_distribution.mean_inward', 'n4.state_occupancy.outward', 'n4.zero_rate_fraction', 'n2.amplitude']
SETS = dict(rates=SUMMARIES, rates_and_phases=SUMMARIES + PHASE)            # the two summary sets of the emulator; phases keep what the frame aliases
DEFAULT_SET = 'rates_and_phases'
FLOOR = 0.005                                                              # added before the logarithm, so a zero rate stays finite
BOUNDS = dict(nu=(0.3, 6.0), kc=(0.05, 2.0), F=(0.5, 12.0))


def predict(nu, kc, F, fx=FIXED):
    lam = nu / kc; N = np.arange(1, 200)
    w = np.exp(N * np.log(lam) - np.cumsum(np.log(N)) - lam); w = w / w.sum()
    vg = float((w * fx['delta'] * (fx['kon'] * np.exp(-F * fx['delta'] * 1000 / (N * fx['kT'])) - fx['koff'])).sum())
    return dict(growth_velocity=vg, shrink_velocity=fx['v_r'], catastrophe_frequency=float(kc * w[0]), rescue_frequency=float(nu))


def _features(L):
    L = np.atleast_2d(L); a, b, c = L[:, 0], L[:, 1], L[:, 2]
    return np.column_stack([np.ones(len(L)), a, b, c, a * a, b * b, c * c, a * b, a * c, b * c])


def rows(T, keys):
    """Rows of the summary metrics measured from the soma (or with no reference)."""
    T = T[T['metric'].isin(keys)]
    return T[T['reference'].isna() | T['reference'].isin(['', 'soma'])] if 'reference' in T.columns else T


def summaries(T, keys=SUMMARIES):
    """Median of each summary metric over the tracks of T (track_metrics_long rows), on the log scale."""
    m = rows(T, keys).groupby('metric')['value'].median()
    return np.array([np.log(max(float(m.get(k, np.nan)), 0) + FLOOR) for k in keys])


def fit(design_rows):
    """design_rows: list of (log params [3], summaries [4]). Returns the coefficients and the residual scale per summary."""
    X = _features(np.array([r[0] for r in design_rows])); Y = np.array([r[1] for r in design_rows])
    B = np.zeros((X.shape[1], Y.shape[1])); s = np.zeros(Y.shape[1]); n = np.zeros(Y.shape[1], dtype=int)
    for k in range(Y.shape[1]):                   # each summary on the parameter sets where it is finite
        ok = np.isfinite(Y[:, k]); n[k] = int(ok.sum())
        B[:, k] = np.linalg.lstsq(X[ok], Y[ok, k], rcond=None)[0]; s[k] = np.sqrt(((Y[ok, k] - X[ok] @ B[:, k]) ** 2).mean()) + 1e-3
    return dict(coef=B.tolist(), scale=s.tolist(), fitted_sets=n.tolist())


_GRID = None
_PRED = {}
LEVEL = 0.90
PARAMS = ['nucleation_rate', 'capping_rate', 'load_force']
MIN_HALF = 0.05                                                            # floor on the log half-width, so a collapsed interval can still be scaled


def _pred(em):
    global _GRID
    if _GRID is None:
        g = [np.linspace(np.log(lo), np.log(hi), 41) for lo, hi in BOUNDS.values()]
        _GRID = np.array(list(itertools.product(*g)))
    key = id(em)
    if key not in _PRED:
        _PRED[key] = (em, _features(_GRID) @ np.array(em['coef']))
    return _PRED[key][1]


def invert(em, y):
    P = _pred(em); d = (((P - y) / np.array(em['scale'])) ** 2)
    d = np.where(np.isfinite(y), d, 0).sum(axis=1); k = int(np.argmin(d))
    return np.exp(_GRID[k])


def invert_many(em, Y, chunk=100):
    """invert for many summary vectors at once. The distances come from one matrix product per chunk; every grid point within a
    rounding margin of the smallest is then evaluated again exactly as invert does, so both functions pick the same point."""
    P = _pred(em); s = np.array(em['scale']); Ps = P / s; P2 = Ps ** 2; Y = np.atleast_2d(Y); out = np.empty((len(Y), _GRID.shape[1]))
    for a in range(0, len(Y), chunk):
        y = Y[a:a + chunk]; ok = np.isfinite(y); ys = np.where(ok, y / s, 0.0)
        D = P2 @ ok.T.astype(float) - 2.0 * (Ps @ ys.T) + (ys ** 2).sum(axis=1)
        lim = D.min(axis=0) + 1e-9 * (1.0 + (ys ** 2).sum(axis=1))
        for j in range(len(y)):
            c = np.flatnonzero(D[:, j] <= lim[j])
            d = np.where(ok[j], ((P[c] - y[j]) / s) ** 2, 0).sum(axis=1); out[a + j] = np.exp(_GRID[c[int(np.argmin(d))]])
    return out


def track_values(z, keys=SUMMARIES):
    """Per track, the values of each summary metric (all rows kept), so a resample of tracks gives the same medians as concatenating rows."""
    tids = np.array(sorted(z['track_id'].unique())); pos = {t: i for i, t in enumerate(tids)}
    V = [[np.empty(0) for _ in keys] for _ in tids]
    for (t, m), q in rows(z, keys).groupby(['track_id', 'metric']):
        V[pos[t]][keys.index(m)] = q['value'].to_numpy(dtype=float)
    return tids, V


def summaries_of(V, idx):
    out = []
    for j in range(len(V[0])):
        v = np.concatenate([V[i][j] for i in idx]); v = v[np.isfinite(v)]
        out.append(np.log(max(float(np.median(v)), 0) + FLOOR) if len(v) else np.nan)
    return np.array(out)


def normals(seed, n):
    """n standard normal deviates from MRG32k3a by the Box-Muller transform (the twin's generator), identical in Python, R and Julia:
    stream (RNG_SEED, seed, RNG_SEED + 1, seed + 1, RNG_SEED + 2, seed + 2), first 20 draws discarded, pairs (cos, sin)."""
    g = core.mrg32k3a((core.RNG_SEED, seed, core.RNG_SEED + 1, seed + 1, core.RNG_SEED + 2, seed + 2))
    for _ in range(20):
        next(g)
    out = []
    while len(out) < n:
        u1 = next(g) * core.MRG_NORM; u2 = next(g) * core.MRG_NORM; rad = math.sqrt(-2.0 * math.log(u1))
        out += [rad * math.cos(2.0 * math.pi * u2), rad * math.sin(2.0 * math.pi * u2)]
    return np.array(out[:n])


def interval(em, V, idx, B, seed):
    """Estimate and raw intervals for one set of tracks: the bootstrap interval and the bootstrap-plus-residual interval, with its log half-width."""
    est = invert(em, summaries_of(V, idx)); sc = np.array(em['scale'])
    Z = normals(seed, len(B) * len(sc)).reshape(len(B), len(sc))           # residual draws, row by row of the bootstrap
    Y = np.array([summaries_of(V, idx[r]) for r in B])
    bs, br = np.log(invert_many(em, Y)), np.log(invert_many(em, Y + Z * sc)); out = dict(estimate=est)
    for j, k in enumerate(PARAMS):
        a, b = np.sort(bs[:, j]), np.sort(br[:, j]); lo, hi = core.qtl(b, 0.05), core.qtl(b, 0.95)
        out[k] = dict(boot=(float(np.exp(core.qtl(a, 0.05))), float(np.exp(core.qtl(a, 0.95)))), resid=(float(np.exp(lo)), float(np.exp(hi))),
                      half=max((hi - lo) / 2.0, MIN_HALF))
    return out


def conformal_factor(scores, level=LEVEL):
    """Split-conformal quantile of the normalised scores, with the finite-sample level ceil((n + 1) level) / n."""
    s = np.sort(np.asarray(scores, dtype=float)); n = len(s)
    k = min(int(np.ceil((n + 1) * level)), n)
    return float(s[k - 1])


def share_of_range(lo, hi, name):
    """Width of an interval on the log scale over the width of the parameter grid, both clipped to the grid."""
    a, b = BOUNDS[dict(nucleation_rate='nu', capping_rate='kc', load_force='F')[name]]
    return float((np.log(np.clip(hi, a, b)) - np.log(np.clip(lo, a, b))) / np.log(b / a))


def calibration_width(R):
    """Median share of range of the calibrated intervals over the calibration sets, averaged over the three parameters: the
    criterion that picks the summary set of each design, read on the calibration sets only."""
    return float(np.mean([np.median([share_of_range(r[k + '_ci90_low'], r[k + '_ci90_high'], k) for r in R]) for k in PARAMS]))


def calibrated(est, half, factor):
    return float(est * np.exp(-factor * half)), float(est * np.exp(factor * half))


def load(path):
    return json.load(open(path, encoding='utf-8')) if os.path.exists(path) else None


def run(ds, res, emulators, sigma=0.0):
    """Filament parameters per group and epoch from the nearest emulator of the reference."""
    if not emulators:
        return {}
    dt = float(ds['acq']['frame_interval']); sig = float(sigma)
    near = min(((e['frame_interval'], e['sigma']) for e in emulators['designs']), key=lambda d: (abs(d[0] - dt), abs(d[1] - sig)))
    pool = [e for e in emulators['designs'] if (e['frame_interval'], e['sigma']) == near]
    em = min(pool, key=lambda e: (e.get('calibration_width', 1.0), e.get('summary_set', 'rates') != emulators.get('default_summary_set', 'rates')))
    keys = SETS.get(em.get('summary_set', 'rates'), SUMMARIES)
    T = rows(res['track_metrics_long'], keys)
    if not len(T):
        return {}
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    T = T.merge(ds['subjects'][['subject_id', gcol]].rename(columns={gcol: 'group'}), on='subject_id')
    out = []
    for (g, ep), z in T.groupby(['group', 'epoch'], sort=True):
        tids, V = track_values(z, keys)
        if len(tids) < 5:
            continue
        iv = interval(em, V, np.arange(len(tids)), core.boot_indices(len(tids), 7)[:200], 7007)
        row = dict(group=g, epoch=ep, n_tracks=int(len(tids)), emulator_frame_interval=em['frame_interval'], emulator_sigma=em['sigma'], summary_set=em.get('summary_set', 'rates'))
        cal = em.get('calibration', {})
        for j, k in enumerate(PARAMS):
            f = float(cal.get(k, 1.0)); lo, hi = calibrated(float(iv['estimate'][j]), iv[k]['half'], f)
            row.update({k: float(iv['estimate'][j]), k + '_ci90_low': lo, k + '_ci90_high': hi, k + '_calibration_factor': f,
                        k + '_bootstrap_ci90_low': iv[k]['boot'][0], k + '_bootstrap_ci90_high': iv[k]['boot'][1]})
        out.append(row)
    G = pd.DataFrame(out)
    if len(G):
        G['data_kind'] = ds['acq'].get('data_kind', 'empirical')
        G['causal_use'] = 'filament parameters, conditional on the rung-7 model (Brownian ratchet, Poisson filament number) and its emulator; fixed kon, koff, delta, v_r'
    return dict(groups=G) if len(G) else {}
