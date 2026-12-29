"""The landscape of a tip between two centres (level N7, with the response radius of N6), read from the engine's step tables.

Estimators, on the range d to a reference (the soma, d1, or the lesion, d2), epoch by epoch, never pooled across epochs:
  drift_field       F(d) = E[d[i+1] - d[i] | d[i] in a bin] / dt, the first Kramers-Moyal coefficient, by bins of range;
  diffusion_field   D(d) = E[(d[i+1] - d[i] - F dt)^2 | bin] / (2 dt), the second coefficient;
  effective_potential  U(d) = -ln P(d) + const over the ranges of an epoch (in units of the effective temperature, minimum 0);
  tether_stiffness  k = -ln(r1*) / dt per track, r1* = r1 + (1 + 3 r1) / n the lag-1 autocorrelation of the range to the soma
                    corrected for its small-sample bias (n pairs), and its relaxation time 1/k;
  response_radius   the largest starting range to the lesion at which the 90% interval of the mean approach rate, -F, lies above
                    a_min, one tenth of the median baseline mean speed of the tips.
Intervals resample tracks (the unit of inference), 999 times with the engine's generator. The same estimators run in R
(nav_landscape) and Julia (landscape), and the conformance suite compares their tables.

Truth under the rung-2 model (julia/EphemerisNav, simulate_two_centre), for recovery: a step from a tip at ranges (d1, d2), with L the
soma-lesion distance and c = (d1^2 + d2^2 - L^2) / (2 d1 d2), has drift of d2 equal to -k (d1 - r0) c - f(d2) + D / d2 after the
event (f(d) = f0 exp(-d / lambda)) and drift of d1 equal to -k (d1 - r0) + D / d1 before it; diffusion D for both ranges; the
range to the soma is, to first order, an Ornstein-Uhlenbeck process of stiffness k + D / r0^2, with stationary density
proportional to d1 exp(-k (d1 - r0)^2 / (2 D)). In space D / d2 and D / d1 count twice, and the density goes as d1^2.
"""
import math

import numpy as np
import pandas as pd

from . import core, space

BIN_D2, BIN_D1, BIN_U = 10.0, 2.0, 1.0      # widths of the range bins: lesion, soma, potential (length units)
MIN_STEPS = 50                               # a bin is reported with at least this many steps


def _boot_mean_by_track(vals, tracks):
    """90% interval of the step mean, resampling tracks."""
    ut, inv = np.unique(tracks, return_inverse=True)
    if len(ut) < 3:
        return np.nan, np.nan
    s = np.bincount(inv, weights=vals, minlength=len(ut)); n = np.bincount(inv, minlength=len(ut)).astype(float)
    B = core.boot_indices(len(ut), 2)
    m = np.sort(s[B].sum(axis=1) / n[B].sum(axis=1))
    return core.qtl(m, 0.05), core.qtl(m, 0.95)


def fields(SR, groups, dt, kind='in_silico'):
    """Drift and diffusion of the range to each reference, by group, epoch and range bin."""
    rows = []
    X = SR.merge(groups, on='track_id')
    for (g, ep, ref), z in X.groupby(['group', 'epoch', 'reference'], sort=True):
        w = BIN_D2 if ref == 'lesion' else BIN_D1
        b = np.floor(z['range0'].to_numpy() / w).astype(int); inc = (z['range1'] - z['range0']).to_numpy(); tr = z['track_id'].to_numpy()
        for k in np.unique(b):
            sel = b == k
            if sel.sum() < MIN_STEPS:
                continue
            v = inc[sel] / dt; F = float(v.mean()); lo, hi = _boot_mean_by_track(v, tr[sel])
            Dhat = float(((inc[sel] - F * dt) ** 2).mean() / (2 * dt))
            rows.append(dict(group=g, epoch=ep, reference=ref, bin=int(k), range_low=k * w, range_high=(k + 1) * w, n_steps=int(sel.sum()), n_tracks=int(len(np.unique(tr[sel]))),
                             drift=F, drift_ci90_low=lo, drift_ci90_high=hi, diffusion=Dhat, data_kind=kind))
    return pd.DataFrame(rows)


def potential(SR, groups, kind='in_silico'):
    """Effective potential of the range to the soma, by group and epoch."""
    rows = []
    X = SR[SR['reference'] == 'soma'].merge(groups, on='track_id')
    for (g, ep), z in X.groupby(['group', 'epoch'], sort=True):
        b = np.floor(z['range0'].to_numpy() / BIN_U).astype(int); u, c = np.unique(b, return_counts=True)
        keep = c >= 20
        if not keep.any():
            continue
        U = -np.log(c[keep] / c[keep].max())
        for k, n, uu in zip(u[keep], c[keep], U):
            rows.append(dict(group=g, epoch=ep, reference='soma', bin=int(k), range_low=k * BIN_U, range_high=(k + 1) * BIN_U, n_steps=int(n), potential=float(uu), data_kind=kind))
    return pd.DataFrame(rows)


def tether(SR, dt):
    """Tether stiffness and relaxation time per track and epoch, from the range to the soma (long format of the metric tables)."""
    rows = []
    z = SR[SR['reference'] == 'soma'].sort_values(['track_id', 'epoch', 'frame0'])
    for (tid, ep), g in z.groupby(['track_id', 'epoch'], sort=True):
        d0 = g['range0'].to_numpy(); d1 = g['range1'].to_numpy(); f = g['frame0'].to_numpy()
        # the series of ranges at consecutive frames: pairs (d[i], d[i+1]) are the steps themselves
        n = len(d0); k = np.nan
        if n >= 10:
            a = d0 - d0.mean(); b = d1 - d1.mean(); den = math.sqrt((a * a).sum() * (b * b).sum())
            r1 = float((a * b).sum() / den) if den > core.EPS2 else np.nan
            rc = r1 + (1 + 3 * r1) / n if np.isfinite(r1) else np.nan       # first-order correction of the small-sample bias
            if np.isfinite(rc) and 0 < rc < 1:
                k = -math.log(rc) / dt
        rows.append(dict(track_id=tid, epoch=ep, reference='soma', metric='n7.tether_stiffness', value=k, unit='1/' + 'min', n_steps=n))
        rows.append(dict(track_id=tid, epoch=ep, reference='soma', metric='n7.tether_relaxation_time', value=1 / k if np.isfinite(k) and k > 0 else np.nan, unit='min', n_steps=n))
    return pd.DataFrame(rows)


A_MIN_SHARE = 0.10                          # a_min as a share of the median baseline mean speed of the tips


def a_min_of(M):
    """The minimum approach rate of the response radius: one tenth of the median mean speed of the tips, baseline epoch first."""
    v = M[(M['metric'] == 'n3.mean_speed') & (M['reference'] == '')]
    for ep in ('baseline', 'all', 'post'):
        x = v[v['epoch'] == ep]['value'].dropna()
        if len(x):
            return A_MIN_SHARE * float(x.median()), ep
    return np.nan, ''


def response_radius(F, a_min):
    """Largest starting range to the lesion whose mean approach rate has a 90% interval above a_min, by group and epoch."""
    rows = []
    z = F[(F['reference'] == 'lesion')]
    for (g, ep), q in z.groupby(['group', 'epoch'], sort=True):
        hit = q[q['drift_ci90_high'] < -a_min]       # approach rate -F above a_min: drift of the range below -a_min
        rows.append(dict(group=g, epoch=ep, reference='lesion', response_radius=float(hit['range_high'].max()) if len(hit) else np.nan,
                         a_min=a_min, bins_reported=int(len(q)), bins_approaching=int(len(hit))))
    return pd.DataFrame(rows)


def run(ds, res, unit='min'):
    """All landscape tables of a data set: fields, potential, tether metrics per track (long), response radius."""
    SR = res['steps_reference']; dt = float(ds['acq']['frame_interval'])
    if not len(SR):
        return {}
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    tips = ds['tracks'][ds['tracks']['role'] == 'tip'][['track_id', 'subject_id', 'unit_id']].merge(ds['subjects'][['subject_id', gcol]], on='subject_id')
    groups = tips[['track_id', gcol]].rename(columns={gcol: 'group'})
    kind = ds['acq'].get('data_kind', 'empirical')
    F = fields(SR, groups, dt, kind); P = potential(SR, groups, kind)
    T = tether(SR, dt)
    if not len(T):                                 # no range to a soma in this data set
        T = pd.DataFrame(columns=['track_id', 'epoch', 'reference', 'metric', 'value', 'unit', 'n_steps'])
    T = T.merge(tips[['track_id', 'subject_id', 'unit_id']], on='track_id')
    T['dataset_id'] = ds['acq'].get('dataset_id', ''); T['data_kind'] = kind; T['unit'] = T['unit'].str.replace('min', ds['acq']['time_unit'])
    am = float(ds['acq']['response_min_rate']) if ds['acq'].get('response_min_rate') is not None else a_min_of(res['track_metrics_long'])[0]   # declared, else the default
    return dict(fields=F, potential=P, tether=T, response_radius=response_radius(F, am) if len(F) and np.isfinite(am) else pd.DataFrame(), a_min=am)


# ------------------------------------------------------------------ truths under the rung-2 model, for recovery
def truth_steps(SR, ds, p):
    """Truth of the drift of each step's range at its start (noise-free positions)."""
    obs = ds['obs']; pos = obs.set_index(['track_id', 'frame'])[space.axes(ds)]
    tr = ds['tracks'].set_index('track_id')
    soma = obs[obs['role'] == 'reference:soma'].groupby('track_id')[space.axes(ds)].first()
    les = obs[obs['role'] == 'reference:lesion'].groupby('track_id')[space.axes(ds)].first()
    sub_les = {r.subject_id: r.track_id for r in ds['tracks'][ds['tracks']['role'] == 'reference:lesion'].itertuples()}
    k, r0, D, f0, lam = p['k'], p['r0'], p['D'], p['f0'], p['lambda']
    out = []
    for r in SR.itertuples():
        p0 = pos.loc[(r.track_id, r.frame0)].to_numpy(float)
        uid = tr.loc[r.track_id, 'unit_id']; s0 = soma.loc[uid + '_soma'].to_numpy(float); l0 = les.loc[sub_les[tr.loc[r.track_id, 'subject_id']]].to_numpy(float)
        d1, d2, L = [float(space.norm(v)) for v in (p0 - s0, p0 - l0, s0 - l0)]
        if r.reference == 'soma':
            t = -k * (d1 - r0) + (space.n_dim(ds) - 1) * D / d1
            if r.epoch == 'post':
                c = (d1 * d1 + d2 * d2 - L * L) / (2 * d1 * d2); t += -f0 * math.exp(-d2 / lam) * c
        else:
            c = (d1 * d1 + d2 * d2 - L * L) / (2 * d1 * d2); t = -k * (d1 - r0) * c - f0 * math.exp(-d2 / lam) + (space.n_dim(ds) - 1) * D / d2
        out.append(t)
    return np.array(out)
