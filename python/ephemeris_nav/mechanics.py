"""The mechanochemical tip (rung 3): the speed-length law of each protrusion (level N17) and the evidence for three variants.

speed_length   per track and epoch, on the range to the soma at the start of each step: b_out, the least-squares slope of
               log(outward rate) on log(range) over the outward steps, and b_in, the same over the inward steps with |rate|
               (at least MIN_STEPS steps of each kind and a spread of ranges), both on the steps that start beyond one frame of
               shrinkage (the track's mean inward rate times dt) from the track's minimum range in the epoch: near its base a
               short protrusion moves less inward within a frame. A limit on extension gives b_out < 0 with b_in near 0;
               marking error in the starting range, or a tether, gives b_out < 0 together with b_in > 0 (regression to the mean).
evidence       per group and epoch, pooling the outward steps of all protrusions: three variants, each a pair of forms,
                 polymerisation-limited  growth speed constant,                       catastrophe rate constant;
                 supply-limited          growth speed a / (1 + r / Lambda),            catastrophe rate rising with range;
                 load-limited            growth speed a exp(-r / l),                   catastrophe rate constant.
               The speed forms are fitted by least squares on the step rates (Lambda and l on a grid, a in closed form); the
               catastrophe rate (an outward step followed at once by an inward step) by a Poisson log-linear model in the range,
               with the slope free or zero. AIC of the speed form plus AIC of the catastrophe form ranks the variants; Akaike
               weights give the evidence. A model-conditional reading: the three variants are the ones the rung declares.
"""
import math

import numpy as np
import pandas as pd

from . import core

MIN_STEPS = 5
GRID = np.exp(np.linspace(math.log(0.5), math.log(1000.0), 241))     # Lambda and l, length units
BGRID = np.linspace(-0.5, 0.5, 401)                                   # slope of the log catastrophe rate in range, per length unit
VARIANTS = ('polymerisation', 'supply', 'load')


def _slope(x, y):
    xc = x - x.mean(); sxx = float((xc * xc).sum())
    return float((xc * (y - y.mean())).sum() / sxx) if sxx > core.EPS2 else np.nan


def speed_length(SR, ds):
    """b_out and b_in per track and epoch (long format of the metric tables)."""
    rows = []; tu = ds['acq']['time_unit']
    z = SR[SR['reference'] == 'soma'].sort_values(['track_id', 'epoch', 'frame0'])
    dt = float(ds['acq']['frame_interval'])
    for (tid, ep), g in z.groupby(['track_id', 'epoch'], sort=True):
        floor = min(float(g['range0'].min()), float(g['range1'].min()))
        inw = g[g['radial_class'] == 'inward']
        sh = float((-inw['range_rate']).mean()) * dt if len(inw) else 0.0          # one frame of shrinkage of this track
        far = g[g['range0'] > floor + sh]
        out = far[far['radial_class'] == 'outward']; inn = far[far['radial_class'] == 'inward']
        bo = _slope(np.log(out['range0'].to_numpy()), np.log(out['range_rate'].to_numpy())) if len(out) >= MIN_STEPS and (out['range0'] > 0).all() else np.nan
        bi = _slope(np.log(inn['range0'].to_numpy()), np.log(-inn['range_rate'].to_numpy())) if len(inn) >= MIN_STEPS and (inn['range0'] > 0).all() else np.nan
        rows.append(dict(track_id=tid, epoch=ep, reference='soma', metric='n17.speed_length_law.b_out', value=bo, unit='1', n_steps=int(len(out))))
        rows.append(dict(track_id=tid, epoch=ep, reference='soma', metric='n17.speed_length_law.b_in', value=bi, unit='1', n_steps=int(len(inn))))
    return pd.DataFrame(rows)


def _speed_aic(r, v):
    n = len(v)
    if n < 10:
        return {}
    out = {'constant': n * math.log(max(float(((v - v.mean()) ** 2).sum()), 1e-300) / n) + 2}
    for name, f in (('hyperbolic', lambda L: 1 / (1 + r / L)), ('exponential', lambda L: np.exp(-r / L))):
        best = np.inf
        for L in GRID:
            g = f(L); a = float((v * g).sum() / (g * g).sum()); rss = float(((v - a * g) ** 2).sum())
            best = min(best, rss)
        out[name] = n * math.log(max(best, 1e-300) / n) + 4
    return out


def _cat_aic(r, e, dt):
    """AIC of a Poisson log-linear catastrophe rate in range: slope zero (constant) or free (rising or falling)."""
    if len(e) < 10 or e.sum() == 0:
        return {}
    def ll(b):
        w = np.exp(b * (r - r.mean())); a = math.log(e.sum() / (w.sum() * dt))
        lam = np.exp(a) * w * dt
        return float((e * np.log(lam) - lam).sum())
    l0 = ll(0.0); lb = max(ll(b) for b in BGRID)
    return {'constant': -2 * l0 + 2, 'free': -2 * lb + 4}


def evidence(SR, groups, dt):
    """Akaike weights of the three variants, per group and epoch, from the outward steps and the catastrophes."""
    rows = []
    X = SR[SR['reference'] == 'soma'].merge(groups, on='track_id').sort_values(['track_id', 'epoch', 'frame0'])
    for (g, ep), z in X.groupby(['group', 'epoch'], sort=True):
        out = z[z['radial_class'] == 'outward']
        sp = _speed_aic(out['range0'].to_numpy(), out['range_rate'].to_numpy() / 1.0)
        # catastrophes: an outward step followed at once (next frame) by an inward step
        nxt = z.groupby('track_id').shift(-1)
        isout = (z['radial_class'] == 'outward') & (nxt['frame0'] == z['frame0'] + 1)
        ev = (nxt['radial_class'] == 'inward') & isout
        ca = _cat_aic(z.loc[isout, 'range0'].to_numpy(), ev[isout].to_numpy().astype(float), dt)
        if not sp or not ca:
            continue
        aic = {'polymerisation': sp['constant'] + ca['constant'], 'supply': sp['hyperbolic'] + ca['free'], 'load': sp['exponential'] + ca['constant']}
        m = min(aic.values()); w = {k: math.exp(-(v - m) / 2) for k, v in aic.items()}; tot = sum(w.values())
        rows.append(dict(group=g, epoch=ep, n_outward_steps=int(len(out)), n_catastrophes=int(ev.sum()), n_tracks=int(z['track_id'].nunique()),
                         best=min(aic, key=aic.get), **{'aic_' + k: aic[k] for k in VARIANTS}, **{'weight_' + k: w[k] / tot for k in VARIANTS}))
    return pd.DataFrame(rows)


def run(ds, res):
    SR = res['steps_reference']
    if not len(SR) or not (SR['reference'] == 'soma').any():
        return {}
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    tips = ds['tracks'][ds['tracks']['role'] == 'tip'][['track_id', 'subject_id', 'unit_id']].merge(ds['subjects'][['subject_id', gcol]], on='subject_id')
    groups = tips[['track_id', gcol]].rename(columns={gcol: 'group'})
    kind = ds['acq'].get('data_kind', 'empirical')
    T = speed_length(SR, ds).merge(tips[['track_id', 'subject_id', 'unit_id']], on='track_id')
    T['dataset_id'] = ds['acq'].get('dataset_id', ''); T['data_kind'] = kind
    E = evidence(SR, groups, float(ds['acq']['frame_interval']))
    if len(E):
        E['data_kind'] = kind; E['causal_use'] = 'model-conditional: the three rung-3 variants'
    return dict(speed_length=T, evidence=E)
