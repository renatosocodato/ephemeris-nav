"""Simulation-based inference for rungs 2 to 7 (level N14, cards calibration_coverage and posterior_contraction).

For each rung a prior over its free parameters, the Julia simulator, the instrument twin and the engine give a reference table of
(parameters, summaries). The posterior of a data set is approximate Bayesian computation with local-linear regression adjustment
(Beaumont, Zhang and Balding 2002) on semi-automatic summaries (Fearnhead and Prangle 2012): the summaries, scaled by their median
absolute deviation over the table, are projected by a linear regression of the parameters on them (one projected summary per
parameter), the nearest ACCEPT share of the table in that projection is kept with Epanechnikov weights, and the parameters, on a logit scale of the prior box, are regressed
on the summaries and moved to the observed summaries. Simulation-based calibration (Talts et al. 2018) checks it: held-out draws
from the prior are simulated, their posteriors computed from the table, and the rank of the truth in its posterior should be
uniform; the 90% central interval should hold the truth in nine data sets in ten. Contraction is 1 - posterior variance / prior
variance on the scale of the prior (log or linear).

Summaries: per epoch, the median over tracks of a fixed list of track metrics (measured from the soma; the lesion metrics from the
lesion), plus the identifying statistics of a rung where it has its own module (pool coupling and sharing exponent for rung 5,
neighbour redundancy and coverage for rung 6) and the mechanism summaries of mechsum (the time course of the response to the
lesion for rung 4, growth against the summed extension of the cell for rung 5, the distances and separation of tips of
neighbouring cells for rung 6). In rungs with an event (2 and 4) baseline and post-injury summaries are separate
features of one data set; in the other rungs each group and epoch is a data set of its own.
"""
import json
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd

from . import core, mechsum, twin

from .paths import ROOT as HERE, model
H = 0.25
ACCEPT = 0.10
LEVEL = 0.90
DESIGNS = [(1.0, 0.0), (1.0, 0.3)]                                       # (frame interval, marking error) of the reference tables
N_REF, N_SBC = 1000, 120
CHUNK = 100

TRACK = ['n3.mean_speed', 'n3.pause_fraction', 'n3.run_durations.mean', 'n3.pause_durations.mean', 'n3.speed_cv',
         'n4.growth_velocity', 'n4.shrink_velocity', 'n4.catastrophe_frequency', 'n4.rescue_frequency', 'n4.state_occupancy.outward',
         'n4.zero_rate_fraction', 'n4.dwell_time_distribution.mean_outward', 'n4.dwell_time_distribution.mean_inward',
         'n5.msd.lag1', 'n5.anomalous_exponent', 'n5.velocity_autocorrelation.lag1', 'n2.amplitude', 'n2.radius_of_gyration',
         'n15.arcsine_occupation']
LESION = ['n6.approach_rate', 'n6.chemotactic_index', 'n6.axis_projected_velocity', 'n12.response_gain', 'n12.response_latency']

# rung: simulator, shared parameters and sizes, prior (name: (low, high, scale)), event rung, extras
RUNGS = {
    2: dict(model='two_centre', base=dict(k=0.3, r0=15.0, D=0.3, f0=3.0, **{'lambda': 40.0}, L_min=40.0, L_max=110.0, event_frame=241,
                                         n_subjects=2, n_units=10, n_out=961),
            prior={'k': (0.05, 1.5, 'log'), 'D': (0.05, 1.5, 'log'), 'f0': (0.3, 10.0, 'log'), 'lambda': (10.0, 120.0, 'log')}, event=True,
            name='landscape (two centres)'),
    3: dict(model='protrusion_polymerisation', base=dict(v0=1.0, v_s=1.2, c0=0.5, rescue=0.5, Lambda=10.0, l_F=12.0, r_base=5.0, burn_in=120.0,
                                                          n_tracks=30, n_out=481),
            prior={'v0': (0.3, 3.0, 'log'), 'v_s': (0.4, 3.0, 'log'), 'c0': (0.1, 2.0, 'log'), 'rescue': (0.1, 2.0, 'log')}, event=False,
            name='protrusion (growth and catastrophe)'),
    4: dict(model='signalling', base=dict(Dc=20.0, M=2e6, K=1.0, eta=0.05, tauA=2.0, tauI=30.0, gain=4.0, S=0.6, P=2.0, r_min=20.0, r_max=150.0,
                                         event_frame=241, n_subjects=2, n_units=10, n_out=961),
            prior={'tauA': (0.5, 8.0, 'log'), 'tauI': (5.0, 120.0, 'log'), 'gain': (1.0, 12.0, 'log')}, event=True,
            name='signalling (gradient sensing and adaptation)'),
    5: dict(model='pool', base=dict(v0=1.0, v_s=1.2, c0=0.5, rescue=0.5, pool=30.0, rho=1.0, K=10.0, r_base=5.0, n_min=2, n_max=6, burn_in=120.0,
                                   n_cells=20, n_out=481),
            prior={'v0': (0.3, 3.0, 'log'), 'K': (2.0, 40.0, 'log'), 'pool': (10.0, 300.0, 'log')}, event=False,
            name='shared pool'),
    6: dict(model='tissue', base=dict(m=4, spacing=30.0, tips=3, k=0.05, D=1.0, r0=10.0, r_c=12.0, f_r=1.0, n_fields=2, n_out=481),
            prior={'k': (0.01, 0.3, 'log'), 'D': (0.2, 5.0, 'log'), 'f_r': (0.0, 4.0, 'linear')}, event=False,
            name='tissue (tiling)'),
    7: dict(model='filaments', base=dict(delta=0.0027, kon=600.0, koff=10.0, kT=4.1, v_r=1.2, r_base=5.0, burn_in=60.0, n_tips=30, n_out=481),
            prior={'nu': (0.3, 6.0, 'log'), 'kc': (0.05, 2.0, 'log'), 'F': (0.5, 12.0, 'log')}, event=False,
            name='filaments under the tip'),
}


# ---- prior and transforms -------------------------------------------------------------------------------------------------
def _g(x, sc):
    return np.log(x) if sc == 'log' else np.asarray(x, dtype=float)


def _ginv(y, sc):
    return np.exp(y) if sc == 'log' else y


def to_unit(theta, prior):
    """Parameters to (0, 1) of the prior box, on the prior's scale."""
    out = []
    for j, (lo, hi, sc) in enumerate(prior.values()):
        out.append((_g(theta[:, j], sc) - _g(lo, sc)) / (_g(hi, sc) - _g(lo, sc)))
    return np.column_stack(out)


def from_unit(u, prior):
    out = []
    for j, (lo, hi, sc) in enumerate(prior.values()):
        out.append(_ginv(_g(lo, sc) + u[:, j] * (_g(hi, sc) - _g(lo, sc)), sc))
    return np.column_stack(out)


def draw_prior(prior, n, rng):
    return from_unit(rng.uniform(0.0, 1.0, (n, len(prior))), prior)


# ---- simulation and summaries ---------------------------------------------------------------------------------------------
def simulate(rung, theta, seed0, out):
    """One Julia start for all draws; returns the list of data sets."""
    cfg = RUNGS[rung]; names = list(cfg['prior'])
    if cfg['model'] == 'filaments':
        draws = [dict(sets=[[float(t[0]), float(t[1]), float(t[2])]], seed=float(seed0 + i)) for i, t in enumerate(theta)]
    else:
        draws = [dict({k: float(v) for k, v in zip(names, t)}, seed=float(seed0 + i)) for i, t in enumerate(theta)]
    pj = os.path.join(out, 'batch.json'); json.dump(dict(base=dict(dict(cfg['base'], **model(cfg['model'])), h=H), draws=draws), open(pj, 'w', encoding='utf-8', newline='\n'))
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_batch.jl'), cfg['model'], os.path.join(out, 'o'), pj],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return [os.path.join(out, 'o', 'draw_%04d' % (i + 1)) for i in range(len(theta))]


def _extras(rung, ds, res):
    """Rung-specific identifying statistics per (group, epoch)."""
    if rung == 5:
        from . import pool
        G = pool.run(ds, res).get('groups', pd.DataFrame())
        keep = [c for c in ('pool_coupling_median', 'sharing_exponent', 'compensation_index', 'mean_extension_median') if c in G.columns]
    elif rung == 6:
        from . import tissue
        G = tissue.run(ds, res).get('groups', pd.DataFrame())
        keep = [c for c in ('redundancy_median', 'coverage_median') if c in G.columns]
    else:
        return pd.DataFrame()
    if not len(G):
        return pd.DataFrame()
    if 'epoch' not in G.columns:
        G = G.assign(epoch='all')
    return G[['group', 'epoch'] + keep].set_index(['group', 'epoch']).add_prefix('x.')


def features(rung, ds, res):
    """Summaries per data set: index group (event rungs) or (group, epoch)."""
    T = res['track_metrics_long']
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    T = T.merge(ds['subjects'][['subject_id', gcol]].rename(columns={gcol: 'group'}), on='subject_id')
    ref = T['reference'].fillna('')
    a = T[T['metric'].isin(TRACK) & ref.isin(['', 'soma'])]
    parts = [a.groupby(['group', 'epoch', 'metric'])['value'].median().unstack('metric')]
    if RUNGS[rung]['event']:
        b = T[T['metric'].isin(LESION) & ref.isin(['lesion', 'soma>lesion'])]
        parts.append(b.groupby(['group', 'epoch', 'metric'])['value'].median().unstack('metric').add_prefix('lesion.'))
    X = pd.concat(parts, axis=1)
    E = _extras(rung, ds, res)
    if len(E):
        X = X.join(E, how='left')
    M = mechsum.summaries(rung, ds)                 # the module's own mark (rungs 4 to 6); see mechsum
    if len(M):
        X = X.join(M, how='left')
    if RUNGS[rung]['event']:                       # baseline and post-injury summaries are separate features of one data set
        X = X.unstack('epoch'); X.columns = ['%s|%s' % (m, e) for m, e in X.columns]
    else:
        X.index = ['%s|%s' % ix for ix in X.index]
    return X


def observe(path, dt, sig, rep):
    ds = core.read_dataset(path)
    o = twin.observe(ds, dict(frame_step=int(round(dt / H)), sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=rep))
    return o, core.compute(o, summaries=False)


def table(rung, n, seed0, rng, log=print):
    """Reference rows (one per draw and design): design, parameters, summaries."""
    cfg = RUNGS[rung]; theta = draw_prior(cfg['prior'], n, rng); rows = []
    paths = []
    for c0 in range(0, n, CHUNK):                  # simulated in chunks; each chunk's files are removed once its summaries are read
        tmp = tempfile.mkdtemp(prefix='nav_sbi%d_' % rung)
        paths += [(c0 + j, q, tmp) for j, q in enumerate(simulate(rung, theta[c0:c0 + CHUNK], seed0 + c0, tmp))]
        rows += _read_chunk(rung, cfg, theta, paths[-min(CHUNK, n - c0):])
        shutil.rmtree(tmp, ignore_errors=True)
        log('  rung %d: %d of %d draws' % (rung, min(c0 + CHUNK, n), n))
    return pd.DataFrame(rows)


def _read_chunk(rung, cfg, theta, items):
    rows = []
    for i, p, _ in items:
        for di, (dt, sig) in enumerate(DESIGNS):
            o, r = observe(p, dt, sig, 9000 + di)
            X = features(rung, o, r)
            if not len(X):
                continue
            row = dict(draw=i + 1, frame_interval=dt, sigma=sig, **{'theta.' + k: float(v) for k, v in zip(cfg['prior'], theta[i])})
            row.update({'s.' + c: float(v) for c, v in X.iloc[0].items()})
            rows.append(row)
    return rows


# ---- ABC with regression adjustment ---------------------------------------------------------------------------------------
def _cols(ref):
    S = [c for c in ref.columns if c.startswith('s.')]
    ok = [c for c in S if ref[c].notna().mean() >= 0.8 and np.nanstd(ref[c].to_numpy(float)) > 0]
    return ok


_PROJ = {}
_LAST = {}                                                                  # accepted rows of the last posterior


def projection(ref, prior):
    """Semi-automatic summaries (Fearnhead and Prangle 2012): the logit-box parameters regressed linearly on the scaled summaries
    over the whole reference table; the fitted values, one per parameter, are the summaries ABC compares. Cached per table."""
    key = (id(ref), tuple(prior))
    if key in _PROJ and _PROJ[key][0] is ref:
        return _PROJ[key][1]
    cols = _cols(ref); S = ref[cols].to_numpy(float); med = np.nanmedian(S, axis=0); S = np.where(np.isfinite(S), S, med)
    mad = np.nanmedian(np.abs(S - med), axis=0) * 1.4826; mad = np.where(mad > 0, mad, np.nanstd(S, axis=0) + 1e-12)
    Z = np.clip((S - med) / mad, -10, 10)
    U = np.clip(to_unit(ref[['theta.' + p for p in prior]].to_numpy(float), prior), 1e-6, 1 - 1e-6); L = np.log(U / (1 - U))
    X = np.column_stack([np.ones(len(Z)), Z]); B = np.linalg.lstsq(X, L, rcond=None)[0]
    with np.errstate(all='ignore'):                  # the BLAS of macOS raises false flags on a product of finite numbers
        P = X @ B
    sd = P.std(axis=0) + 1e-12
    out = dict(cols=cols, med=med, mad=mad, B=B, sd=sd, P=P / sd, L=L, r2=1 - ((L - P) ** 2).sum(axis=0) / ((L - L.mean(axis=0)) ** 2).sum(axis=0))
    _PROJ[key] = (ref, out)
    return out


def posterior(ref, prior, s_obs, accept=ACCEPT):
    """Posterior draws (adjusted, weighted) for observed summaries s_obs (a Series over the s. columns)."""
    pj = projection(ref, prior)
    y = np.array([s_obs.get(c, np.nan) for c in pj['cols']], dtype=float); y = np.where(np.isfinite(y), y, pj['med'])
    z = np.clip((y - pj['med']) / pj['mad'], -10, 10); q = (np.concatenate([[1.0], z]) @ pj['B']) / pj['sd']
    d = np.sqrt(((pj['P'] - q) ** 2).sum(axis=1)); k = max(int(np.ceil(accept * len(d))), 20)
    idx = np.argsort(d, kind='stable')[:k]; h = d[idx[-1]] + 1e-12; w = 1 - (d[idx] / h) ** 2
    _LAST['idx'] = idx; _LAST['w'] = w / w.sum()
    L = pj['L'][idx]; D = pj['P'][idx] - q
    Xd = np.column_stack([np.ones(k), D]); W = np.sqrt(w)[:, None]
    beta = np.linalg.lstsq(Xd * W, L * W, rcond=None)[0]
    La = L - D @ beta[1:]                                                  # local-linear adjustment on the logit of the prior box
    post = from_unit(1 / (1 + np.exp(-La)), prior)
    return post, w / w.sum(), float(d[idx].mean())


def wquant(x, w, q):
    o = np.lexsort((w, x)); c = np.cumsum(w[o]) - 0.5 * w[o]
    return float(np.interp(q, c, x[o]))


def summarise(post, w, prior):
    out = {}
    for j, (p, (lo, hi, sc)) in enumerate(prior.items()):
        x = post[:, j]; gx = _g(x, sc); m = np.sum(w * gx); v = np.sum(w * (gx - m) ** 2)
        vp = (_g(hi, sc) - _g(lo, sc)) ** 2 / 12.0
        out[p] = dict(median=wquant(x, w, 0.5), low=wquant(x, w, (1 - LEVEL) / 2), high=wquant(x, w, 1 - (1 - LEVEL) / 2),
                      contraction=float(1 - v / vp), prior_low=lo, prior_high=hi, scale=sc)
    return out


# ---- simulation-based calibration -----------------------------------------------------------------------------------------
def sbc(ref, test, prior):
    rows = []
    for (dt, sig), R in ref.groupby(['frame_interval', 'sigma']):
        Q = test[(test['frame_interval'] == dt) & (test['sigma'] == sig)]
        for _, q in Q.iterrows():
            post, w, dist = posterior(R, prior, q)
            sm = summarise(post, w, prior); row = dict(frame_interval=dt, sigma=sig, test_draw=int(q['draw']))
            for j, p in enumerate(prior):
                t = float(q['theta.' + p]); row['true_' + p] = t; row['median_' + p] = sm[p]['median']
                row['u_' + p] = float(np.sum(w[post[:, j] < t]) + 0.5 * np.sum(w[post[:, j] == t]))
                row['covered_' + p] = bool(sm[p]['low'] <= t <= sm[p]['high']); row['contraction_' + p] = sm[p]['contraction']
            rows.append(row)
    return pd.DataFrame(rows)


def sbc_summary(rung, D):
    prior = RUNGS[rung]['prior']; rows = []
    for (dt, sig), g in D.groupby(['frame_interval', 'sigma']):
        for p, (lo, hi, sc) in prior.items():
            u = g['u_' + p].to_numpy(); n = len(u)
            le = np.abs(_g(g['median_' + p].to_numpy(float), sc) - _g(g['true_' + p].to_numpy(float), sc))
            rows.append(dict(rung=rung, model=RUNGS[rung]['name'], frame_interval=dt, sigma=sig, parameter=p, test_draws=n,
                             coverage90=float(g['covered_' + p].mean()), ks_distance=float(np.max(np.abs(np.sort(u) - (np.arange(1, n + 1) - 0.5) / n))),
                             share_below_5=float((u < 0.05).mean()), share_above_95=float((u > 0.95).mean()), mean_contraction=float(g['contraction_' + p].mean()),
                             median_abs_error=float(np.median(le)), error_scale=sc, prior_low=lo, prior_high=hi))
    S = pd.DataFrame(rows); S['data_kind'] = 'in_silico'
    S['causal_use'] = 'calibration of approximate Bayesian computation; conditional on the rung-%d model, its prior, the summaries and the twin' % rung
    return S


def run_rung(rung, n_ref=N_REF, n_sbc=N_SBC, log=print):
    rng = np.random.default_rng(20261217 + rung)
    ref = table(rung, n_ref, 100000 * rung, rng, log); test = table(rung, n_sbc, 100000 * rung + 50000, rng, log)
    D = sbc(ref, test, RUNGS[rung]['prior'])
    for X in (ref, test, D):
        X['data_kind'] = 'in_silico'
    return ref, D, sbc_summary(rung, D)


def resolution(rung, D):
    """Resolution map: each parameter's contraction and coverage in terciles of every other parameter of the same rung (all pairs)."""
    prior = RUNGS[rung]['prior']; rows = []
    for (dt, sig), g in D.groupby(['frame_interval', 'sigma']):
        for p in prior:
            for c in prior:
                if c == p:
                    continue
                t = pd.qcut(g['true_' + c].rank(method='first'), 3, labels=['low', 'middle', 'high'])
                for lab, h in g.groupby(t, observed=True):
                    rows.append(dict(rung=rung, model=RUNGS[rung]['name'], frame_interval=dt, sigma=sig, parameter=p, conditioned_on=c, tercile=str(lab),
                                     true_low=float(h['true_' + c].min()), true_high=float(h['true_' + c].max()), test_draws=len(h),
                                     mean_contraction=float(h['contraction_' + p].mean()), coverage90=float(h['covered_' + p].mean())))
    S = pd.DataFrame(rows)
    if len(S):
        S['data_kind'] = 'in_silico'
        S['causal_use'] = 'where in parameter space each rung-%d parameter is resolved; conditional on the rung model, its prior, the summaries and the twin' % rung
    return S


# ---- application to a data set --------------------------------------------------------------------------------------------
def load(directory):
    out = {}
    for rung in RUNGS:
        p = os.path.join(directory, 'rung%d_reference.csv.gz' % rung)
        if os.path.exists(p):
            out[rung] = pd.read_csv(p)
    return out


EDGE = 0.05


def pos(v):
    """Place of the posterior median in the prior range, on the prior scale (0 at the lower edge, 1 at the upper)."""
    lo, hi = _g(v['prior_low'], v['scale']), _g(v['prior_high'], v['scale'])
    return float((_g(v['median'], v['scale']) - lo) / (hi - lo))


def _both_epochs(X):
    """The groups of a feature table with values before and after the event."""
    ok = pd.Series(True, index=X.index)
    for e in ('baseline', 'post'):
        ok &= X[[c for c in X.columns if c.endswith('|' + e)]].notna().any(axis=1)
    return X[ok]


def run(ds, res, refs, sigma=0.0):
    """Posterior of every rung's parameters for each data set of ds (group for event rungs, group and epoch otherwise)."""
    if not refs:
        return pd.DataFrame()
    dt = float(ds['acq']['frame_interval']); rows = []
    for rung, ref in refs.items():
        near = min({(a, b) for a, b in zip(ref['frame_interval'], ref['sigma'])}, key=lambda d: (abs(d[0] - dt), abs(d[1] - sigma)))
        R = ref[(ref['frame_interval'] == near[0]) & (ref['sigma'] == near[1])]; prior = RUNGS[rung]['prior']
        try:
            X = features(rung, ds, res)
        except Exception:
            continue
        if RUNGS[rung]['event']:                   # without both epochs every summary would be missing and the answer meaningless
            X = _both_epochs(X)
        for key, s in X.iterrows():
            post, w, dist = posterior(R, prior, s.add_prefix('s.'))
            sm = summarise(post, w, prior); g, ep = (key, 'baseline and post') if RUNGS[rung]['event'] else tuple(key.split('|', 1))
            for p, v in sm.items():
                rows.append(dict(rung=rung, model=RUNGS[rung]['name'], group=g, epoch=ep, parameter=p, posterior_median=v['median'],
                                 ci90_low=v['low'], ci90_high=v['high'], prior_low=v['prior_low'], prior_high=v['prior_high'], prior_scale=v['scale'],
                                 contraction=v['contraction'], prior_position=pos(v), at_prior_edge=bool(min(pos(v), 1 - pos(v)) < EDGE),
                                 reference_frame_interval=near[0], reference_sigma=near[1], mean_distance=dist))
    P = pd.DataFrame(rows)
    if len(P):
        P['data_kind'] = ds['acq'].get('data_kind', 'empirical')
        P['causal_use'] = P['rung'].map(lambda r: 'parameters of the rung-%d model given the data, conditional on that model, its prior and the summaries' % r)
    return P


def predictive(ds, res, refs, sigma=0.0):
    """Posterior predictive check of every rung: for each data set, the summaries of the accepted reference rows, weighted as in
    the posterior, give a 90% predictive interval of each summary, set beside the observed value. A summary outside its interval
    is one the fitted model does not reproduce (unadjusted ABC predictive; conditional on the model, its prior and the table)."""
    if not refs:
        return pd.DataFrame()
    dt = float(ds['acq']['frame_interval']); rows = []
    for rung, ref in refs.items():
        near = min({(a, b) for a, b in zip(ref['frame_interval'], ref['sigma'])}, key=lambda d: (abs(d[0] - dt), abs(d[1] - sigma)))
        R = ref[(ref['frame_interval'] == near[0]) & (ref['sigma'] == near[1])].reset_index(drop=True); prior = RUNGS[rung]['prior']
        try:
            X = features(rung, ds, res)
        except Exception:
            continue
        if RUNGS[rung]['event']:                   # without both epochs every summary would be missing and the answer meaningless
            X = _both_epochs(X)
        for key, s_ in X.iterrows():
            so = s_.add_prefix('s.'); posterior(R, prior, so); idx, w = _LAST['idx'], _LAST['w']
            g, ep = (key, 'baseline and post') if RUNGS[rung]['event'] else tuple(key.split('|', 1))
            for c in _cols(R):
                x = R[c].to_numpy(float)[idx]; ok = np.isfinite(x)
                if ok.sum() < 10 or not np.isfinite(so.get(c, np.nan)):
                    continue
                ww = w[ok] / w[ok].sum()
                rows.append(dict(rung=rung, model=RUNGS[rung]['name'], group=g, epoch=ep, summary=c[2:], observed=float(so[c]),
                                 predictive_median=wquant(x[ok], ww, 0.5), predictive_low=wquant(x[ok], ww, (1 - LEVEL) / 2),
                                 predictive_high=wquant(x[ok], ww, 1 - (1 - LEVEL) / 2), accepted=int(ok.sum()),
                                 reference_frame_interval=near[0], reference_sigma=near[1]))
    P = pd.DataFrame(rows)
    if len(P):
        P['inside'] = (P['observed'] >= P['predictive_low']) & (P['observed'] <= P['predictive_high'])
        P['data_kind'] = 'in_silico'
        P['causal_use'] = P['rung'].map(lambda r: 'what the fitted rung-%d model reproduces of the summaries, conditional on that model, its prior and the reference table' % r)
    return P
