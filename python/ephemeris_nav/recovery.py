"""Recovery curves (level N14, card metric_recovery_curve): bias and error of each metric against a known truth, over designs.

The simulators of rung 1 (julia/EphemerisNav, `simulate`) write tips at a fine output step h with their models' known
parameters. For each design (frame interval, marking error, number of frames) the fine tables are cut to the design's
duration, seen through the instrument twin (subsampling by frame_interval / h, marking error), and measured by the metric
engine; each metric is compared with its truth, derived below for the continuous model at the design's frame interval.

Truths, with S^2 the mean square speed, P the persistence time, D the diffusion coefficient per axis, k the stiffness:
  persistent  MSD(t) = 2 S^2 P (t - P (1 - exp(-t/P)))                                   (n5.msd.lag1 at t = dt)
              anomalous exponent: least-squares slope of log MSD(k dt) on log k, k = 1..4   (n5.anomalous_exponent)
              lag-1 velocity autocorrelation: P (1 - e)^2 / (2 (dt - P (1 - e))), e = exp(-dt/P)   (n5.velocity_autocorrelation.lag1)
              mean speed: sqrt(pi MSD(dt) / 4) / dt                                        (n3.mean_speed)
  run_pause   share of frame intervals spent wholly in one pause: tau_p / (tau_r + tau_p) exp(-dt / tau_p)   (n3.pause_fraction)
  tether      lag-1 autocorrelation of range increments: -(1 - exp(-k dt)) / 2, to first order in the fluctuation over r0
              (n15.increment_autocorrelation, soma); radius of gyration sqrt(2 D / k) for a long track (n2.radius_of_gyration)
  biased      approach rate to a distant lesion: the drift u (n6.approach_rate, lesion)
In space (--space) the mean speed is sqrt(8 MSD(dt) / (3 pi)) / dt and the radius of gyration of the tether sqrt(3 D / k); the marking
error of the designs is the same on the three axes.
A metric is unbiased at a design when |bias| <= 10% of |truth| (its group means can be trusted), precise when the RMSE of one
track is <= 25% of |truth| (one track can be read alone), and recovered when it is both.
"""
import itertools
import json
import math
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd

from . import core, twin

from .paths import ROOT as HERE, model, model_dim
H = 0.25                                         # fine output step of the simulators, min
PARAMS = dict(S=1.0, P=2.0, u=0.3, k=0.3, D=0.3, r0=20.0, v=1.2, tau_run=3.0, tau_pause=2.0)
DESIGN = dict(frame_interval=[0.5, 1.0, 2.0, 4.0], sigma=[0.0, 0.05, 0.1, 0.2, 0.4], n_frames=[15, 30, 60])
N_TRACKS = 150
TOL_BIAS, TOL_RMSE = 0.10, 0.25


def msd(t, S, P):
    return 2 * S * S * P * (t - P * (1 - math.exp(-t / P)))


def truths(name, p, dt):
    """{(metric, reference): truth} for one model at frame interval dt."""
    nd = model_dim()
    if name == 'persistent':
        S, P = p['S'], p['P']; m1 = msd(dt, S, P); e = math.exp(-dt / P)
        lk = np.log([1.0, 2.0, 3.0, 4.0]); lm = np.log([msd(k * dt, S, P) for k in (1, 2, 3, 4)])
        alpha = float(((lk - lk.mean()) * (lm - lm.mean())).sum() / ((lk - lk.mean()) ** 2).sum())
        return {('n5.msd.lag1', ''): m1, ('n5.anomalous_exponent', ''): alpha, ('n5.velocity_autocorrelation.lag1', ''): P * (1 - e) ** 2 / (2 * (dt - P * (1 - e))),
                ('n3.mean_speed', ''): math.sqrt(8 * m1 / (3 * math.pi) if nd == 3 else math.pi * m1 / 4) / dt}
    if name == 'run_pause':
        return {('n3.pause_fraction', ''): p['tau_pause'] / (p['tau_run'] + p['tau_pause']) * math.exp(-dt / p['tau_pause'])}
    if name == 'tether':
        return {('n15.increment_autocorrelation', 'soma'): -(1 - math.exp(-p['k'] * dt)) / 2, ('n2.radius_of_gyration', ''): math.sqrt(nd * p['D'] / p['k'])}
    if name == 'biased':
        return {('n6.approach_rate', 'lesion'): p['u']}
    raise ValueError(name)


def simulate(name, out, n_out, seed=4242):
    pj = os.path.join(out, 'params.json')
    json.dump(dict(PARAMS, **model(), n_tracks=N_TRACKS, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), name, os.path.join(out, name), pj],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(os.path.join(out, name))


def curves(models=('persistent', 'run_pause', 'tether', 'biased'), design=DESIGN, log=print):
    """One row per model, metric, frame interval, marking error and number of frames."""
    kmax = int(round(max(design['frame_interval']) / H)); n_out = max(design['n_frames']) * kmax + 1
    tmp = tempfile.mkdtemp(prefix='nav_sim_'); rows = []
    for model in models:
        fine = simulate(model, tmp, n_out)
        for dt in design['frame_interval']:
            k = int(round(dt / H)); tr = truths(model, PARAMS, dt)
            for n in design['n_frames']:
                cut = dict(fine, obs=fine['obs'][fine['obs']['frame'] <= n * k + 1])
                for si, sig in enumerate(design['sigma']):
                    obs = twin.observe(cut, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=1000 + si))
                    M = core.compute(obs, summaries=False)['track_metrics_long']
                    for (met, ref), t in tr.items():
                        v = M[(M['metric'] == met) & (M['reference'] == ref)]['value'].to_numpy(float); v = v[np.isfinite(v)]
                        if not len(v):
                            rows.append(dict(model=model, metric=met, reference=ref, frame_interval=dt, sigma=sig, n_frames=n, truth=t, n_tracks=0)); continue
                        bias = float(v.mean() - t); rmse = float(np.sqrt(((v - t) ** 2).mean()))
                        rows.append(dict(model=model, metric=met, reference=ref, frame_interval=dt, sigma=sig, n_frames=n, truth=t, mean=float(v.mean()),
                                         sd=float(v.std(ddof=1)) if len(v) > 1 else np.nan, bias=bias, rmse=rmse, rel_bias=bias / abs(t), rel_rmse=rmse / abs(t),
                                         n_tracks=int(len(v)), unbiased=bool(abs(bias) <= TOL_BIAS * abs(t)), precise=bool(rmse <= TOL_RMSE * abs(t)),
                                         recovered=bool(abs(bias) <= TOL_BIAS * abs(t) and rmse <= TOL_RMSE * abs(t))))
            log('  %s, frame interval %g done' % (model, dt))
    R = pd.DataFrame(rows); R['data_kind'] = 'in_silico'; R['causal_use'] = 'recovery of a known truth; conditional on the rung-1 model and the twin'
    return R


# ------------------------------------------------------------------ rung 2: the two-centre landscape (level N7, N6 response radius)
PARAMS2 = dict(k=0.3, r0=15.0, D=0.3, f0=3.0, **{'lambda': 40.0}, L_min=40.0, L_max=110.0, event_frame=241)
DESIGN2 = dict(frame_interval=[0.5, 1.0, 2.0, 4.0], sigma=[0.0, 0.05, 0.1, 0.2, 0.4])


def simulate2(out, n_subjects=10, n_units=30, n_out=961, seed=5150):
    pj = os.path.join(out, 'params2.json')
    json.dump(dict(PARAMS2, **model(), n_subjects=n_subjects, n_units=n_units, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'two_centre', os.path.join(out, 'two_centre'), pj],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(os.path.join(out, 'two_centre'))


def _field_cmp(est, tru, ref, ep, w):
    """Weighted relative bias and error of a binned drift field against its truth (bins with at least landscape.MIN_STEPS)."""
    from . import landscape as ls
    e = est[(est['reference'] == ref) & (est['epoch'] == ep)].copy(); t = tru[(tru['reference'] == ref) & (tru['epoch'] == ep)].copy()
    e['bin'] = np.floor(e['range0'] / w).astype(int); t['bin'] = np.floor(t['range0'] / w).astype(int)
    E = e.assign(v=(e['range1'] - e['range0'])).groupby('bin')['v'].agg(['size', 'mean']); Tt = t.groupby('bin')['truth'].agg(['size', 'mean'])
    J = E.join(Tt, lsuffix='_e', rsuffix='_t', how='inner'); J = J[(J['size_e'] >= ls.MIN_STEPS) & (J['size_t'] >= ls.MIN_STEPS)]
    wts = J['size_e'].to_numpy(float); de = J['mean_e'].to_numpy(); dtru = J['mean_t'].to_numpy()
    scale = math.sqrt(np.average(dtru ** 2, weights=wts))
    return float(np.average(de - dtru, weights=wts) / scale), float(math.sqrt(np.average((de - dtru) ** 2, weights=wts)) / scale), len(J)


def curves2(design=DESIGN2, log=print):
    """Recovery of the rung-2 landscape through the twin, one row per metric and design."""
    from . import landscape as ls
    tmp = tempfile.mkdtemp(prefix='nav_sim2_'); fine = simulate2(tmp); p = PARAMS2; rows = []
    nd = model_dim(); k_eff = p['k'] + (nd - 1) * p['D'] / p['r0'] ** 2
    for dt in design['frame_interval']:
        k = int(round(dt / H))
        clean = twin.observe(fine, dict(frame_step=k, sigma=0.0)); rc = core.compute(clean, summaries=False)
        TR = rc['steps_reference'].assign(truth=ls.truth_steps(rc['steps_reference'], clean, p))
        TR = TR.assign(truth=TR['truth'] * dt)                     # truth of the increment over one frame interval, to first order
        for si, sig in enumerate(design['sigma']):
            o = twin.observe(fine, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=2000 + si))
            r = core.compute(o, summaries=False); SR = r['steps_reference']; L = ls.run(o, r)
            base = dict(model='two_centre', frame_interval=dt, sigma=sig, n_frames=int(o['obs']['frame'].max()), data_kind='in_silico',
                        causal_use='recovery of a known landscape; conditional on the rung-2 model and the twin')
            for met, ref, ep, w in (('n7.drift_field', 'lesion', 'post', ls.BIN_D2), ('n7.drift_field', 'soma', 'baseline', ls.BIN_D1)):
                b, e, nb = _field_cmp(SR, TR, ref, ep, w)
                rows.append(dict(base, metric=met, reference=ref, epoch=ep, truth=np.nan, estimate=np.nan, rel_bias=b, rel_error=e, n_units=nb))
            Fz = L['fields']; z = Fz[(Fz['reference'] == 'lesion') & (Fz['epoch'] == 'post')]
            Dh = float(np.average(z['diffusion'], weights=z['n_steps'])) if len(z) else np.nan
            rows.append(dict(base, metric='n7.diffusion_field', reference='lesion', epoch='post', truth=p['D'], estimate=Dh, rel_bias=(Dh - p['D']) / p['D'], rel_error=abs(Dh - p['D']) / p['D'], n_units=len(z)))
            T = L['tether']; kk = T[(T['metric'] == 'n7.tether_stiffness') & (T['epoch'] == 'baseline')]['value'].dropna().to_numpy()
            rows.append(dict(base, metric='n7.tether_stiffness', reference='soma', epoch='baseline', truth=k_eff, estimate=float(np.median(kk)) if len(kk) else np.nan,
                             rel_bias=float((kk.mean() - k_eff) / k_eff) if len(kk) else np.nan, rel_error=float(np.sqrt(((kk - k_eff) ** 2).mean()) / k_eff) if len(kk) else np.nan, n_units=len(kk)))
            P = L['potential']; q = P[P['epoch'] == 'baseline']
            if len(q):
                c = (q['range_low'] + q['range_high']).to_numpy() / 2; Ut = p['k'] * (c - p['r0']) ** 2 / (2 * p['D']) - (nd - 1) * np.log(c); Ut = Ut - Ut.min()
                Ue = q['potential'].to_numpy(); Ue = Ue - Ue.min(); sc = math.sqrt((Ut ** 2).mean())
                rows.append(dict(base, metric='n7.effective_potential', reference='soma', epoch='baseline', truth=np.nan, estimate=np.nan,
                                 rel_bias=float((Ue - Ut).mean() / sc), rel_error=float(math.sqrt(((Ue - Ut) ** 2).mean()) / sc), n_units=len(q)))
            RR = L['response_radius']; am = L['a_min']
            tz = TR[(TR['reference'] == 'lesion') & (TR['epoch'] == 'post')].copy(); tz['bin'] = np.floor(tz['range0'] / ls.BIN_D2).astype(int)
            hit = []                         # true radius: the same rule applied to the noise-free true drifts of the same tracks
            for b_, q_ in tz.groupby('bin'):
                if len(q_) >= ls.MIN_STEPS and ls._boot_mean_by_track(q_['truth'].to_numpy() / dt, q_['track_id'].to_numpy())[1] < -am:
                    hit.append(b_)
            rt = float((max(hit) + 1) * ls.BIN_D2) if hit else np.nan
            est = float(RR['response_radius'].iloc[0]) if len(RR) else np.nan
            rows.append(dict(base, metric='n6.response_radius', reference='lesion', epoch='post', truth=rt, estimate=est,
                             rel_bias=(est - rt) / rt if np.isfinite(rt) and np.isfinite(est) else np.nan, rel_error=abs(est - rt) / rt if np.isfinite(rt) and np.isfinite(est) else np.nan,
                             n_units=int(RR['bins_reported'].iloc[0]) if len(RR) else 0, a_min=am))
            log('  two_centre, frame interval %g, marking error %g done' % (dt, sig))
    R = pd.DataFrame(rows)
    R['unbiased'] = np.where(R['rel_bias'].isna(), '', np.where(R['rel_bias'].abs() <= TOL_BIAS, 'True', 'False'))
    R['precise'] = np.where(R['rel_error'].isna(), '', np.where(R['rel_error'] <= TOL_RMSE, 'True', 'False'))
    return R


# ------------------------------------------------------------------ rung 3: which variant of the mechanochemical tip, at what design
PARAMS3 = dict(v0=1.0, v_s=1.2, c0=0.5, rescue=0.5, Lambda=10.0, l_F=12.0, r_base=5.0, burn_in=120.0)
DESIGN3 = dict(frame_interval=[1.0, 2.0], sigma=[0.0, 0.1, 0.2], n_tracks=[5, 10, 20, 40])
POOL3, REP3 = 600, 100


def simulate3(variant, out, n_out=961, seed=808):
    pj = os.path.join(out, 'params3.json')
    json.dump(dict(PARAMS3, **model(), n_tracks=POOL3, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'protrusion_' + variant, os.path.join(out, variant), pj],
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(os.path.join(out, variant))


def curves3(design=DESIGN3, log=print, resolution=True):
    """Share of data sets of n protrusions in which the evidence names the true variant, by design; and the exponents per variant."""
    from . import mechanics as mx
    tmp = tempfile.mkdtemp(prefix='nav_sim3_'); rng = np.random.default_rng(2026); rows = []; exps = []
    for variant in mx.VARIANTS:
        fine = simulate3(variant, tmp)
        for dt in design['frame_interval']:
            k = int(round(dt / H))
            for si, sig in enumerate(design['sigma']):
                o = twin.observe(fine, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=3000 + si))
                SR = core.compute(o, summaries=False)['steps_reference']
                SL = mx.speed_length(SR, o)
                for m in ('b_out', 'b_in'):
                    v = SL[SL['metric'] == 'n17.speed_length_law.' + m]['value'].dropna()
                    exps.append(dict(variant=variant, frame_interval=dt, sigma=sig, exponent=m, median=float(v.median()), q25=float(v.quantile(0.25)), q75=float(v.quantile(0.75)), n_tracks=int(len(v))))
                tips = sorted(SR['track_id'].unique())
                for n in (design['n_tracks'] if resolution else []):
                    calls = []
                    for _ in range(REP3):
                        pick = set(tips[i] for i in rng.choice(len(tips), n, replace=False))
                        sub = SR[SR['track_id'].isin(pick)]
                        E = mx.evidence(sub, pd.DataFrame(dict(track_id=sorted(pick), group='G')), dt)
                        calls.append(E['best'].iloc[0] if len(E) else 'none')
                    c = pd.Series(calls).value_counts(normalize=True)
                    rows.append(dict(variant=variant, frame_interval=dt, sigma=sig, n_tracks=n, replicates=REP3, correct=float(c.get(variant, 0.0)),
                                     **{'called_' + v: float(c.get(v, 0.0)) for v in mx.VARIANTS}, called_none=float(c.get('none', 0.0))))
            log('  %s, frame interval %g done' % (variant, dt))
    R = pd.DataFrame(rows); X = pd.DataFrame(exps)
    for D in (R, X):
        D['data_kind'] = 'in_silico'; D['causal_use'] = 'resolution of the rung-3 variants; conditional on the rung-3 model and the twin'
    return R, X



# ------------------------------------------------------------------ rung 4: cue diffusivity and adaptation, at what design
PARAMS4 = dict(Dc=20.0, M=2e6, K=1.0, eta=0.05, tauA=2.0, tauI=30.0, gain=4.0, S=0.6, P=2.0, r_min=20.0, r_max=150.0, event_frame=241)
DESIGN4 = dict(frame_interval=[1.0, 2.0], sigma=[0.0, 0.3], n_tracks=[20, 50, 100])
REP4 = 100


def simulate4(out, tau_i, n_subjects=10, n_units=40, n_out=961, seed=444):
    pj = os.path.join(out, 'params4_%g.json' % tau_i)
    json.dump(dict(PARAMS4, **model(), tauI=tau_i, n_subjects=n_subjects, n_units=n_units, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    d = os.path.join(out, 'signalling_%g' % tau_i)
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'signalling', d, pj], capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(d)


def curves4(design=DESIGN4, log=print):
    """D_cue against its truth, the onset-distance exponent, and the separation of an adapting from a non-adapting module."""
    from . import signalling as sg
    tmp = tempfile.mkdtemp(prefix='nav_sim4_'); rng = np.random.default_rng(4040); rows = []
    for module, tau_i in (('adapting', PARAMS4['tauI']), ('non-adapting', 1e9)):
        fine = simulate4(tmp, tau_i)
        for dt in design['frame_interval']:
            k = int(round(dt / H))
            for si, sig in enumerate(design['sigma']):
                o = twin.observe(fine, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=4000 + si))
                T = sg.per_track(core.compute(o, summaries=False)['steps_reference'], dt); allr = sg.diffusivity(T)
                rows.append(dict(module=module, frame_interval=dt, sigma=sig, n_tracks=int(len(T)), replicates=1, D_cue_median=allr['D_cue'], D_cue_q05=allr['ci90'][0], D_cue_q95=allr['ci90'][1],
                                 gamma_median=allr['gamma'], adaptation_median=float(T['adaptation_index'].median()), responsive_share=float(T['responsive'].mean()), truth_D=PARAMS4['Dc'], pool=True))
                for n in design['n_tracks']:
                    Ds, Gs, As = [], [], []
                    for _ in range(REP4):
                        sub = T.iloc[rng.choice(len(T), n, replace=False)]; r = sg.diffusivity(sub)
                        Ds.append(r['D_cue']); Gs.append(r['gamma']); As.append(float(sub['adaptation_index'].median()))
                    Ds, Gs, As = (np.array(v, float) for v in (Ds, Gs, As))
                    rows.append(dict(module=module, frame_interval=dt, sigma=sig, n_tracks=n, replicates=REP4, D_cue_median=float(np.nanmedian(Ds)), D_cue_q05=float(np.nanquantile(Ds, 0.05)),
                                     D_cue_q95=float(np.nanquantile(Ds, 0.95)), gamma_median=float(np.nanmedian(Gs)), adaptation_median=float(np.nanmedian(As)),
                                     adaptation_q05=float(np.nanquantile(As, 0.05)), adaptation_q95=float(np.nanquantile(As, 0.95)), truth_D=PARAMS4['Dc'], pool=False))
            log('  %s, frame interval %g done' % (module, dt))
    R = pd.DataFrame(rows); R['data_kind'] = 'in_silico'; R['causal_use'] = 'recovery of the rung-4 cue diffusivity and adaptation; conditional on the rung-4 model and the twin'
    return R


# ------------------------------------------------------------------ rung 5: a shared polymer pool, at what design
PARAMS5 = dict(v0=1.0, v_s=1.2, c0=0.5, rescue=0.5, rho=1.0, K=10.0, r_base=5.0, n_min=2, n_max=6, burn_in=120.0)
DESIGN5 = dict(frame_interval=[1.0, 2.0], sigma=[0.0, 0.3], n_cells=[10, 20, 50])
POOL5, REP5 = 200, 100


def simulate5(out, pool, n_out=481, seed=555):
    pj = os.path.join(out, 'params5_%g.json' % pool)
    json.dump(dict(PARAMS5, **model(), pool=pool, n_cells=POOL5, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    d = os.path.join(out, 'pool_%g' % pool)
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'pool', d, pj], capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(d)


def curves5(design=DESIGN5, log=print):
    """Pool coupling and sharing exponent of data sets of n cells, for a finite pool and for independent tips."""
    from . import pool as pl
    tmp = tempfile.mkdtemp(prefix='nav_sim5_'); rng = np.random.default_rng(5050); rows = []
    for module, size in (('shared pool', 30.0), ('independent tips', 1e9)):
        fine = simulate5(tmp, size)
        for dt in design['frame_interval']:
            k = int(round(dt / H))
            for si, sig in enumerate(design['sigma']):
                o = twin.observe(fine, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=5000 + si))
                r = core.compute(o, summaries=False); out = pl.run(o, r); C = out['cells']; U = r['unit_metrics_long']
                cells = sorted(C['unit_id'].unique())
                for n in design['n_cells']:
                    cp, ex, sep_c, sep_e = [], [], [], []
                    for _ in range(REP5):
                        pick = set(cells[i] for i in rng.choice(len(cells), n, replace=False))
                        Cs = C[C['unit_id'].isin(pick)]
                        G = pl.groups(Cs.drop(columns=['group', 'subject_id', 'data_kind']), U[U['unit_id'].isin(pick)], Cs[['unit_id', 'group']].drop_duplicates()).iloc[0]
                        cp.append(G['pool_coupling_median']); ex.append(G['sharing_exponent'])
                        sep_c.append(G['pool_coupling_ci90_high'] < 0); sep_e.append(G['sharing_ci90_high'] < 0)
                    cp, ex = np.array(cp, float), np.array(ex, float)
                    rows.append(dict(module=module, frame_interval=dt, sigma=sig, n_cells=n, replicates=REP5, coupling_median=float(np.nanmedian(cp)), coupling_q05=float(np.nanquantile(cp, 0.05)),
                                     coupling_q95=float(np.nanquantile(cp, 0.95)), coupling_interval_below_zero=float(np.mean(sep_c)), exponent_median=float(np.nanmedian(ex)),
                                     exponent_q05=float(np.nanquantile(ex, 0.05)), exponent_q95=float(np.nanquantile(ex, 0.95)), exponent_interval_below_zero=float(np.mean(sep_e))))
            log('  %s, frame interval %g done' % (module, dt))
    R = pd.DataFrame(rows); R['data_kind'] = 'in_silico'; R['causal_use'] = 'resolution of a shared pool; conditional on the rung-5 model and the twin'
    return R


# ------------------------------------------------------------------ rung 6: a tissue whose territories tile, at what design
PARAMS6 = dict(m=4, spacing=30.0, tips=3, k=0.05, D=1.0, r0=10.0, r_c=12.0)
DESIGN6 = dict(frame_interval=[1.0, 2.0], sigma=[0.0, 0.3], n_fields=[1, 2, 4])
POOL6, REP6 = 24, 100


DESIGN6_TIPS = dict(frame_interval=[2.0], sigma=[0.3], n_fields=[1, 2, 4])


def simulate6(out, f_r, n_out=481, seed=666, tips=None, pool=None):
    pj = os.path.join(out, 'params6_%g.json' % f_r)
    json.dump(dict(dict(PARAMS6, **model('tissue')), f_r=f_r, tips=tips or PARAMS6['tips'], n_fields=pool or POOL6, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    d = os.path.join(out, 'tissue_%g' % f_r)
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'tissue', d, pj], capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(d)


def _red(C, fields):
    v = C[C['subject_id'].isin(fields)]['neighbour_redundancy'].dropna().to_numpy()
    m = np.sort(np.median(v[core.boot_indices(len(v), 6)], axis=1))
    return float(np.median(v)), core.qtl(m, 0.05), core.qtl(m, 0.95)


def curves6(design=DESIGN6, log=print, tips=None, pool=None):
    """Neighbour redundancy of data sets of n fields (16 cells each, 27 in space): a tiling tissue against an independent one, and two independent
    data sets against each other (the false call)."""
    from . import tissue as ts
    tmp = tempfile.mkdtemp(prefix='nav_sim6_'); rng = np.random.default_rng(6060); rows = []
    fine = {mod: simulate6(tmp, fr, tips=tips, pool=pool) for mod, fr in (('tiling', 2.0), ('independent', 0.0))}
    for dt in design['frame_interval']:
        k = int(round(dt / H))
        for si, sig in enumerate(design['sigma']):
            C = {mod: ts.run(twin.observe(ds, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=6000 + si)))['cells'] for mod, ds in fine.items()}
            F = {mod: sorted(c['subject_id'].unique()) for mod, c in C.items()}
            for n in design['n_fields']:
                til, ind, hit, false = [], [], [], []
                for _ in range(REP6):
                    a = [F['tiling'][i] for i in rng.choice(len(F['tiling']), n, replace=False)]
                    pick = rng.choice(len(F['independent']), 2 * n, replace=False); b = [F['independent'][i] for i in pick[:n]]; c = [F['independent'][i] for i in pick[n:]]
                    ra, rb, rc = _red(C['tiling'], a), _red(C['independent'], b), _red(C['independent'], c)
                    til.append(ra[0]); ind.append(rb[0]); hit.append(ra[2] < rb[1]); false.append(rc[2] < rb[1] or rb[2] < rc[1])
                til, ind = np.array(til), np.array(ind)
                rows.append(dict(frame_interval=dt, sigma=sig, n_fields=n, n_cells=n * dict(PARAMS6, **model('tissue'))['m'] ** model_dim(), replicates=REP6,
                                 tiling_median=float(np.median(til)), tiling_q05=float(np.quantile(til, 0.05)), tiling_q95=float(np.quantile(til, 0.95)),
                                 independent_median=float(np.median(ind)), independent_q05=float(np.quantile(ind, 0.05)), independent_q95=float(np.quantile(ind, 0.95)),
                                 tiling_called=float(np.mean(hit)), false_call=float(np.mean(false))))
            log('  frame interval %g, marking error %g done' % (dt, sig))
    R = pd.DataFrame(rows); R['data_kind'] = 'in_silico'; R['causal_use'] = 'resolution of tiling against independent territories; conditional on the rung-6 model and the twin'
    return R


def curves6_tips(tips=(10, 30), log=print):
    """The same study with more tips per cell, at 2 min and a marking error of 0.3: in space three tips per cell almost never enter
    a grid cell that a neighbour visited, and the overlap is 0 with and without avoidance. Eight simulated fields of each kind."""
    out = []
    for n in tips:
        R = curves6(DESIGN6_TIPS, log=log, tips=n, pool=8); R.insert(0, 'tips_per_cell', n); out.append(R)
    return pd.concat(out, ignore_index=True)


# ------------------------------------------------------------------ rung 7: filaments, coarse-graining and the emulator
PARAMS7 = dict(delta=0.0027, kon=600.0, koff=10.0, kT=4.1, v_r=1.2, r_base=5.0, burn_in=60.0)
DESIGN7 = dict(frame_interval=[1.0, 2.0], sigma=[0.0, 0.3], n_tips=[20, 50])
TRAIN7 = dict(nu=[0.4, 0.8, 1.6, 3.2, 5.0], kc=[0.08, 0.2, 0.5, 1.0, 1.6], F=[0.7, 2.0, 5.0, 10.0])
TEST7, TIPS7, TRAIN_TIPS7 = 80, 50, 30                                    # held-out sets 1 to 40 calibrate the intervals, 41 to 80 evaluate them


def simulate7(out, name, sets, n_tips, seed, n_out=481):
    pj = os.path.join(out, 'params7_%s.json' % name)
    json.dump(dict(PARAMS7, **model(), sets=[list(map(float, s)) for s in sets], n_tips=n_tips, n_out=n_out, h=H, seed=seed), open(pj, 'w', encoding='utf-8', newline='\n'))
    d = os.path.join(out, 'fil_%s' % name)
    r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_simulator.jl'), 'filaments', d, pj], capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    return core.read_dataset(d)


def _observe7(job):
    """Track metrics of the training and test simulations through the twin of one design (a worker of curves7)."""
    from . import filaments as fl
    dtr, dte, dt, si, sig = job; allk = fl.SETS['rates_and_phases']
    tw = dict(frame_step=int(round(dt / H)), sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=7000 + si)
    return [fl.rows(core.compute(twin.observe(d, tw), summaries=False)['track_metrics_long'], allk) for d in (dtr, dte)]


def _intervals7(job):
    """The emulator of one design and summary set and its raw intervals over the test sets (a worker of curves7)."""
    from . import filaments as fl
    Ttr, Tte, train, test, picks, n_tips, dt, sig, sname, keys = job
    rows = [(np.log([nu, kc, F]), fl.summaries(Ttr[Ttr['subject_id'] == 'P%03d' % (j + 1)], keys)) for j, (nu, kc, F) in enumerate(train)]
    em = fl.fit(rows); em.update(frame_interval=dt, sigma=sig, summary_set=sname, summaries=keys); raw = []
    for j, (nu, kc, F) in enumerate(test):
        tids, V = fl.track_values(Tte[Tte['subject_id'] == 'P%03d' % (j + 1)], keys)
        for n in n_tips:
            raw.append((j, n, (nu, kc, F), fl.interval(em, V, picks[(j, n)], core.boot_indices(n, 8)[:100], 70000 + 1000 * j + n)))
    return em, raw


def curves7(design=DESIGN7, log=print, jobs=4):
    """Coarse-graining check and emulator recovery for rung 7. Returns (coarse table, recovery table, emulators). The designs run
    in `jobs` processes; every random draw is fixed beforehand, so the result does not depend on their number."""
    from concurrent.futures import ProcessPoolExecutor
    from . import filaments as fl
    tmp = tempfile.mkdtemp(prefix='nav_sim7_'); rng = np.random.default_rng(7070)
    train = list(itertools.product(TRAIN7['nu'], TRAIN7['kc'], TRAIN7['F']))
    test = [tuple(np.exp(rng.uniform(np.log(lo), np.log(hi))) for lo, hi in ((0.5, 4.5), (0.1, 1.4), (1.0, 8.0))) for _ in range(TEST7)]
    dtr = simulate7(tmp, 'train', train, TRAIN_TIPS7, 777); dte = simulate7(tmp, 'test', test, TIPS7, 778); log('  simulations done')
    coarse, rec, ems = [], [], []
    D = [(dt, si, sig) for dt in design['frame_interval'] for si, sig in enumerate(design['sigma'])]
    with ProcessPoolExecutor(jobs) as pool:
        obs = list(pool.map(_observe7, [(dtr, dte, dt, si, sig) for dt, si, sig in D])); log('  twins and metrics done')
        todo = []
        for (dt, si, sig), (Ttr, Tte) in zip(D, obs):
            for j, (nu, kc, F) in enumerate(train):
                y = fl.summaries(Ttr[Ttr['subject_id'] == 'P%03d' % (j + 1)]); p = fl.predict(nu, kc, F)
                coarse.append(dict(frame_interval=dt, sigma=sig, nucleation_rate=nu, capping_rate=kc, load_force=F,
                                   **{'predicted_' + m: p[m] for m in p}, **{'measured_' + m.split('.')[1]: float(np.exp(y[i]) - fl.FLOOR) for i, m in enumerate(fl.SUMMARIES)}))
            nt = [Tte.loc[Tte['subject_id'] == 'P%03d' % (j + 1), 'track_id'].nunique() for j in range(len(test))]
            picks = {(j, n): rng.choice(nt[j], n, replace=False) for j in range(len(test)) for n in design['n_tips']}
            for sname, keys in fl.SETS.items():         # the same tips, resamples and residual draws for both summary sets
                todo.append((Ttr, Tte, train, test, picks, design['n_tips'], dt, sig, sname, keys))
        for em, raw in pool.map(_intervals7, todo):
            dt, sig, sname = em['frame_interval'], em['sigma'], em['summary_set']; ems.append(em)
            ncal = TEST7 // 2; cal = {}
            for i, name in enumerate(fl.PARAMS):
                cal[name] = fl.conformal_factor([abs(np.log(iv['estimate'][i] / tr[i])) / iv[name]['half'] for j, n, tr, iv in raw if j < ncal])
            em['calibration'] = cal; em['calibration_sets'] = ncal; em['calibration_level'] = fl.LEVEL
            for j, n, tr, iv in raw:
                row = dict(frame_interval=dt, sigma=sig, summary_set=sname, n_tips=n, test_set=j + 1, split='calibration' if j < ncal else 'evaluation')
                for i, name in enumerate(fl.PARAMS):
                    true, est = tr[i], float(iv['estimate'][i]); lo, hi = fl.calibrated(est, iv[name]['half'], cal[name])
                    row.update({name + '_true': true, name + '_estimate': est, name + '_log_error': float(np.log(est / true)),
                                name + '_covered_bootstrap': bool(iv[name]['boot'][0] <= true <= iv[name]['boot'][1]),
                                name + '_covered_residual': bool(iv[name]['resid'][0] <= true <= iv[name]['resid'][1]),
                                name + '_ci90_low': lo, name + '_ci90_high': hi, name + '_calibration_factor': cal[name], name + '_covered': bool(lo <= true <= hi)})
                rec.append(row)
            em['calibration_width'] = fl.calibration_width([r_ for r_ in rec[-len(raw):] if r_['split'] == 'calibration'])
            log('  frame interval %g, marking error %g, %s done' % (dt, sig, sname))
    C = pd.DataFrame(coarse); R = pd.DataFrame(rec)
    for X in (C, R):
        X['data_kind'] = 'in_silico'; X['causal_use'] = 'conditional on the rung-7 model (Brownian ratchet, Poisson filament number), its emulator and the twin'
    return C, R, dict(fixed=PARAMS7, summaries=fl.SUMMARIES, summary_sets=fl.SETS, default_summary_set=fl.DEFAULT_SET, floor=fl.FLOOR, designs=ems)
