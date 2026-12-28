"""The response of the tips to the event (rung 4): onset, cue diffusivity (N10) and adaptation (N12), from the range to the lesion.

Per tip, after the event: the approach A(t) = d(start) - d(t) to the lesion, its maximum A_max, the onset (time after the event
at which A first reaches HALF of A_max) and the adaptation index (1 - late approach rate / peak approach rate, the peak taken over
sliding windows of WINDOW minutes and the late rate over the last window, both on the part of the approach before the tip enters
the near field of the lesion, range <= D_NEAR or the declared response_near_radius). Tips whose A_max stays below A_MIN are
unresponsive and carry no onset.
Per group: cue_effective_diffusivity, D_cue = 1 / (6 b), b the least-squares slope of the onset on the squared starting range r0^2
over responsive tips (for an instantaneous point source in three dimensions the peak of the cue reaches range r at r^2 / (6 D));
the intercept is the delay of the module. The onset-distance exponent (slope of log onset on log r0) is 2 when the onset follows the
arrival of the peak and lower when a sensitive or saturating sensor fires on the rising edge of the cue: then D_cue is biased high. 90% intervals resample tips. The mapping from the cue to the onset passes through the
module, so D_cue is an effective diffusivity, conditional on onset tracking the arrival of the cue.
"""
import numpy as np
import pandas as pd

from . import core

HALF, A_MIN, WINDOW, D_NEAR = 0.5, 5.0, 10.0, 15.0


def per_track(SR, dt, d_near=D_NEAR):
    rows = []
    z = SR[(SR['reference'] == 'lesion') & (SR['epoch'] == 'post')].sort_values(['track_id', 'frame0'])
    for tid, g in z.groupby('track_id', sort=True):
        f = np.concatenate([g['frame0'].to_numpy(), [g['frame0'].iloc[-1] + 1]]).astype(float); d = np.concatenate([g['range0'].to_numpy(), [g['range1'].iloc[-1]]])
        if len(d) < 5:
            continue
        t = (f - f[0]) * dt; A = d[0] - d; amax = float(A.max())
        onset = float(t[np.argmax(A >= HALF * amax)]) if amax >= A_MIN else np.nan
        rise = float(t[np.argmax(A >= 0.9 * amax)] - t[np.argmax(A >= 0.1 * amax)]) if amax >= A_MIN else np.nan      # n12.rise_time: 10% to 90% of the largest approach
        # adaptation: only the part of the approach before the tip enters the near field of the lesion (range <= d_near), so that a
        # tip that stops because it has arrived does not count as adapted
        near = np.where(d <= d_near)[0]; cut = int(near[0]) + 1 if len(near) else len(d)
        Af, tf = A[:cut], t[:cut]; w = int(round(WINDOW / dt))
        rate = np.array([(Af[i + w] - Af[i]) / (tf[i + w] - tf[i]) for i in range(len(Af) - w)]) if len(Af) > w else np.array([])
        ai = float(1 - rate[-1] / rate.max()) if len(rate) >= 2 and rate.max() > 0 else np.nan
        rows.append(dict(track_id=tid, r0=float(d[0]), max_approach=amax, onset=onset, rise_time=rise, adaptation_index=ai, responsive=bool(amax >= A_MIN), reached_near_field=bool(len(near))))
    return pd.DataFrame(rows)


def diffusivity(T, rng_stream=3):
    """D_cue = 1 / (6 b) from onset against r0^2 over responsive tips, with a 90% interval resampling tips."""
    z = T[T['responsive'] & T['onset'].notna()]
    if len(z) < 5:
        return dict(n=int(len(z)), D_cue=np.nan, ci90=[np.nan, np.nan], delay=np.nan, gamma=np.nan)
    x = z['r0'].to_numpy() ** 2; y = z['onset'].to_numpy()
    def fit(xx, yy):
        xc = xx - xx.mean(); b = float((xc * (yy - yy.mean())).sum() / (xc * xc).sum()) if (xc * xc).sum() > 0 else np.nan
        return b, float(yy.mean() - b * xx.mean())
    b, a = fit(x, y)
    g_, _ = fit(np.log(z['r0'].to_numpy()), np.log(np.maximum(y, 1e-9)))     # onset-distance exponent: 2 when onset follows the arrival of the peak
    B = core.boot_indices(len(z), rng_stream); Db = []
    for row in B:
        bb, _ = fit(x[row], y[row]); Db.append(1 / (6 * bb) if bb > 0 else np.nan)
    Db = np.sort(np.array([v for v in Db if np.isfinite(v)]))
    return dict(n=int(len(z)), D_cue=1 / (6 * b) if b > 0 else np.nan, ci90=[core.qtl(Db, 0.05), core.qtl(Db, 0.95)] if len(Db) else [np.nan, np.nan], delay=a, slope=b, gamma=g_)


def run(ds, res):
    SR = res['steps_reference']
    if not len(SR) or not ((SR['reference'] == 'lesion') & (SR['epoch'] == 'post')).any():
        return {}
    dt = float(ds['acq']['frame_interval'])
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    tips = ds['tracks'][ds['tracks']['role'] == 'tip'][['track_id', 'subject_id', 'unit_id']].merge(ds['subjects'][['subject_id', gcol]], on='subject_id')
    dn = float(ds['acq']['response_near_radius']) if ds['acq'].get('response_near_radius') is not None else D_NEAR
    T = per_track(SR, dt, dn)
    if not len(T):                                 # no tip with five marks after the event
        return {}
    T = T.merge(tips.rename(columns={gcol: 'group'}), on='track_id')
    kind = ds['acq'].get('data_kind', 'empirical'); T['data_kind'] = kind
    G = []
    for g, z in T.groupby('group', sort=True):
        r = diffusivity(z)
        G.append(dict(group=g, epoch='post', reference='lesion', n_responsive=r['n'], n_tips=int(len(z)), D_cue=r['D_cue'], D_cue_ci90_low=r['ci90'][0], D_cue_ci90_high=r['ci90'][1],
                      delay=r['delay'], onset_distance_exponent=r['gamma'], median_adaptation_index=float(z['adaptation_index'].median()) if z['adaptation_index'].notna().any() else np.nan, data_kind=kind,
                      causal_use='effective cue diffusivity, conditional on onset tracking the arrival of a cue from a point source'))
    L = []
    for r in T.itertuples():
        for m, v, u in (('n12.onset_half_approach', r.onset, ds['acq']['time_unit']), ('n12.rise_time', r.rise_time, ds['acq']['time_unit']), ('n12.adaptation_index', r.adaptation_index, '1'), ('n12.max_approach', r.max_approach, ds['acq']['length_unit'])):
            L.append(dict(dataset_id=ds['acq'].get('dataset_id', ''), subject_id=r.subject_id, unit_id=r.unit_id, track_id=r.track_id, epoch='post', reference='lesion',
                          metric=m, value=v, unit=u, n_steps=0, data_kind=kind))
    return dict(tracks=T, groups=pd.DataFrame(G), long=pd.DataFrame(L))
