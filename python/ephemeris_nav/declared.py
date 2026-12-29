"""Cards that need a target or a margin declared by the user: acquisition.declared, with no default.

  target_radius       {reference: radius}: first passage time of each track, capture probability of a group
  detection_radius    radius at which a tip finds a target: detection time of a cell in its own territory
  equivalence_margin  {hedges_g: margin} and / or {metric: margin in its own unit}, with equivalence_reason, the ground for the margin
Nothing is computed for what is not declared. Ports: r/ephemerisnav/R/declared.R and julia/EphemerisNav/src/declared.jl (conformance).
"""
import math

import numpy as np
import pandas as pd

from . import core, space

NAN = float('nan')
CAUSAL = 'conditional on the declared %s'


def km_median(t, seen):
    """Median of the Kaplan-Meier curve; NaN when the curve stays above one half."""
    s = 1.0
    for v in sorted({a for a, e in zip(t, seen) if e}):
        s *= 1 - sum(1 for a, e in zip(t, seen) if e and a == v) / sum(1 for a in t if a >= v)
        if s <= 0.5 + 1e-12:
            return v
    return NAN


def hull_vertices(p):
    """Vertices of the convex hull, counter-clockwise."""
    p = sorted(set(map(tuple, p))); cr = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]); out = []
    for seq in (p, p[::-1]):
        h = []
        for q in seq:
            while len(h) >= 2 and cr(h[-2], h[-1], q) <= 0:
                h.pop()
            h.append(q)
        out += h[:-1]
    return out


def detection(f, xy, a, dt):
    """Targets on a lattice of side a / 2 inside the convex hull of the marks: restricted mean time to the first mark within a (a target
    never reached counts the whole epoch), the share found, and the number of targets."""
    if xy.shape[1] == 3:
        return detection3(f, xy, a, dt)
    V = hull_vertices(xy); h = a / 2; t = (f - f.min()) * dt; end = float(t.max())
    if len(V) < 3 or end <= 0:
        return NAN, NAN, 0
    g = [(np.arange(math.floor(xy[:, k].min() / h), math.floor(xy[:, k].max() / h) + 1) + 0.5) * h for k in (0, 1)]
    X, Y = [v.ravel() for v in np.meshgrid(*g, indexing='ij')]; ok = np.ones(len(X), bool)
    for i in range(len(V)):
        p, q = V[i], V[(i + 1) % len(V)]; ok &= (q[0] - p[0]) * (Y - p[1]) - (q[1] - p[1]) * (X - p[0]) >= -1e-9
    X, Y = X[ok], Y[ok]
    if len(X) < 10:
        return NAN, NAN, len(X)
    best = np.full(len(X), np.inf)
    for s, (x, y) in zip(t, xy):
        near = (X - x) ** 2 + (Y - y) ** 2 <= a * a + 1e-9; best[near] = np.minimum(best[near], s)
    return float(np.minimum(best, end).mean()), float(np.isfinite(best).mean()), len(X)


def detection3(f, p, a, dt):
    """detection in space: a cubic lattice of side a / 2 in the volume of the hull, and a target is found within a ball of radius a."""
    H = space.hull3(p); h = a / 2; t = (f - f.min()) * dt; end = float(t.max())
    if H['N'] is None or end <= 0:
        return NAN, NAN, 0
    g = [(np.arange(math.floor(p[:, k].min() / h), math.floor(p[:, k].max() / h) + 1) + 0.5) * h for k in (0, 1, 2)]; T = []
    for x in g[0]:                                  # plane by plane: a large volume does not have to fit in memory
        G = np.column_stack([np.full(len(g[1]) * len(g[2]), x), np.repeat(g[1], len(g[2])), np.tile(g[2], len(g[1]))]); T.append(G[(G @ H['N'].T - H['c']).max(axis=1) <= 1e-9])
    T = np.vstack(T)
    if len(T) < 10:
        return NAN, NAN, len(T)
    best = np.full(len(T), np.inf)
    for s, q in zip(t, p):
        near = ((T - q) ** 2).sum(axis=1) <= a * a + 1e-9; best[near] = np.minimum(best[near], s)
    return float(np.minimum(best, end).mean()), float(np.isfinite(best).mean()), len(T)


def equivalence(C, acq):
    """Two one-sided tests at the 5% level read from the 90% interval of each contrast against the declared margin."""
    D = acq.get('declared') or {}; m = D.get('equivalence_margin') or {}; rows = []
    if not m or not len(C):
        return pd.DataFrame()
    for r in C.itertuples():
        for scale, mg, v, lo, hi in (('hedges_g', m.get('hedges_g'), r.hedges_g, r.g_ci90_low, r.g_ci90_high), ('difference', m.get(r.metric), r.difference, r.difference_ci90_low, r.difference_ci90_high)):
            if mg is None or math.isnan(v) or math.isnan(lo) or math.isnan(hi):
                continue
            inside, beyond = lo > -mg and hi < mg, lo > mg or hi < -mg
            rows.append(dict(contrast=r.contrast, epoch=r.epoch, reference=r.reference, metric=r.metric, unit_of_inference=r.unit_of_inference, scale=scale, margin=float(mg), estimate=float(v), ci90_low=float(lo), ci90_high=float(hi),
                             inside=int(inside), beyond=int(beyond), reading='equivalent within the margin' if inside else ('beyond the margin' if beyond else 'not separated at this size'),
                             reason=str(D.get('equivalence_reason') or 'no reason declared'), data_kind=r.data_kind))
    return pd.DataFrame(rows)


def run(ds, res):
    A = ds['acq']; D = A.get('declared') or {}; R = res['steps_reference']; dt = float(A['frame_interval']); L, T = A['length_unit'], A['time_unit']; kind = A.get('data_kind', 'empirical')
    out = dict(tracks=pd.DataFrame(), units=pd.DataFrame(), groups=pd.DataFrame(), equivalence=equivalence(res['contrasts'], A))
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]; sg = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    tips = ds['tracks'][(ds['tracks']['role'] == 'tip') & ds['tracks']['subject_id'].isin(sg)]; ts = dict(zip(tips['track_id'], tips['subject_id'])); tu = dict(zip(tips['track_id'], tips['unit_id'])); G = []

    def grp(g, ep, ref, metric, v, ci, unit, n, of, cause):
        G.append(dict(group=g, epoch=ep, reference=ref, metric=metric, value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), unit=unit, n=int(n), n_of=of, data_kind=kind, causal_use=cause))
    rad = D.get('target_radius') or {}; rows = []
    if rad and len(R):
        for (t, ep, ref), z in R[R['reference'].isin(list(rad)) & R['track_id'].isin(ts)].groupby(['track_id', 'epoch', 'reference'], sort=True):
            r = float(rad[ref]); d = dict(zip(z['frame0'], z['range0'])); d.update(zip(z['frame0'] + 1, z['range1'])); f = sorted(d); hit = [k for k in f if d[k] <= r + 1e-9]
            st = 'inside at start' if hit and hit[0] == f[0] else ('captured' if hit else 'censored')
            rows.append(dict(track_id=t, epoch=ep, reference=ref, target_radius=r, first_passage_time=(hit[0] - f[0]) * dt if st == 'captured' else NAN, follow_up=(f[-1] - f[0]) * dt, status=st, unit=T,
                             group=sg[ts[t]], subject_id=ts[t], unit_id=tu[t], data_kind=kind))
        out['tracks'] = P = pd.DataFrame(rows)
        for (g, ep, ref), z in (P.groupby(['group', 'epoch', 'reference'], sort=True) if len(P) else []):
            z = z[z['status'] != 'inside at start']; e = (z['status'] == 'captured').to_numpy(); t = np.where(e, z['first_passage_time'], z['follow_up'])
            grp(g, ep, ref, 'n6.capture_probability', e.mean() if len(e) else NAN, core.boot_ci(np.sort(e.astype(float))), '1', len(e), 'tracks', CAUSAL % 'target radius')
            grp(g, ep, ref, 'n6.first_passage_time.median', km_median(t, e), (NAN, NAN), T, len(e), 'tracks', CAUSAL % 'target radius')
    if D.get('detection_radius') is not None:
        a = float(D['detection_radius']); O = ds['obs'][ds['obs']['track_id'].isin(ts)]; rows = []
        for u, z in O.groupby('unit_id', sort=True):
            s = z['subject_id'].iloc[0]
            for ep, lo, hi in core.epochs_for(ds, s, ds['obs']['frame']):
                q = z[(z['frame'] >= lo) & (z['frame'] <= hi)]
                if len(q) < 3:
                    continue
                m, sh, n = detection(q['frame'].to_numpy(), q[space.axes(ds)].to_numpy(float), a, dt)
                rows.append(dict(unit_id=u, epoch=ep, detection_radius=a, detection_time=m, share_found=sh, targets=n, follow_up=float((q['frame'].max() - q['frame'].min()) * dt), unit=T, group=sg[s], subject_id=s, data_kind=kind))
        out['units'] = P = pd.DataFrame(rows)
        for (g, ep), z in (P.groupby(['group', 'epoch'], sort=True) if len(P) else []):
            for m, c, un in (('n18.detection_time.restricted_mean', 'detection_time', T), ('n18.detection_time.share_found', 'share_found', '1')):
                v = np.sort(z[c].dropna().to_numpy()); grp(g, ep, '', m, v.mean() if len(v) else NAN, core.boot_ci(v), un, len(v), 'units', CAUSAL % 'detection radius')
    out['groups'] = pd.DataFrame(G)
    return out
