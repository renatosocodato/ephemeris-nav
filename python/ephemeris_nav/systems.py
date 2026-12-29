"""Cards of control, search and coverage. Ports: r/ephemerisnav/R/systems.R, julia/EphemerisNav/src/systems.jl (conformance).

system_groups   response of the approach speed to the event read as a linear time-invariant system (gain, bandwidth, delay, adaptation), margins
                of the delayed feedback on the range to the lesion, and the pauses of an intermittent search: one value per group and epoch
system_curves   transfer function against frequency; best share of time paused against the detection rate
system_units    holes of the area visited by the tips of a unit, from the persistence of the union of discs around the marks
system_holes    the persistence diagram: radius at which each hole appears and is filled
"""
import math

import numpy as np
import pandas as pd

from . import core, space

NAN = float('nan'); LATTICE = 80; NBOOT = 200
DELAYS, FAST, SLOW = range(0, 11), (0.5, 1, 2, 4, 8), (2, 4, 8, 16)             # in frames; the slow time in multiples of the fast one
LTI = 'a linear time-invariant response to a step of the stimulus at the event'
LOOP = 'a proportional feedback on the range with one delay'
SEARCH = 'an intermittent search that detects only while paused, each pause at a new place'


def basis(n):
    """Step responses sampled at the middle of each step, one pair per (delay, fast, slow): 1 - exp(-t/T1) and exp(-t/T2) - exp(-t/T1)."""
    out = []; t = np.arange(n) + 0.5
    for d in DELAYS:
        u = np.maximum(t - d, 0.0)
        for a in FAST:
            for r in SLOW:
                A = np.column_stack([1 - np.exp(-u / a), np.exp(-u / (a * r)) - np.exp(-u / a)]); out.append((d, float(a), float(a * r), A, np.linalg.inv(A.T @ A) @ A.T))
    return out


def lti(y, B, dt):
    """Best pair of the basis: steady gain, delay, bandwidth, steady share of the peak and adaptation time."""
    yy = float((y ** 2).sum()); best = None
    for d, a, b, A, P in B:
        c = P @ y; r = float(((y - A @ c) ** 2).sum())
        if best is None or r < best[0] - 1e-9 * yy:
            best = (r, d, a, b, c, A)
    _, d, a, b, (g, k), A = best; f = 10 ** (-4 + 0.01 * np.arange(401)); s = 2j * math.pi * f; H = np.abs(g / (1 + s * a) + k * (s * b / (1 + s * b) - s * a / (1 + s * a)))
    top = H.max(); i = np.flatnonzero(H >= top / math.sqrt(2)); i = int(i[-1]) if len(i) else 0; bw = NAN
    if i < 400 and top > 0:
        h = (H[i] - top / math.sqrt(2)) / (H[i] - H[i + 1]); bw = 10 ** (-4 + 0.01 * (i + h)) / dt; bw = bw if f[i] <= 0.5 else NAN
    y = A @ np.array([g, k]); pk = y[int(np.argmax(np.abs(y)))]
    return g, abs(g), bw, d * dt, g / pk if abs(pk) > core.EPS_ZERO else NAN, b * dt


def loop(D, Y):
    """Rate of the range on the range l steps earlier, l the lag of 1 to 5 steps with the least residual. D has one column per lag."""
    best = None
    for l in range(D.shape[1]):
        x = D[:, l]; a = x - x.mean(); s = float((a ** 2).sum())
        if s <= core.EPS2:
            continue
        k = -float((a * Y).sum()) / s; r = float(((Y - Y.mean() + k * a) ** 2).sum())
        if best is None or r < best[0] - 1e-9 * abs(best[0]):
            best = (r, k, l + 1)
    return (NAN, NAN) if best is None else best[1:]


def holes(P):
    """Connecting radius and holes of the union of discs around the marks P. The connecting radius is half the longest edge of the minimum
    spanning tree; a hole is a local maximum of the distance to the nearest mark, read on a lattice of 80 cells along the longer side."""
    P = np.unique(P, axis=0); n = len(P)
    if n < 3:
        return NAN, NAN, []
    d = space.norm(P - P[0]); on = np.zeros(n, bool); on[0] = True; d[0] = np.inf; far = 0.0
    for _ in range(n - 1):
        j = int(np.argmin(d)); far = max(far, float(d[j])); on[j] = True; d = np.minimum(d, space.norm(P - P[j])); d[on] = np.inf
    if P.shape[1] == 3:                             # in space: the balls become one piece; their holes are not followed
        return far / 2, NAN, []
    lo = P.min(axis=0); e = P.max(axis=0) - lo; h = float(e.max()) / LATTICE; nx, ny = [int(math.ceil(v / h - 1e-9)) + 1 for v in e]
    D = np.full(nx * ny, np.inf); X = lo[0] + h * np.repeat(np.arange(nx), ny); Y = lo[1] + h * np.tile(np.arange(ny), nx)
    for x, y in P:
        D = np.minimum(D, (X - x) ** 2 + (Y - y) ** 2)
    D = np.sqrt(D); o = np.argsort(-D, kind='stable'); par = [-1] * (nx * ny + 1); top = list(D) + [np.inf]; out = nx * ny; par[out] = out; H = []

    def find(i):
        while par[i] != i:
            par[i] = par[par[i]]; i = par[i]
        return i
    for i in o.tolist():
        a, b = divmod(i, ny); par[i] = i; nb = [(a + u) * ny + b + v for u in (-1, 0, 1) for v in (-1, 0, 1) if (u or v) and 0 <= a + u < nx and 0 <= b + v < ny]
        if a in (0, nx - 1) or b in (0, ny - 1):
            nb.append(out)
        for j in nb:
            if par[j] < 0:
                continue
            p, q = find(i), find(j)
            if p == q:
                continue
            if top[p] > top[q]:
                p, q = q, p
            if top[p] - D[i] > 2 * h:
                H.append((float(D[i]), float(top[p])))
            par[p] = q
    return far / 2, h, sorted(H, key=lambda v: (-round(v[1] - v[0], 6), round(v[0], 6)))


def run(ds, res):
    A = ds['acq']; AX = space.axes(ds); d3 = len(AX) == 3; S, R = res['steps'], res['steps_reference']
    if not len(S):
        return {}
    dt = float(A['frame_interval']); L, T = A['length_unit'], A['time_unit']; kind = A.get('data_kind', 'empirical')
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]; sg = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    tp = ds['tracks'][(ds['tracks']['role'] == 'tip') & ds['tracks']['subject_id'].isin(sg)]; ts = dict(zip(tp['track_id'], tp['subject_id'])); tu = dict(zip(tp['track_id'], tp['unit_id'])); tg = {t: sg[s] for t, s in ts.items()}
    G, C, U, Hs = [], [], [], []; none = (NAN, NAN)

    def grp(g, ep, ref, m, v, ci, unit, n, of, cause):
        ci = none if math.isnan(v) else ci; G.append(dict(group=g, epoch=ep, reference=ref, metric=m, value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), unit=unit, n=int(n), n_of=of, data_kind=kind, causal_use='conditional on ' + cause))

    def crv(m, g, ep, lag, x, v, ci, xu, u, n, cause):
        C.append(dict(metric=m, group=g, epoch=ep, lag=int(lag), x=float(x), value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), x_unit=xu, unit=u, n=int(n), data_kind=kind, causal_use='conditional on ' + cause))

    def ci(b):
        b = np.sort(b[np.isfinite(b)]); return (core.qtl(b, 0.05), core.qtl(b, 0.95)) if len(b) else none
    S = S[S['track_id'].isin(tg)].copy(); S['group'] = S['track_id'].map(tg)
    for (g, ep), z in S.groupby(['group', 'epoch'], sort=True):                                                        # pauses as a search
        z = z.sort_values(['track_id', 'frame0']); p = (z['planar_speed'].to_numpy() == 0); f = z['frame0'].to_numpy(); t = z['track_id'].to_numpy(); nx = (t[1:] == t[:-1]) & (f[1:] == f[:-1] + 1); e = int((nx & ~p[:-1] & p[1:]).sum()); n = len(p)
        sh = p.mean(); run_ = (~p).sum() * dt / e if e else NAN; grp(g, ep, '', 'n18.optimal_pause_fraction.observed', sh, none, '1', n, 'steps', SEARCH); grp(g, ep, '', 'n18.optimal_pause_fraction.mean_run', run_, none, T, n, 'steps', SEARCH)
        grp(g, ep, '', 'n18.optimal_pause_fraction.detection_rate_if_best', ((1 - sh) / sh) ** 2 / run_ if e and sh > 0 else NAN, none, '1/' + T, n, 'steps', SEARCH)
        if e:
            for i in range(13):
                k = 10 ** (-1.5 + 0.25 * i) / dt; crv('n18.optimal_pause_fraction', g, ep, i, k, 1 / (1 + math.sqrt(k * run_)), none, '1/' + T, '1', n, SEARCH)
    if len(R):
        R = R[R['track_id'].isin(tg) & (R['reference'] == 'lesion') & (R['epoch'] == 'post')].copy(); R['group'] = R['track_id'].map(tg); O = ds['obs']; pos = {t: z.sort_values('frame', kind='stable') for t, z in O[O['track_id'].isin(tg)].groupby('track_id')}
        les = O[O['role'] == 'reference:lesion'].sort_values('frame', kind='stable').groupby('subject_id').first(); ev = {s: core.epochs_for(ds, s, O['frame']) for s in sg}; Bc = {}
        for g, z in R.groupby('group', sort=True):
            z = z.sort_values(['track_id', 'frame0']); tr, W = [], []; X, Y, own = [], [], []
            for t, q in z.groupby('track_id', sort=True):
                s = ts[t]; f0 = ev[s][1][1] if len(ev[s]) > 1 else None; f = q['frame0'].to_numpy(); r = q['range0'].to_numpy(float); v = q['range_rate'].to_numpy(float); at = dict(zip(f.tolist(), r))
                for a, b in zip(f.tolist(), v):
                    if all(a - l in at for l in range(1, 6)):
                        X.append([at[a - l] for l in range(1, 6)]); Y.append(b); own.append(t)
                if f0 is None or s not in les.index:
                    continue
                p = pos[t]; p = p[p['frame'] < f0]; h = space.norm(p[AX].to_numpy(float) - les.loc[s, AX].to_numpy(float)); pf = p['frame'].to_numpy(); k = np.flatnonzero(np.diff(pf) == 1)
                if len(k) >= 10:
                    tr.append(t); W.append((dict(zip((f - f0).tolist(), -v)), -float((h[k + 1] - h[k]).mean()) / dt))
            n = 0
            while W and 2 * sum(n in w for w, _ in W) >= len(W):                                                       # steps that half of the tracks still have
                n += 1
            if len(W) >= 5 and n >= 20:
                M = np.array([[w.get(i, NAN) - b for i in range(n)] for w, b in W]); ok = ~np.isnan(M); M0 = np.where(ok, M, 0.0); K = ok.astype(float); m = lambda ix: M0[ix].sum(axis=0) / np.maximum(K[ix].sum(axis=0), 1)
                B = Bc.setdefault(n, basis(n)); y = m(np.arange(len(M))); ix = core.boot_indices(len(M), 13)[:NBOOT]; e = lti(y, B, dt); yb = np.array([m(i) for i in ix]); b = np.array([lti(v, B, dt) for v in yb])
                for j, (nm, u) in enumerate((('n19.control_gain.signed', L + '/' + T), ('n19.control_gain', L + '/' + T), ('n19.bandwidth', '1/' + T), ('n19.response_delay', T), ('n19.integral_feedback_signature.steady_share', '1'), ('n19.integral_feedback_signature.adaptation_time', T))):
                    grp(g, 'post', 'lesion', nm, e[j], ci(b[:, j]), u, len(M), 'tracks', LTI)

                def H(v):                                                                                               # response to a unit impulse, then its transform
                    w = np.diff(np.concatenate([[0.0], v])); a = 2 * math.pi * np.outer(np.arange(1, n // 2 + 1), np.arange(n)) / n; return np.hypot(np.cos(a) @ w, np.sin(a) @ w), np.arctan2(-(np.sin(a) @ w), np.cos(a) @ w)
                h, ph = H(y); hb = np.array([H(v)[0] for v in yb])
                for i in range(n // 2):
                    crv('n19.transfer_function.magnitude', g, 'post', i + 1, (i + 1) / (n * dt), h[i], ci(hb[:, i]), '1/' + T, L + '/' + T, len(M), LTI); crv('n19.transfer_function.phase', g, 'post', i + 1, (i + 1) / (n * dt), ph[i] if h[i] > core.EPS_ZERO else NAN, none, '1/' + T, 'rad', len(M), LTI)
            us = sorted(set(own))
            if len(Y) >= 100 and len(us) >= 5:
                X, Y, own = np.array(X), np.array(Y), np.array([us.index(o) for o in own])

                def marg(k, l):
                    d = (l + 0.5) * dt; return k, d if not math.isnan(k) else NAN, math.pi / 2 - k * d if k > 0 else NAN, math.pi / (2 * k * d) if k > 0 else NAN
                rows = [np.flatnonzero(own == i) for i in range(len(us))]; e = marg(*loop(X, Y)); b = []
                for i in core.boot_indices(len(us), 14)[:NBOOT]:
                    j = np.concatenate([rows[a] for a in i]); b.append(marg(*loop(X[j], Y[j])))
                b = np.array(b)
                for j, (nm, u) in enumerate((('n19.stability_margin.loop_rate', '1/' + T), ('n19.stability_margin.loop_delay', T), ('n19.stability_margin.phase', 'rad'), ('n19.stability_margin.gain', '1'))):
                    grp(g, 'post', 'lesion', nm, e[j], ci(b[:, j]), u, len(us), 'tracks', LOOP)
    O = ds['obs'][ds['obs']['track_id'].isin(tg)]; O = O.assign(u=O['track_id'].map(tu))                                # holes of the area visited
    for (s, u), z in O.groupby(['subject_id', 'u'], sort=True):
        for ep, a, b in core.epochs_for(ds, s, ds['obs']['frame']):
            q = z[(z['frame'] >= a) & (z['frame'] <= b)]; r, h, H = holes(q[AX].to_numpy(float))
            if math.isnan(r):
                continue
            for nm, v, un in (('connecting_radius', r, L),) if d3 else (('connecting_radius', r, L), ('holes', len(H), 'count'), ('largest_hole_radius', max([x[1] for x in H], default=0.0), L), ('largest_persistence', H[0][1] - H[0][0] if H else 0.0, L), ('total_persistence', sum(x[1] - x[0] for x in H), L), ('resolution', 2 * h, L)):
                U.append(dict(subject_id=s, unit_id=u, group=sg[s], epoch=ep, metric='n21.coverage_persistent_homology.' + nm, value=float(v), unit=un, n=len(q), data_kind=kind, causal_use='descriptive; balls of one radius around every mark' if d3 else 'descriptive; discs of one radius around every mark'))
            Hs += [dict(subject_id=s, unit_id=u, group=sg[s], epoch=ep, rank=i + 1, appears=x[0], filled=x[1], unit=L, data_kind=kind) for i, x in enumerate(H)]
    return dict(groups=pd.DataFrame(G), curves=pd.DataFrame(C), units=pd.DataFrame(U), holes=pd.DataFrame(Hs))
