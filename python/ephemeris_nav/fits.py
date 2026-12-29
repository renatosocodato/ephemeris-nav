"""Cards that fit a model of their own to the tracks. Ports: r/ephemerisnav/R/fits.R, julia/EphemerisNav/src/fits.jl (conformance).

fit_groups     hidden states of speed, walk classes, force law, decision, behavioural types: one value per group, epoch and reference
fit_curves     memory kernel (value against lag, 90% interval from resampled tracks) and transport between groups per coordinate
fit_tracks     per track: weights of the walk classes, displacement against the forecast from the pre-event segment, behavioural type
fit_steps      per frame: smoothed position and velocity; per step: probability of the fast state
Every fit runs a fixed number of iterations from fixed starting values, so the three languages follow the same path.
"""
import math

import numpy as np
import pandas as pd

from . import core, space
from .ensemble import FINGER

NAN = float('nan'); LAGS = 10
CLASSES = ('brownian', 'directed', 'confined', 'fractional', 'run_and_pause')
HURST = [0.05 * i for i in range(1, 20)]
TERMS = (('constant', lambda d: np.ones(len(d))), ('inverse', lambda d: 1 / d), ('linear', lambda d: d), ('exp20', lambda d: np.exp(-d / 20)), ('exp50', lambda d: np.exp(-d / 50)))
_CHOL = {}


def chains(f, y):
    """Cut a series at missing frames."""
    c = np.flatnonzero(np.diff(f) != 1) + 1
    return np.split(y, c)


def hmm(Y, K, iters=100):
    """Gaussian hidden Markov model of K states on chains Y (Baum-Welch, started at quantiles). Returns log likelihood, means, variances,
    transition matrix, and the state probabilities of every step."""
    n = np.array([len(y) for y in Y]); m, T = len(Y), n.max(); X = np.zeros((m, T)); M = np.arange(T)[None, :] < n[:, None]
    for i, y in enumerate(Y):
        X[i, :n[i]] = y
    a = np.sort(np.concatenate(Y)); var = float(a.var()); floor = 1e-3 * var; mu = np.array([core.qtl(a, (k + 0.5) / K) for k in range(K)]); v = np.full(K, var); P = np.full((K, K), 0.2 / max(K - 1, 1)); np.fill_diagonal(P, 0.8 if K > 1 else 1.0); p0 = np.full(K, 1 / K)
    for it in range(iters + 1):
        B = np.exp(-(X[:, :, None] - mu) ** 2 / (2 * v)) / np.sqrt(2 * math.pi * v) + 1e-300; B[~M] = 1.0
        al = np.zeros((m, T, K)); c = np.ones((m, T)); s = p0 * B[:, 0]; c[:, 0] = s.sum(axis=1); al[:, 0] = s / c[:, :1]
        for t in range(1, T):
            s = (al[:, t - 1] @ P) * B[:, t]; c[:, t] = s.sum(axis=1); al[:, t] = s / c[:, t:t + 1]
        ll = float(np.log(c[M]).sum()); be = np.ones((m, T, K)); xi = np.zeros((K, K))
        for t in range(T - 2, -1, -1):
            w = B[:, t + 1] * be[:, t + 1] / c[:, t + 1:t + 2]; on = M[:, t + 1]; be[on, t] = (w @ P.T)[on]; xi += (al[on, t].T @ w[on]) * P
        g = al * be; g = g / g.sum(axis=2, keepdims=True)
        if it == iters:
            break
        G = g[M]; x = X[M]; N = G.sum(axis=0) + 1e-12; mu = G.T @ x / N; v = np.maximum(np.array([float((G[:, k] * (x - mu[k]) ** 2).sum()) for k in range(K)]) / N, floor); p0 = g[:, 0].mean(axis=0); P = (xi + 1e-12) / (xi + 1e-12).sum(axis=1, keepdims=True)
    return ll, mu, v, P, [g[i, :n[i]] for i in range(m)]


def fgn_chol(n, H):
    k = (n, round(H, 2))
    if k not in _CHOL:
        i = np.arange(n + 1.0); r = 0.5 * ((i + 1) ** (2 * H) - 2 * i ** (2 * H) + np.abs(i - 1) ** (2 * H)); _CHOL[k] = np.linalg.cholesky(r[np.abs(np.subtract.outer(np.arange(n), np.arange(n)))])
    return _CHOL[k]


def walk_weights(xy, quantum):
    """BIC weights of the five classes for one gap-free path; likelihoods of the increments given the first position."""
    u = np.diff(xy, axis=0); n = len(u); q_ = xy.shape[1]; N = q_ * n; g = lambda ss, k: -0.5 * N * (math.log(2 * math.pi * ss / N) + 1); s0 = float((u ** 2).sum())
    if n < 20 or s0 <= 1e-12:
        return None
    ll = [(g(s0, 1), 1)]; d = u - u.mean(axis=0); ll.append((g(max(float((d ** 2).sum()), 1e-12 * s0), 1), 1 + q_))
    a, b = xy[:-1], xy[1:]; ac, bc = a - a.mean(axis=0), b - b.mean(axis=0); phi = min(max(float((ac * bc).sum() / (ac ** 2).sum()), 1e-6), 1 - 1e-6); ll.append((g(max(float(((bc - phi * ac) ** 2).sum()), 1e-12 * s0), 1), 2 + q_))
    best = -np.inf
    for H in HURST:
        C = fgn_chol(n, H); z = np.linalg.solve(C, u); best = max(best, g(float((z ** 2).sum()), 1) - q_ * float(np.log(np.diag(C)).sum()))
    ll.append((best, 2))
    r2 = (u ** 2).sum(axis=1); m = s0 / N; lo = max(quantum ** 2 / 12, 1e-4 * m); v1, v2, w = max(0.05 * m, lo), 1.5 * m, 0.3; f = lambda v: np.exp(-r2 / (2 * v)) / (2 * math.pi * v) ** (q_ / 2)
    for _ in range(200):
        p, q = w * f(v1), (1 - w) * f(v2); t = p / (p + q + 1e-300); st = float(t.sum()); w = min(max(st / n, 1e-6), 1 - 1e-6); v1 = max(float((t * r2).sum()) / (q_ * st + 1e-12), lo); v2 = max(float(((1 - t) * r2).sum()) / (q_ * (n - st) + 1e-12), lo)
    ll.append((float(np.log(w * f(v1) + (1 - w) * f(v2) + 1e-300).sum()), 3))
    b = np.array([-2 * l + k * math.log(N) for l, k in ll]); w = np.exp(-(b - b.min()) / 2)
    return w / w.sum()


def force_law(d, y):
    """Drift y of the range regressed on every set of one or two terms of the library; d is the range one step earlier, so the marking
    error of the step's own start does not enter both sides. Returns the sets with their BIC weights and coefficients."""
    n = len(y); out = [('none', [], n * math.log(float((y ** 2).sum()) / n))]; X = [f(d) for _, f in TERMS]
    for i in range(len(TERMS)):
        for j in range(i, len(TERMS)):
            A = np.column_stack([X[i]] if i == j else [X[i], X[j]]); s = np.sqrt((A ** 2).sum(axis=0))
            if not (s > 0).all():        # a term that is zero at every range of the data (a very distant reference)
                continue
            Q = A / s; G = Q.T @ Q
            if i != j and 1 - G[0, 1] ** 2 < 1e-8:
                continue
            c = np.linalg.solve(G, Q.T @ y); out.append((TERMS[i][0] if i == j else TERMS[i][0] + ' + ' + TERMS[j][0], list(c / s), n * math.log(max(float(((y - Q @ c) ** 2).sum()), 1e-12 * float((y ** 2).sum())) / n) + (1 if i == j else 2) * math.log(n)))
    b = np.array([o[2] for o in out]); w = np.exp(-(b - b.min()) / 2); w = w / w.sum()
    return [(o[0], o[1], float(v)) for o, v in zip(out, w)]


def wald(t):
    """Shifted first-passage (inverse Gaussian) fit: drift, bound (unit noise) and shift, the shift on a grid below the shortest time."""
    best = (-np.inf,)
    for k in range(50):
        s = 0.02 * k * t.min(); x = t - s; m = float(x.mean()); i = float((1 / x - 1 / m).mean())
        if i <= 1e-12:
            continue
        lam = 1 / i; ll = 0.5 * float(np.log(lam / (2 * math.pi * x ** 3)).sum()) - lam * float(((x - m) ** 2 / x).sum()) / (2 * m * m)
        if ll > best[0] + 1e-9:
            best = (ll, math.sqrt(lam) / m, math.sqrt(lam), s)
    return best[1:] if len(best) > 1 else (NAN, NAN, NAN)


def mixture(Z, K, iters=200):
    """Gaussian mixture with diagonal covariances, started at quantiles of the first coordinate."""
    n, p = Z.shape; o = np.argsort(Z[:, 0], kind='stable'); mu = np.array([Z[o[int((k + 0.5) * n / K)]] for k in range(K)]); V = np.tile(Z.var(axis=0), (K, 1)); fl = 0.05 * Z.var(axis=0); w = np.full(K, 1 / K)
    for it in range(iters + 1):
        L = np.array([np.log(w[k]) - 0.5 * (np.log(2 * math.pi * V[k]) + (Z - mu[k]) ** 2 / V[k]).sum(axis=1) for k in range(K)]).T; mx = L.max(axis=1, keepdims=True); E = np.exp(L - mx); s = E.sum(axis=1, keepdims=True); R = E / s; ll = float((mx + np.log(s)).sum())
        if it == iters:
            break
        N = R.sum(axis=0) + 1e-9; w = N / N.sum(); mu = (R.T @ Z) / N[:, None]; V = np.array([np.maximum((R[:, k:k + 1] * (Z - mu[k]) ** 2).sum(axis=0) / N[k], fl) for k in range(K)])
    return ll, w, mu, R


def root(S):
    w, V = np.linalg.eigh(S)
    return (V * np.sqrt(np.maximum(w, 0))) @ V.T


def kalman(P, sig, dt):
    """Constant-velocity filter and smoother of the marks P (frames in steps of dt), the acceleration noise chosen on a grid by likelihood."""
    n = len(P); F = np.array([[1, dt], [0, 1.0]]); Q0 = np.array([[dt ** 3 / 3, dt ** 2 / 2], [dt ** 2 / 2, dt]]); r = sig * sig; ref = max(float(((P[1:] - P[:-1]) ** 2).mean()), r) / dt ** 3; best = None
    for g in range(25):
        q = ref * 10 ** (-4 + 0.25 * g); X = np.zeros((2, 2)); X[0] = P[0]; C = np.array([[r, 0], [0, 10 * ref * dt]]); ll = 0.0; h = [(X, C, X, C)]
        for i in range(1, n):
            Xp = F @ X; Cp = F @ C @ F.T + q * Q0; S = Cp[0, 0] + r; k = Cp[:, 0] / S; e = P[i] - Xp[0]; X = Xp + np.outer(k, e); C = Cp - np.outer(k, Cp[0]); ll += -math.log(S) - 0.5 * float((e ** 2).sum()) / S; h.append((X, C, Xp, Cp))
        if best is None or ll > best[0] + 1e-9:
            best = (ll, q, h)
    _, q, h = best; Xs, Cs = h[-1][0], h[-1][1]; out = [(Xs, Cs)]
    for i in range(n - 2, -1, -1):
        J = h[i][1] @ F.T @ np.linalg.inv(h[i + 1][3]); Xs = h[i][0] + J @ (Xs - h[i + 1][2]); Cs = h[i][1] + J @ (Cs - h[i + 1][3]) @ J.T; out.append((Xs, Cs))
    return q, out[::-1]


def sigma_of(ds, Q):
    s = ds['acq'].get('localization_error')
    if s is not None:
        return float(s)
    m = core.reference_marks(Q).get('soma'); q = float(Q[Q['quantity'] == 'n0.quantization_step']['value'].iloc[0]); u = sorted(set(core.recording_lattices(Q).values()) - {0.0})
    if len(u) > 1:                                              # several lattices: their root mean square over the recordings that have one
        q = math.sqrt(np.mean([v * v for v in core.recording_lattices(Q).values() if v > 0]))
    pl = Q[(Q['quantity'] == 'n0.reference_jitter.rms_step_plane') & (Q['reference'] == 'soma')]['value']      # positions with z: the steps of the soma in the plane alone
    s = (float(pl.iloc[0]) if len(pl) else m['rms']) / 2 if m and m['usable'] else 0.0
    return max(s, (0.0 if math.isnan(q) else q) / math.sqrt(12), 1e-6)


def sigma_z_of(ds, Q, sig):
    """Marking error along z: declared, else from the steps of the soma along z, at least that of the lattice of the planes; that of the plane when neither is known."""
    s = ds['acq'].get('localization_error_z')
    if s is not None:
        return float(s)
    m = core.reference_marks(Q).get('soma'); v = Q[(Q['quantity'] == 'n0.reference_jitter.rms_step_z') & (Q['reference'] == 'soma')]['value']; q = float(Q[Q['quantity'] == 'n0.quantization_step.z']['value'].iloc[0])
    s = max(float(v.iloc[0]) / math.sqrt(2) if m and m['usable'] and len(v) else 0.0, 0.0 if math.isnan(q) else q / math.sqrt(12))
    return s if s > 1e-6 else sig


def run(ds, res):
    A = ds['acq']; AX = space.axes(ds); d3 = len(AX) == 3; S, R, M, Qm = res['steps'], res['steps_reference'], res['track_metrics_long'], res['metrology']
    if not len(S):
        return {}
    dt = float(A['frame_interval']); L, T = A['length_unit'], A['time_unit']; kind = A.get('data_kind', 'empirical')
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]; sg = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    tp = ds['tracks'][(ds['tracks']['role'] == 'tip') & ds['tracks']['subject_id'].isin(sg)]; ts = dict(zip(tp['track_id'], tp['subject_id'])); tu = dict(zip(tp['track_id'], tp['unit_id'])); tg = {t: sg[s] for t, s in ts.items()}
    qz = float(Qm[Qm['quantity'] == 'n0.quantization_step']['value'].iloc[0]); qz = 0.0 if math.isnan(qz) else qz; sig = sigma_of(ds, Qm); lat = core.recording_lattices(Qm); sgz = sigma_z_of(ds, Qm, sig) if d3 else sig
    val = {(t, e, r or '', m): v for t, e, r, m, v in zip(M['track_id'], M['epoch'], M['reference'], M['metric'], M['value']) if not math.isnan(v)}
    G, C, K_, P_ = [], [], [], []; none = (NAN, NAN)

    def grp(g, ep, ref, m, v, ci, unit, n, of, cause):
        G.append(dict(group=g, epoch=ep, reference=ref, metric=m, value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), unit=unit, n=int(n), n_of=of, data_kind=kind, causal_use='conditional on ' + cause))

    def trk(t, ep, ref, m, v, unit, cause):
        K_.append(dict(track_id=t, epoch=ep, reference=ref, metric=m, value=float(v), unit=unit, group=tg[t], subject_id=ts[t], unit_id=tu[t], data_kind=kind, causal_use='conditional on ' + cause))
    S = S[S['track_id'].isin(tg)].copy(); S['group'] = S['track_id'].map(tg); epochs = sorted(S['epoch'].unique()); O = ds['obs'][ds['obs']['track_id'].isin(tg)]; pos = {t: z.sort_values('frame', kind='stable') for t, z in O.groupby('track_id')}
    ep_of = {s: core.epochs_for(ds, s, ds['obs']['frame']) for s in sg}; W = {}
    for (g, ep), z in S.groupby(['group', 'epoch'], sort=True):
        z = z.sort_values(['track_id', 'frame0']); Y, key = [], []                                                    # hidden states of speed
        for t, q in z.groupby('track_id', sort=True):
            for f, y in zip(chains(q['frame0'].to_numpy(), q['frame0'].to_numpy()), chains(q['frame0'].to_numpy(), q['planar_speed'].to_numpy(float))):
                if len(y) >= 2:
                    Y.append(y); key.append((t, f))
        n = sum(map(len, Y)); hc = 'a Gaussian hidden Markov model of the square root of speed'; nm = ('slow', 'fast')
        if n >= 200 and np.concatenate(Y).std() > core.EPS_ZERO:
            F = {k: hmm([np.sqrt(y) for y in Y], k) for k in (1, 2, 3)}; b = [-2 * F[k][0] + (k * k + 2 * k - 1) * math.log(n) for k in (1, 2, 3)]; grp(g, ep, '', 'n4.speed_state_hmm.states', 1 + int(np.argmin(b)), none, 'count', n, 'steps', hc)
            _, mu, v, Pm, gam = F[2]; o = np.argsort(mu, kind='stable'); a = np.concatenate(Y); gg = np.concatenate(gam)[:, o]; Pm = Pm[o][:, o]
            for k in (0, 1):
                grp(g, ep, '', 'n4.speed_state_hmm.mean_speed_' + nm[k], float((gg[:, k] * a).sum() / gg[:, k].sum()), none, L + '/' + T, n, 'steps', hc); grp(g, ep, '', 'n4.speed_state_hmm.occupancy_' + nm[k], gg[:, k].mean(), none, '1', n, 'steps', hc)
                grp(g, ep, '', 'n4.speed_state_hmm.dwell_' + nm[k], dt / max(1 - Pm[k, k], 1e-9), none, T, n, 'steps', hc)
            for (t, f), q in zip(key, gam):
                P_ += [dict(track_id=t, epoch=ep, frame=int(a), quantity='probability_fast', x=float(b), y=NAN, vx=NAN, vy=NAN, sd=NAN, **(dict(z=NAN, vz=NAN, sd_z=NAN) if d3 else {}), data_kind=kind) for a, b in zip(f, q[:, o[1]])]
        num = np.zeros((z['track_id'].nunique(), LAGS + 2)); cnt = np.zeros_like(num)                                  # memory kernel
        for i, (t, q) in enumerate(z.groupby('track_id', sort=True)):
            f = q['frame0'].to_numpy(); u = q[['d' + c for c in AX]].to_numpy(float) / dt
            for k in range(LAGS + 2):
                a, b = np.searchsorted(f, f + k), np.arange(len(f)); ok = a < len(f); ok[ok] = f[a[ok]] == f[b[ok]] + k; num[i, k] = float((u[a[ok]] * u[b[ok]]).sum()); cnt[i, k] = ok.sum()

        def kernel(ix):
            s, c = num[ix].sum(axis=0), cnt[ix].sum(axis=0)
            if (c == 0).any() or s[0] <= 0:
                return np.full(LAGS + 1, NAN)
            a = s / c
            if A.get('localization_error') is not None:
                e = (2 * float(A['localization_error']) ** 2 + (sgz ** 2 if d3 else 0.0)) / dt ** 2; a[0] -= 2 * e; a[1] += e
            om = []
            for k in range(LAGS + 1):
                om.append((a[k + 1] - sum(om[j] * a[k - j] for j in range(k))) / a[0])
            return -(np.array(om) - np.eye(1, LAGS + 1)[0]) / dt ** 2
        kv = kernel(np.arange(len(num)))
        if np.isfinite(kv).all() and len(num) >= 5:
            B = np.array([kernel(ix) for ix in core.boot_indices(len(num), 11)])
            for k in range(LAGS + 1):
                b = np.sort(B[np.isfinite(B[:, k]), k]); C.append(dict(metric='n7.memory_kernel', group=g, epoch=ep, coordinate='', lag=k, lag_time=k * dt, value=kv[k], ci90_low=core.qtl(b, 0.05), ci90_high=core.qtl(b, 0.95), unit='1/%s^2' % T, n=len(num), data_kind=kind, causal_use='conditional on a linear memory of the velocity (discrete-time generalised Langevin equation)'))
        ws = []                                                                                                        # class of walk
        for t in sorted(z['track_id'].unique()):
            e = next(e for e in ep_of[ts[t]] if e[0] == ep); p = pos[t]; p = p[(p['frame'] >= e[1]) & (p['frame'] <= e[2])]; f = p['frame'].to_numpy(); xy = p[AX].to_numpy(float); c = chains(f, np.arange(len(f))); c = max(c, key=len); w = walk_weights(xy[c], lat.get(str(ts[t]), 0.0) or qz)
            if w is not None:
                ws.append(w)
                for k, v in zip(CLASSES, w):
                    trk(t, ep, '', 'n5.motion_model_class.weight_' + k, v, '1', 'the five candidate walks')
            st = kalman(xy[c][:, :2], sig, dt) if len(c) >= 5 else None; sz = kalman(xy[c][:, 2:], sgz, dt)[1] if st and d3 else None                                                       # smoothed state
            if st:
                for i, (a, (X, V)) in enumerate(zip(f[c], st[1])):
                    P_.append(dict(track_id=t, epoch=ep, frame=int(a), quantity='smoothed_state', x=X[0, 0], y=X[0, 1], vx=X[1, 0], vy=X[1, 1], sd=math.sqrt(max(V[0, 0], 0)), **(dict(z=sz[i][0][0, 0], vz=sz[i][0][1, 0], sd_z=math.sqrt(max(sz[i][1][0, 0], 0))) if d3 else {}), data_kind=kind))
        ws = np.array(ws).reshape(-1, len(CLASSES))
        for k, nm_ in enumerate(CLASSES):
            sh = (ws.argmax(axis=1) == k).astype(float) if len(ws) else ws[:, 0]; grp(g, ep, '', 'n5.motion_model_class.share_' + nm_, sh.mean() if len(sh) else NAN, core.boot_ci(np.sort(sh)), '1', len(sh), 'tracks', 'the five candidate walks')
    if len(R):
        R = R[R['track_id'].isin(tg)].copy(); R['group'] = R['track_id'].map(tg)
        for (g, ep, ref), z in R.groupby(['group', 'epoch', 'reference'], sort=True):
            q = z[['track_id', 'frame0', 'range0']].assign(frame0=z['frame0'] + 1).rename(columns={'range0': 'before'}).merge(z[['track_id', 'frame0', 'range_rate']], on=['track_id', 'frame0']).sort_values(['track_id', 'frame0']); q = q[q['before'] > core.EPS_ZERO]      # force law
            if len(q) >= 100 and q['range_rate'].std() > core.EPS_ZERO:
                for nm_, co, w in force_law(q['before'].to_numpy(float), q['range_rate'].to_numpy(float)):
                    grp(g, ep, ref, 'n7.force_law.weight: ' + nm_, w, none, '1', len(q), 'steps', 'the library of terms'); parts = nm_.split(' + ')
                    for a, b in zip(parts, co):
                        grp(g, ep, ref, 'n7.force_law.coefficient: %s in %s' % (a, nm_), b, none, dict(constant=L + '/' + T, inverse=L + '^2/' + T, linear='1/' + T).get(a, L + '/' + T), len(q), 'steps', 'the library of terms')
            if ref == 'lesion' and ep == 'post':                                                                       # decision
                x = np.array([val[(t, ep, ref, 'n6.commitment_time')] for t in sorted(z['track_id'].unique()) if (t, ep, ref, 'n6.commitment_time') in val]); x = x[x > 0]
                if len(x) >= 10 and x.std() > core.EPS_ZERO:
                    e = wald(x); B = np.array([wald(x[ix]) for ix in core.boot_indices(len(x), 12)[:200]])
                    for k, (m, u) in enumerate((('n11.decision_drift_rate', '1/%s' % T), ('n11.decision_bound', '1'), ('n11.non_decision_time', T))):
                        b = np.sort(B[np.isfinite(B[:, k]), k]); grp(g, ep, ref, m, e[k] if k else e[0], (core.qtl(b, 0.05), core.qtl(b, 0.95)) if len(b) else none, u, len(x), 'tracks', 'a drift-diffusion to one bound with unit noise per square root of time')
    les = ds['obs'][ds['obs']['role'] == 'reference:lesion']; lp = {(s, f): v for s, f, v in zip(les['subject_id'], les['frame'], les[AX].to_numpy(float))}                                          # against the forecast
    for t in sorted(tg):
        e = ep_of[ts[t]]
        if len(e) < 2 or t not in pos:
            continue
        p = pos[t]; a = p[p['frame'] < e[1][1]]; b = p[p['frame'] >= e[1][1]]; b = b[[(ts[t], f) in lp for f in b['frame']]]
        if len(a) < 20 or len(b) < 10:
            continue
        X = a[AX].to_numpy(float); f = a['frame'].to_numpy(); c = X.mean(axis=0); Z = X - c; i = np.flatnonzero(np.diff(f) == 1); phi = min(max(float((Z[i] * Z[i + 1]).sum() / max(float((Z[i] ** 2).sum()), 1e-300)), 0.0), 1 - 1e-6); s2 = float((Z ** 2).mean())
        h = b['frame'].to_numpy() - f[-1]; F = c + np.outer(phi ** h, Z[-1]); q = np.array([lp[(ts[t], k)] for k in b['frame']]); Y = b[AX].to_numpy(float); ap = space.norm(F - q) - space.norm(Y - q); sd = math.sqrt(max(s2 * (1 - phi ** (2 * h[-1])), 1e-300)); cs = 'the pre-event segment continued as a tethered walk'
        trk(t, 'post', 'lesion', 'n12.counterfactual_effect.approach', ap.mean(), L, cs); trk(t, 'post', 'lesion', 'n12.counterfactual_effect.final_approach', ap[-1], L, cs); trk(t, 'post', 'lesion', 'n12.counterfactual_effect.final_in_sd', ap[-1] / sd if s2 > core.EPS2 else NAN, '1', cs)
    KT = pd.DataFrame(K_)
    for (g, m), z in (KT[KT['metric'].str.startswith('n12.')].groupby(['group', 'metric'], sort=True) if len(KT) else []):
        v = np.sort(z['value'].dropna().to_numpy()); grp(g, 'post', 'lesion', m, v.mean() if len(v) else NAN, core.boot_ci(v), z['unit'].iloc[0], len(v), 'tracks', 'the pre-event segment continued as a tethered walk')
    gs = list(dict.fromkeys(sg.values())); gs = [g for g in gs if g in set(tg.values())]
    for ep in epochs:                                                                                                  # behavioural types and transport
        q = [t for t in sorted(tg) if all((t, ep, r, m) in val for m, r in FINGER)]
        if len(q) < 20:
            continue
        X = np.array([[val[(t, ep, r, m)] for m, r in FINGER] for t in q]); sd = X.std(axis=0)
        if (sd <= core.EPS_ZERO).any():
            continue
        Z = (X - X.mean(axis=0)) / sd; w, V = np.linalg.eigh(Z.T @ Z / len(Z)); V = V[:, ::-1][:, :2]; V = V * np.where(V.sum(axis=0) < 0, -1.0, 1.0); Y = Z @ V; n = len(q); mc = 'a mixture of Gaussians on the two components of the fingerprint'
        F = {k: mixture(Y, k) for k in (1, 2, 3)}; b = [-2 * F[k][0] + (5 * k - 1) * math.log(n) for k in (1, 2, 3)]; best = 1 + int(np.argmin(b)); grp('all groups', ep, '', 'n13.behavioural_mixture.types', best, none, 'count', n, 'tracks', mc); bw = np.exp(-(np.array(b) - min(b)) / 2)
        for k in (1, 2, 3):
            grp('all groups', ep, '', 'n13.behavioural_mixture.weight_of_%d' % k, bw[k - 1] / bw.sum(), none, '1', n, 'tracks', mc)
        o = np.argsort(F[best][2][:, 0], kind='stable'); r = F[best][3][:, o]
        for i, t in enumerate(q):
            trk(t, ep, '', 'n13.behavioural_mixture.type', 1 + int(np.argmax(r[i])), 'type', mc)
        for g in gs:
            k = np.array([tg[t] == g for t in q])
            for j in range(best):
                grp(g, ep, '', 'n13.behavioural_mixture.share_type_%d' % (j + 1), r[k, j].mean() if k.any() else NAN, none, '1', k.sum(), 'tracks', mc)
        for ia, ib in core.contrast_pairs(gs, A.get('contrasts')):
            a, b = [Z[np.array([tg[t] == g for t in q])] for g in (gs[ia], gs[ib])]
            if min(len(a), len(b)) < 10:
                continue
            d = b.mean(axis=0) - a.mean(axis=0); Sa, Sb = np.cov(a.T, bias=True), np.cov(b.T, bias=True); ra = root(Sa); sp = np.diag(Sa) + np.diag(Sb) - 2 * np.diag(root(ra @ Sb @ ra)); tot = float((d ** 2).sum() + sp.sum())
            for (m, rf), dm, s_ in zip(FINGER, d, sp):
                for part, v in (('mean', dm), ('share', (dm * dm + s_) / tot if tot > 1e-12 else NAN)):
                    C.append(dict(metric='n13.condition_transport_map.' + part, group='%s minus %s' % (gs[ib], gs[ia]), epoch=ep, coordinate=m + ('@' + rf if rf else ''), lag=0, lag_time=0.0, value=v, ci90_low=NAN, ci90_high=NAN, unit='1', n=len(a) + len(b), data_kind=kind, causal_use='conditional on Gaussian clouds of standardised metrics'))
    return dict(groups=pd.DataFrame(G), curves=pd.DataFrame(C), tracks=pd.DataFrame(K_), steps=pd.DataFrame(P_))
