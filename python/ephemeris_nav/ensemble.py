"""Cards of a group of tracks: one value per group, epoch and reference, maps over a grid, and a fingerprint per track.

Ports: r/ephemerisnav/R/ensemble.R and julia/EphemerisNav/src/ensemble.jl (same tables in, same rows out; conformance).
ensemble_metrics  long table; intervals are 90% percentile intervals over 999 resamples of the tracks or units behind the value (the
                  xmin of the tail is kept), and are absent where the card has none.
ensemble_maps     response surface (distance to and time since the event), pair correlation of tips, probability current.
fingerprints      per track and epoch, the first two principal components of eight standardised metrics.
"""
import math

import numpy as np
import pandas as pd

from . import core, space

NAN = float('nan')
FINGER = [('n3.mean_speed', ''), ('n3.speed_cv', ''), ('n3.pause_fraction', ''), ('n5.anomalous_exponent', ''), ('n2.radius_of_gyration', ''),
          ('n4.radial_persistence', 'soma'), ('n6.approach_rate', 'soma'), ('n4.entropy_rate', 'soma')]
SECTORS, WINDOW = 8, 10
BIN_R, BIN_T, BIN_G, R_MAX = 10.0, 10.0, 5.0, 50.0      # length units, time units, length units, length units
STATE = {'outward': 0, 'zero': 1, 'inward': 2}


def ols(x, y):
    xc = x - x.mean(); s = float((xc * xc).sum())
    return float((xc * (y - y.mean())).sum() / s) if s > core.EPS2 else NAN


def boot(n, f, need=5):
    """90% interval of f(indices) over resamples of n items."""
    if n < need:
        return NAN, NAN
    v = np.array([f(ix) for ix in core.boot_indices(n, 9)]); v = np.sort(v[np.isfinite(v)])
    return (core.qtl(v, 0.05), core.qtl(v, 0.95)) if len(v) else (NAN, NAN)


def runs_of(g):
    """Path lengths of the directed runs of one track and epoch: moving steps in succession, each turn below a quarter turn."""
    f, s, t = g['frame0'].to_numpy(), g['planar_speed'].to_numpy(float), g['turning_angle'].to_numpy(float); out = []; cur = 0.0
    for j in range(len(f)):
        if s[j] > 0:
            cur += s[j]
        go = s[j] > 0 and j + 1 < len(f) and f[j + 1] == f[j] + 1 and not math.isnan(t[j]) and math.cos(t[j]) > 1e-9
        if not go and cur > 0:
            out.append(cur); cur = 0.0
    return out


def transfer(y1, y0, x0):
    """Transfer entropy in bits from the past state x0 to the next state y1 given the own past y0, less its mean over nine circular
    shifts of x0 by tenths of the series, which keep the dynamics of each and break their relation."""
    n = len(y1)

    def te(x):
        c = np.bincount(y1 * 9 + y0 * 3 + x, minlength=27).reshape(3, 3, 3).astype(float); H = lambda v: -float((v[v > 0] / n * np.log(v[v > 0] / n)).sum())
        return H(c.sum(axis=2).ravel()) + H(c.sum(axis=0).ravel()) - H(c.sum(axis=(0, 2))) - H(c.ravel())
    return (te(x0) - float(np.mean([te(np.roll(x0, -(k * (n // 10)))) for k in range(1, 10)]))) / math.log(2)


def composite(x):
    """Log likelihood of a mixture of two exponentials (200 steps of expectation-maximisation from fixed starting rates)."""
    m = x.mean(); a, b, w = 2 / m, 0.5 / m, 0.5
    for _ in range(200):
        p, q = w * a * np.exp(-a * x), (1 - w) * b * np.exp(-b * x); r = p / (p + q); sr = float(r.sum())
        sa, sb = float((r * x).sum()), float(((1 - r) * x).sum())
        if min(sr, len(x) - sr) < 1e-9 or min(sa, sb) < 1e-9 * m:
            break
        w = sr / len(x); a = sr / sa; b = (len(x) - sr) / sb
    return float(np.log(w * a * np.exp(-a * x) + (1 - w) * b * np.exp(-b * x)).sum())


def capacity(cnt):
    """Capacity in bits of the channel from target direction (rows) to heading (columns), Blahut-Arimoto, less the bias of the counts."""
    cnt = cnt[cnt.sum(axis=1) > 0][:, cnt.sum(axis=0) > 0]; P = cnt / cnt.sum(axis=1, keepdims=True); p = np.full(len(P), 1 / len(P)); D = p
    for _ in range(300):
        q = p @ P; D = np.where(P > 0, P * np.log(np.where(P > 0, P, 1) / q), 0).sum(axis=1); p = p * np.exp(D); p = p / p.sum()
    q = p @ P; D = np.where(P > 0, P * np.log(np.where(P > 0, P, 1) / q), 0).sum(axis=1)
    return (float(p @ D) - (cnt.shape[0] - 1) * (cnt.shape[1] - 1) / (2 * cnt.sum())) / math.log(2)


def partition(y, keys):
    """Shares of the variance of y between nested groupings (coarse to fine) and the residual: sums of squares set equal to their
    expectations (unbalanced nested design); a negative component counts as zero. None when a grouping holds a single class of the next."""
    K = [np.zeros(len(y), int)] + list(keys) + [np.arange(len(y))]; m = len(K); A = np.zeros((m, m)); T = np.zeros(m); n = len(y)
    for g in range(m):
        ng = np.bincount(K[g]).astype(float); T[g] = float((np.bincount(K[g], weights=y) ** 2 / ng).sum()); A[g, 0] = n
        for l in range(1, m):
            if l <= g:
                A[g, l] = n
            else:                                      # classes of l lie inside classes of g
                nl = np.bincount(K[l]).astype(float); par = np.zeros(len(nl), int); par[K[l]] = K[g]; A[g, l] = float((nl ** 2 / ng[par]).sum())
    D, t = np.diff(A, axis=0)[:, 1:], np.diff(T); v = np.zeros(m - 1)      # upper triangular: solved from the finest
    for i in range(m - 2, -1, -1):
        if abs(D[i, i]) < 1e-9 * n:
            return None
        v[i] = (t[i] - float(D[i, i + 1:] @ v[i + 1:])) / D[i, i]
    v = np.maximum(v, 0)
    return v / v.sum() if v.sum() > 0 else None


def run(ds, res):
    S, R, M = res['steps'], res['steps_reference'], res['track_metrics_long']; AX = space.axes(ds); d3 = len(AX) == 3
    if not len(S):
        return {}
    dt = float(ds['acq']['frame_interval']); L, T = ds['acq']['length_unit'], ds['acq']['time_unit']; kind = ds['acq'].get('data_kind', 'empirical')
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]; sg = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    tips = ds['tracks'][ds['tracks']['role'] == 'tip'].sort_values('track_id', kind='stable'); tips = tips[tips['subject_id'].isin(sg)]
    tg = {t: sg[s] for t, s in zip(tips['track_id'], tips['subject_id'])}; tu = dict(zip(tips['track_id'], tips['unit_id'])); ts = dict(zip(tips['track_id'], tips['subject_id']))
    S = S[S['track_id'].isin(tg)].copy(); S['group'] = S['track_id'].map(tg)
    if len(R):
        R = R[R['track_id'].isin(tg)].copy(); R['group'] = R['track_id'].map(tg)
    val = {(t, e, r or '', m): v for t, e, r, m, v in zip(M['track_id'], M['epoch'], M['reference'], M['metric'], M['value']) if not math.isnan(v)}
    rows, maps, fing = [], [], []

    def add(g, ep, ref, metric, v, ci, unit, n, of, cause='descriptive'):
        rows.append(dict(group=g, epoch=ep, reference=ref, metric=metric, value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), unit=unit, n=int(n), n_of=of, data_kind=kind, causal_use=cause))

    def cell(metric, g, ep, ref, b1, w1, b2, w2, v, n, unit):
        maps.append(dict(metric=metric, group=g, epoch=ep, reference=ref, bin1=int(b1), low1=b1 * w1, high1=(b1 + 1) * w1, bin2=int(b2), low2=b2 * w2, high2=(b2 + 1) * w2, value=float(v), n=int(n), unit=unit, data_kind=kind))
    none = (NAN, NAN); o_ = ds['obs'][ds['obs']['track_id'].isin(tg)]
    ev = {s: (core.epochs_for(ds, s, ds['obs']['frame']) + [None])[1] for s in sg}; ev = {s: e[1] for s, e in ev.items() if e}      # first frame of the post epoch

    for (g, ep), z in S.groupby(['group', 'epoch'], sort=True):
        tids = sorted(z['track_id'].unique())
        x = np.array([val[(t, ep, '', 'n5.msd.lag1')] for t in tids if (t, ep, '', 'n5.msd.lag1') in val])          # ergodicity breaking
        eb = lambda v: float(v.var() / v.mean() ** 2) if v.mean() > core.EPS2 else NAN
        add(g, ep, '', 'n5.ergodicity_breaking', eb(x) if len(x) >= 5 else NAN, boot(len(x), lambda ix: eb(x[ix])), '1', len(x), 'tracks')
        z = z.sort_values(['track_id', 'frame0']); l = z['planar_speed'].to_numpy(float) * dt; tc = np.searchsorted(tids, z['track_id'].to_numpy()); pos = l > 0      # tail of the step length
        mu = vz = NAN; ci = none; nt = 0
        if pos.sum() >= 40:
            x0 = core.qtl(np.sort(l[pos]), 0.75); up = l >= x0 - 1e-9; q = np.log(np.maximum(l[up] / x0, 1.0)); nt = int(up.sum()); e = np.maximum(l[up] - x0, 0)
            if q.sum() > 1e-9:
                mu = 1 + nt / float(q.sum()); lam = 1 / float(e.mean()); d = (math.log((mu - 1) / x0) - mu * q) - (math.log(lam) - lam * e)
                vz = float(d.sum() / (math.sqrt(nt) * d.std())) if d.std() > 1e-12 else NAN
                a, b = np.bincount(tc[up], minlength=len(tids)).astype(float), np.bincount(tc[up], weights=q, minlength=len(tids)); ci = boot(len(tids), lambda ix: 1 + a[ix].sum() / b[ix].sum() if b[ix].sum() > 1e-9 else NAN)
        add(g, ep, '', 'n5.step_tail_exponent.mu', mu, ci, '1', nt, 'steps'); add(g, ep, '', 'n5.step_tail_exponent.vuong_z', vz, none, '1', nt, 'steps')
        rl = np.array([v * dt for t in tids for v in runs_of(z[z['track_id'] == t])]); w = [NAN] * 3; mu = NAN                       # run lengths
        if len(rl) >= 50 and rl.max() > rl.min() * (1 + 1e-9):
            x0 = float(rl.min()); q = np.log(rl / x0); e = rl - x0; n = len(rl); mu = 1 + n / float(q.sum())
            aic = [2 - 2 * (n * math.log((mu - 1) / x0) - mu * float(q.sum())), 2 - 2 * (-n * math.log(e.mean()) - n), 6 - 2 * composite(e)]; w = [math.exp(-(a - min(aic)) / 2) for a in aic]; w = [v / sum(w) for v in w]
        for nm, v in zip(('weight_power_law', 'weight_exponential', 'weight_composite', 'mu'), w + [mu]):
            add(g, ep, '', 'n18.levy_foraging_test.' + nm, v, none, '1', len(rl), 'runs', 'conditional on the three candidate laws')
        y = z['planar_speed'].to_numpy(float); code = lambda f: np.unique([f[t] for t in z['track_id']], return_inverse=True)[1]; pt = partition(y, [code(ts), code(tu), tc]) if len(y) >= 10 else None
        for nm, v in zip(('subject', 'unit', 'track', 'step'), pt if pt is not None else [NAN] * 4):
            add(g, ep, '', 'n13.variance_partition.' + nm, v, none, '1', len(y), 'steps')

    refs = sorted(R['reference'].unique()) if len(R) else []
    for (g, ep, rf), z in (R.groupby(['group', 'epoch', 'reference'], sort=True) if len(R) else []):
        z = z.sort_values(['track_id', 'frame0']); tids = sorted(z['track_id'].unique()); st = []                              # drift-diffusion length
        for t in tids:
            q = z[z['track_id'] == t]; f = q['frame0'].to_numpy(); d = dict(zip(f, q['range0'])); d.update(zip(f + 1, q['range1'])); m = float((q['range1'] - q['range0']).mean()); r = [m * len(q), len(q)]
            for k in (1, 2, 3, 4):
                i = np.array([d[a + k] - d[a] for a in sorted(d) if a + k in d]); r += [float(((i - k * m) ** 2).sum()), len(i)]
            st.append(r)
        st = np.array(st, float)

        def ddl(ix):
            s = st[ix].sum(axis=0); v = s[0] / s[1]
            if min(s[3], s[5], s[7], s[9]) == 0 or abs(v) <= core.EPS_ZERO:
                return NAN
            return ols(np.array([1.0, 2, 3, 4]), s[2::2] / s[3::2]) / abs(v)
        add(g, ep, rf, 'n20.drift_diffusion_length', ddl(np.arange(len(st))), boot(len(st), ddl), L, len(st), 'tracks')
        h = z.merge(S[['track_id', 'epoch', 'frame0', 'heading', 'planar_speed'] + ['elevation'] * d3], on=['track_id', 'epoch', 'frame0']); h = h[(h['planar_speed'] > 0) & h['bearing'].notna()]      # channel capacity
        sec = lambda a: ((np.mod(a + math.pi, 2 * math.pi) + 1e-9) / (2 * math.pi / SECTORS)).astype(int) % SECTORS; cp = NAN      # a direction on the edge of two sectors (positions on a lattice) goes to the upper one
        if len(h) >= 8 * SECTORS ** 2 and d3:
            cp = capacity(np.bincount(space.octant(h['target_azimuth'], h['target_elevation']) * SECTORS + space.octant(h['heading'], h['elevation']), minlength=SECTORS ** 2).reshape(SECTORS, SECTORS).astype(float))
        elif len(h) >= 8 * SECTORS ** 2:
            a = h['heading'].to_numpy(float); b = np.mod(a + h['bearing'].to_numpy(float) + math.pi, 2 * math.pi) - math.pi
            cp = capacity(np.bincount(sec(b) * SECTORS + sec(a), minlength=SECTORS ** 2).reshape(SECTORS, SECTORS).astype(float))
        add(g, ep, rf, 'n11.gradient_sensing_capacity', cp, none, 'bits/step', len(h), 'steps', 'conditional on a memoryless channel')
        p = [(val[(t, ep, rf, 'n6.commitment_time')], b) for t in tids for b in [z[z['track_id'] == t]['bearing'].dropna()] if (t, ep, rf, 'n6.commitment_time') in val and len(b)]           # speed and accuracy
        p = np.array([(c, abs(float(b.iloc[-1]))) for c, b in p]).reshape(-1, 2)
        add(g, ep, rf, 'n11.speed_accuracy_tradeoff', ols(p[:, 0], p[:, 1]) if len(p) >= 5 else NAN, boot(len(p), lambda ix: ols(p[ix, 0], p[ix, 1])), 'rad/' + T, len(p), 'tracks')
        if rf == 'soma':
            us = sorted({tu[t] for t in tids}); a = []                                                                       # allometry across units
            for u in us:
                q = [t for t in tids if tu[t] == u and (t, ep, '', 'n3.mean_speed') in val]
                if q:
                    a.append((np.mean([val[(t, ep, '', 'n3.mean_speed')] for t in q]), np.mean([z.loc[z['track_id'] == t, 'range0'].mean() for t in q])))
            a = np.array([v for v in a if min(v) > 0]).reshape(-1, 2); a = np.log(a)
            add(g, ep, rf, 'n20.speed_length_allometry', ols(a[:, 1], a[:, 0]) if len(a) >= 5 else NAN, boot(len(a), lambda ix: ols(a[ix, 1], a[ix, 0])), '1', len(a), 'units')
            seq = {t: dict(zip(q['frame0'], q['radial_class'].map(STATE))) for t, q in z.groupby('track_id')}; te = []                        # transfer entropy between the tips of a unit
            for u in us:
                q = [t for t in tids if tu[t] == u]; v = []
                for a_ in q:
                    for b_ in q:
                        if a_ != b_:
                            X, Y = seq[a_], seq[b_]; c = np.array([(Y[f + 1], Y[f], X[f]) for f in sorted(Y) if f + 1 in Y and f in X], int).reshape(-1, 3)
                            if len(c) >= 20:
                                v.append(transfer(c[:, 0], c[:, 1], c[:, 2]))
                if v:
                    te.append(np.mean(v))
            te = np.array(te); add(g, ep, rf, 'n11.transfer_entropy', te.mean() if len(te) else NAN, boot(len(te), lambda ix: float(te[ix].mean())), 'bits/step', len(te), 'units')
        if rf == 'lesion' and ep == 'post':                                                                                 # response surface
            e0 = z['track_id'].map(lambda t: ev[ts[t]]).to_numpy(); b1 = np.floor(z['range0'].to_numpy() / BIN_R).astype(int); b2 = np.floor((z['frame0'].to_numpy() - e0) * dt / BIN_T + 1e-9).astype(int); y = -z['range_rate'].to_numpy(); sm, ct = {}, {}
            for i, j, v in zip(b1, b2, y):
                sm[(i, j)] = sm.get((i, j), 0.0) + v; ct[(i, j)] = ct.get((i, j), 0) + 1
            for i, j in sorted(ct):
                nb = [((2 - abs(a)) * (2 - abs(b)), (i + a, j + b)) for a in (-1, 0, 1) for b in (-1, 0, 1) if (i + a, j + b) in ct]
                cell('n10.response_surface', g, ep, rf, i, BIN_R, j, BIN_T, sum(w * sm[k] for w, k in nb) / sum(w * ct[k] for w, k in nb), ct[(i, j)], L + '/' + T)
    if refs == ['lesion', 'soma']:                                                                                          # probability current in (range to lesion, range to soma)
        k = ['track_id', 'epoch', 'frame0', 'group']; J = R[R['reference'] == 'lesion'][k + ['range0', 'range1']].merge(R[R['reference'] == 'soma'][k + ['range0', 'range1']], on=k, suffixes=('_l', '_s'))
        for (g, ep), z in J.groupby(['group', 'epoch'], sort=True):
            c = {}
            for a0, a1, b0, b1 in zip(z['range0_l'], z['range1_l'], z['range0_s'], z['range1_s']):
                q = c.setdefault((math.floor((a0 + a1) / 2 / BIN_R), math.floor((b0 + b1) / 2 / BIN_R)), [0.0, 0.0, 0]); q[0] += a1 - a0; q[1] += b1 - b0; q[2] += 1
            for (i, j), q in sorted(c.items()):
                if q[2] >= 10:
                    for nm, v in (('lesion', q[0]), ('soma', q[1])):
                        cell('n7.probability_current.' + nm, g, ep, 'lesion and soma', i, BIN_R, j, BIN_R, v / (len(z) * dt * BIN_R ** 2), q[2], '1/(%s*%s)' % (L, T))

    for g in sorted(set(tg.values())):                                                                                      # lifetime of protrusions
        D = []
        for s in sorted(k for k in sg if sg[k] == g):
            fs = ds['obs'].loc[ds['obs']['subject_id'] == s, 'frame']
            for t, q in o_[o_['subject_id'] == s].groupby('track_id', sort=True)['frame']:
                D.append(((q.max() - q.min() + 1) * dt, int(q.min() > fs.min() and q.max() < fs.max())))
        sv, med, n = 1.0, NAN, len(D)
        for t in sorted({d for d, e in D if e}):
            sv *= 1 - sum(1 for d, e in D if e and d == t) / sum(1 for d, e in D if d >= t)
            if math.isnan(med) and sv <= 0.5 + 1e-12:
                med = t
        add(g, 'all', '', 'n9.protrusion_lifetime.median', med, none, T, n, 'tracks'); add(g, 'all', '', 'n9.protrusion_lifetime.share_seen_whole', sum(e for d, e in D) / n if n else NAN, none, '1', n, 'tracks')

    pc = {}                                                                                                                # pair correlation of the tips of a subject
    for s in sorted(set(ts.values())):
        q = o_[o_['subject_id'] == s]
        for ep, lo, hi in core.epochs_for(ds, s, ds['obs']['frame']):
            z = q[(q['frame'] >= lo) & (q['frame'] <= hi)]
            if len(z) < 3:
                continue
            A = space.hull3(z[AX].to_numpy(float))['volume'] if d3 else core.hull(z[['x', 'y']].to_numpy(float))[0]
            if A <= core.EPS2:
                continue
            c = pc.setdefault((sg[s], ep), [np.zeros(int(R_MAX / BIN_G)), 0.0])
            for _, p in z.groupby('frame'):
                xy = p[AX].to_numpy(float); i, j = np.triu_indices(len(xy), 1); b = np.floor(space.norm(xy[i] - xy[j]) / BIN_G).astype(int)
                c[0] += np.bincount(b[b < len(c[0])], minlength=len(c[0])); c[1] += len(i) / A
    for (g, ep), (c, e) in sorted(pc.items()):
        for b in range(len(c)):
            if e > 0:
                cell('n10.tip_pair_correlation', g, ep, '', b, BIN_G, 0, 0.0, c[b] / (e * (4 / 3 * math.pi * BIN_G ** 3 * ((b + 1) ** 3 - b ** 3) if d3 else math.pi * BIN_G ** 2 * ((b + 1) ** 2 - b ** 2))), c[b], '1')

    at = {}; ob = ds['obs']                                                                                                 # fluctuations of the polarisation before commitment
    if {'lesion', 'soma'} <= set(refs):
        so = ob[ob['role'] == 'reference:soma']; so = {(u, f): v for u, f, v in zip(so['unit_id'], so['frame'], so[AX].to_numpy(float))}; post = R[(R['reference'] == 'lesion') & (R['epoch'] == 'post')].groupby('track_id')['frame0'].min().to_dict()
        for t, f, p in zip(o_['track_id'], o_['frame'], o_[AX].to_numpy(float)):
            if (tu[t], f) in so and f >= ev.get(ts[t], 10 ** 9):
                q = so[(tu[t], f)]; w = p - q; l = float(space.norm(w)); b = math.atan2(w[1], w[0])
                at.setdefault(tu[t], {}).setdefault(f, []).append((tuple(w / l) if l > 0 else (0.0, 0.0, 0.0)) if d3 else (math.cos(b), math.sin(b)))
        res_ = {}
        for u in sorted(at):
            q = [t for t in tg if tu[t] == u and t in post and (t, 'post', 'lesion', 'n6.commitment_time') in val]
            if len(q) < 2:
                continue
            fc = math.floor(core.qtl(np.sort(np.array([post[t] + val[(t, 'post', 'lesion', 'n6.commitment_time')] / dt for t in q])), 0.5) + 1e-9); O = {f: float(space.norm(np.array([np.mean([a[k] for a in v]) for k in range(len(AX))]))) for f, v in at[u].items() if len(v) >= 2}
            W = []; e = fc
            while all(f in O for f in range(e - WINDOW, e)):
                x = np.array([O[f] for f in range(e - WINDOW, e)]); xc = x - x.mean(); v = float((xc ** 2).mean()); W.append((v, float((xc[1:] * xc[:-1]).sum() / (xc ** 2).sum()) if v > 1e-18 else 0.0)); e -= WINDOW
            if len(W) >= 3 and np.mean([w[0] for w in W[1:]]) > 1e-18:
                res_.setdefault(tg[q[0]], []).append((W[0][0] / np.mean([w[0] for w in W[1:]]), W[0][1] - np.mean([w[1] for w in W[1:]])))
        for g in sorted(set(tg.values())):
            v = np.array(res_.get(g, [])).reshape(-1, 2)
            for j, (nm, un) in enumerate((('variance_ratio', '1'), ('autocorrelation_change', '1'))):
                add(g, 'post', 'lesion', 'n20.critical_fluctuation_peak.' + nm, core.qtl(np.sort(v[:, j]), 0.5) if len(v) else NAN, boot(len(v), lambda ix: core.qtl(np.sort(v[ix, j]), 0.5)), un, len(v), 'units')

    for ep in sorted(S['epoch'].unique()):                                                                                 # fingerprints, one embedding per epoch
        q = [t for t in sorted(tg) if all((t, ep, r, m) in val for m, r in FINGER)]
        if len(q) < 10:
            continue
        X = np.array([[val[(t, ep, r, m)] for m, r in FINGER] for t in q]); sd = X.std(axis=0)
        if (sd <= core.EPS_ZERO).any():
            continue
        Z = (X - X.mean(axis=0)) / sd; w, V = np.linalg.eigh(Z.T @ Z / len(Z)); V = V[:, ::-1][:, :2]; w = w[::-1]; V = V * np.where(V.sum(axis=0) < 0, -1.0, 1.0); P = Z @ V
        fing += [dict(track_id=t, epoch=ep, group=tg[t], subject_id=ts[t], unit_id=tu[t], pc1=P[i, 0], pc2=P[i, 1], data_kind=kind) for i, t in enumerate(q)]
        for j in (0, 1):
            add('all groups', ep, '', 'n13.kinematic_fingerprint.explained_pc%d' % (j + 1), w[j] / w.sum(), none, '1', len(q), 'tracks')
    return dict(metrics=pd.DataFrame(rows), maps=pd.DataFrame(maps), fingerprints=pd.DataFrame(fing))
