"""Canonical tables in, step tables and track metrics out."""
import json
import math
import os

import numpy as np
import pandas as pd

from scipy import special as _sp

from . import cards, space

NAN = float('nan')


NEEDED = dict(observations=('subject_id', 'unit_id', 'track_id', 'role', 'frame', 'x', 'y'), tracks=('track_id', 'unit_id', 'subject_id', 'role', 'scope'), subjects=('subject_id',),
              events=('scope', 'scope_id', 'frame', 'reference_track_id', 'boundary_policy'))


def _stop(T, acq):
    """What would give a wrong number without a word stops here, with the same message in Python, R and Julia. `ephemeris-nav validate` says much more."""
    def no(cond, text):
        if cond:
            raise ValueError(text)
    for k in ('frame_interval', 'time_unit', 'length_unit', 'n_dim', 'axis_orientation'):
        no(k not in acq, 'acquisition.json lacks %s: nothing is guessed' % k)
    dt = acq['frame_interval']
    no(isinstance(dt, bool) or not isinstance(dt, (int, float)) or not 0 < dt < math.inf, 'acquisition.json: frame_interval must be a positive number')
    no(acq['time_unit'] != 'min', 'acquisition.json: time_unit must be min')
    no(acq['length_unit'] != 'um', 'acquisition.json: length_unit must be um')
    for t, cols in NEEDED.items():
        for c in cols:
            no(t in T and len(T[t].columns) and c not in T[t], '%s.csv lacks the column %s' % (t, c))
    O, K, S = T['observations'], T['tracks'], T['subjects']
    no(not len(O), 'observations.csv has no rows')
    for t in ('observations', 'events'):
        no(t in T and len(T[t]) and not T[t]['frame'].str.fullmatch(r'-?[0-9]+').all(), '%s.csv: a frame is not an integer' % t)
    no(acq['n_dim'] not in (2, 3), 'acquisition.json: n_dim must be 2 or 3')
    no(acq['n_dim'] == 3 and 'z' not in O, 'observations.csv lacks the column z, and n_dim is 3')
    no(acq['n_dim'] == 2 and 'z' in O and (O['z'] != '').any(), 'observations.csv holds z and n_dim is 2: declare n_dim 3, or leave z out')
    for c in ('x', 'y', 'z')[:acq['n_dim']]:
        no(not np.isfinite(pd.to_numeric(O[c], errors='coerce').to_numpy(float)).all(), 'observations.csv: a value of %s is not a finite number' % c)
    no(O.duplicated(['track_id', 'frame']).any(), 'duplicate key (track_id, frame) in observations')
    no(K['track_id'].duplicated().any(), 'duplicate track_id in tracks')
    no(S['subject_id'].duplicated().any(), 'duplicate subject_id in subjects')
    no(not O['track_id'].isin(K['track_id']).all(), 'a track_id of observations is absent from tracks')
    no(not (O['subject_id'].isin(S['subject_id']).all() and K['subject_id'].isin(S['subject_id']).all()), 'a subject_id is absent from subjects')


def read_dataset(path):
    """Canonical tables of a directory: a dict with obs, tracks, subjects, events (data frames) and acq (the metadata)."""
    obs = pd.read_csv(os.path.join(path, 'observations.csv'), dtype=str, keep_default_na=False)
    tracks = pd.read_csv(os.path.join(path, 'tracks.csv'), dtype=str, keep_default_na=False)
    subjects = pd.read_csv(os.path.join(path, 'subjects.csv'), dtype=str, keep_default_na=False)
    ev_path = os.path.join(path, 'events.csv')
    events = pd.read_csv(ev_path, dtype=str, keep_default_na=False) if os.path.exists(ev_path) else pd.DataFrame()
    acq = json.load(open(os.path.join(path, 'acquisition.json'), encoding='utf-8'))
    _stop(dict(observations=obs, tracks=tracks, subjects=subjects, events=events), acq)
    obs['x'] = obs['x'].astype(float); obs['y'] = obs['y'].astype(float); obs['frame'] = obs['frame'].astype(int)
    if acq['n_dim'] == 3:
        obs['z'] = obs['z'].astype(float)
    if len(events):
        events['frame'] = events['frame'].astype(int)
    return dict(obs=obs, tracks=tracks, subjects=subjects, events=events, acq=acq, path=path)


def wrap(a):
    """Angle to (-pi, pi]."""
    w = math.atan2(math.sin(a), math.cos(a))
    return math.pi if abs(abs(w) - math.pi) < 1e-9 else w   # a reversal has no sign: report +pi


def sign_test_p(k, n):
    """Exact two-sided binomial test of k successes in n at 1/2: outcomes no more likely than the observed one."""
    if n == 0:
        return NAN
    pmf = [math.comb(n, j) * 0.5 ** n for j in range(n + 1)]
    return min(1.0, sum(p for p in pmf if p <= pmf[k] * (1 + 1e-7)))


def hull(points):
    """Convex hull by the monotone chain. Returns (area, perimeter); a segment counts twice in the perimeter."""
    pts = sorted(set((float(a), float(b)) for a, b in points))
    if len(pts) == 1:
        return 0.0, 0.0
    cross = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for q in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], q) <= 0:
            lower.pop()
        lower.append(q)
    for q in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], q) <= 0:
            upper.pop()
        upper.append(q)
    h = lower[:-1] + upper[:-1]
    if len(h) == 2:
        return 0.0, 2.0 * math.hypot(h[1][0] - h[0][0], h[1][1] - h[0][1])
    area = per = 0.0
    for i in range(len(h)):
        a, b = h[i], h[(i + 1) % len(h)]
        area += a[0] * b[1] - a[1] * b[0]
        per += math.hypot(b[0] - a[0], b[1] - a[1])
    return abs(area) / 2.0, per


def run_lengths(flags, chain_start):
    """Lengths of maximal runs of equal values; a run also ends where chain_start is true."""
    out = {}
    i = 0
    n = len(flags)
    while i < n:
        j = i
        while j + 1 < n and flags[j + 1] == flags[i] and not chain_start[j + 1]:
            j += 1
        out.setdefault(flags[i], []).append(j - i + 1)
        i = j + 1
    return out


def epochs_for(ds, subject_id, frames_all):
    """List of (name, first_frame, last_frame) for a subject; the event frame starts the 'post' epoch."""
    lo, hi = int(frames_all.min()), int(frames_all.max())
    ev = ds['events']
    if len(ev):
        hit = ev[((ev['scope'] == 'subject') & (ev['scope_id'].astype(str) == subject_id)) | (ev['scope'] == 'dataset')]
        if len(hit):
            e = int(hit['frame'].iloc[0])
            return [('baseline', lo, e - 1), ('post', e, hi)]
    return [('all', lo, hi)]


EPS_ZERO = 1e-9   # numerical zero of a range rate, in data units: exact floating equality is not portable
EPS2 = EPS_ZERO ** 2   # a second moment at or below this counts as zero
GRID = 2.0             # side of a grid cell, in length units (a power of two keeps the cell index exact)
MAX_LAG = 20           # largest lag of the curves, in frames
HALF = 0.5             # coverage fraction of the surveillance time
BIN_L = 0.5            # bin width of the distributions of lengths, in length units
BIN_A = math.pi / 12   # bin width of the distributions of angles
DIST_LAGS = (1, 5, 10) # lags of the displacement distributions, in frames
RNG_SEED = 12345       # seed of the generator of the sign-flip null
NULL_B = 999           # sign patterns of the Monte Carlo null
EXACT_MAX = 10         # up to this many increments the null enumerates every sign pattern


def mrg32k3a(seed):
    """L'Ecuyer's combined multiple recursive generator in exact double arithmetic: yields the integer in (0, m1] of each draw."""
    m1, m2 = 4294967087.0, 4294944443.0
    s10, s11, s12, s20, s21, s22 = [float(v) for v in seed]
    while True:
        p1 = 1403580.0 * s11 - 810728.0 * s10
        p1 -= int(p1 / m1) * m1
        if p1 < 0:
            p1 += m1
        s10, s11, s12 = s11, s12, p1
        p2 = 527612.0 * s22 - 1370589.0 * s20
        p2 -= int(p2 / m2) * m2
        if p2 < 0:
            p2 += m2
        s20, s21, s22 = s21, s22, p2
        yield p1 - p2 if p1 > p2 else p1 - p2 + m1


MRG_NORM = 2.328306549295727688e-10
BOOT_B = 999           # bootstrap resamples of the intervals
PERM_B = 999           # relabellings of the Monte Carlo permutation null
PERM_EXACT_MAX = 10000 # up to this many relabellings the permutation null enumerates all of them
_IDX = {}


def boot_indices(n, stream):
    """BOOT_B resamples of n positions (0-based), from draws modulo n; one stream for each of the two groups of a contrast."""
    key = ('b', n, stream)
    if key not in _IDX:
        g = mrg32k3a((RNG_SEED, RNG_SEED + n, RNG_SEED + stream, RNG_SEED + 1, RNG_SEED, RNG_SEED + n))
        for _ in range(20):
            next(g)
        _IDX[key] = (np.array([next(g) for _ in range(BOOT_B * n)]) % n).astype(int).reshape(BOOT_B, n)
    return _IDX[key]


def perm_indices(N):
    """PERM_B permutations of N positions by Fisher-Yates, the swap partner of position i being a draw modulo i + 1."""
    key = ('p', N)
    if key not in _IDX:
        g = mrg32k3a((RNG_SEED + 2, RNG_SEED, RNG_SEED + N, RNG_SEED + N, RNG_SEED, RNG_SEED))
        for _ in range(20):
            next(g)
        P = np.zeros((PERM_B, N), int)
        for b in range(PERM_B):
            p_ = list(range(N))
            for i in range(N - 1, 0, -1):
                j = int(next(g) % (i + 1)); p_[i], p_[j] = p_[j], p_[i]
            P[b] = p_
        _IDX[key] = P
    return _IDX[key]


def comb_indices(N, k):
    key = ('c', N, k)
    if key not in _IDX:
        import itertools
        _IDX[key] = np.array(list(itertools.combinations(range(N), k)), int)
    return _IDX[key]


def qtl(s_, p):
    """Quantile of a sorted array by linear interpolation between order statistics."""
    h = (len(s_) - 1) * p; lo = int(math.floor(h)); hi = min(lo + 1, len(s_) - 1)
    return float(s_[lo] + (h - lo) * (s_[hi] - s_[lo]))


def boot_ci(v):
    """90% percentile interval of the mean of a sorted array."""
    if len(v) < 3:
        return NAN, NAN
    m = np.sort(v[boot_indices(len(v), 0)].mean(axis=1))
    return qtl(m, 0.05), qtl(m, 0.95)


def contrast_pairs(gs, contrasts=None):
    """Index pairs (first, second) of the contrasts to compute among the groups present, gs, in group order. With no declared
    contrasts, every pair (the later group minus the earlier); with `contrasts` (a list of {first, second}), those only, as declared."""
    if not contrasts:
        return [(ia, ib) for ia in range(len(gs)) for ib in range(ia + 1, len(gs))]
    return [(gs.index(c['first']), gs.index(c['second'])) for c in contrasts if c['first'] in gs and c['second'] in gs]


def check_contrasts(contrasts, groups):
    for c in contrasts or []:
        bad = [c.get(k) for k in ('first', 'second') if c.get(k) not in groups]
        if bad or c['first'] == c['second']:
            raise ValueError('declared contrast %r names %s; the groups are %s' % (c, 'no group ' + ', '.join(map(str, bad)) if bad else 'one group twice', ', '.join(groups)))


def infer(tables, subjects, contrasts=None):
    """Summaries per group and contrasts between pairs of groups (every pair, or the declared ones), for each table at its unit of
    inference. A contrast is second minus first."""
    gcol = [c for c in subjects.columns if c not in ('dataset_id', 'subject_id')][0]
    grp = dict(zip(subjects['subject_id'], subjects[gcol].astype(str)))
    gorder = list(dict.fromkeys(grp.values()))      # groups in the order of the subjects table; a contrast is later minus earlier
    check_contrasts(contrasts, gorder)
    srow, crow = [], []
    for T_, uname in tables:
        if not len(T_):
            continue
        cells = {}
        for sid, ep, rf, met, val, un, kind in zip(T_['subject_id'], T_['epoch'], T_['reference'], T_['metric'], T_['value'], T_['unit'], T_['data_kind']):
            if sid in grp:
                c = cells.setdefault((ep, rf, met), dict(unit=un, kind=kind, g={}))
                c['g'].setdefault(grp[sid], []).append(val)
        for (ep, rf, met), c in cells.items():
            gs = [g for g in gorder if g in c['g']]; vv = {}
            for g in gs:
                raw = np.array(c['g'][g], float); v = np.sort(raw[~np.isnan(raw)]); vv[g] = v; n = len(v)
                lo, hi = boot_ci(v)
                srow.append(dict(group=g, epoch=ep, reference=rf, metric=met, unit=c['unit'], n_tracks=n, n_missing=len(raw) - n,
                                 mean=float(v.mean()) if n else NAN, sd=float(v.std(ddof=1)) if n > 1 else NAN, median=qtl(v, 0.5) if n else NAN,
                                 q25=qtl(v, 0.25) if n else NAN, q75=qtl(v, 0.75) if n else NAN, ci90_low=lo, ci90_high=hi, unit_of_inference=uname, data_kind=c['kind']))
            for ia, ib in contrast_pairs(gs, contrasts):
                a, b = vv[gs[ia]], vv[gs[ib]]; n1, n2 = len(a), len(b)
                if n1 < 3 or n2 < 3:
                    continue
                pool = np.sort(np.concatenate([a, b])); N = n1 + n2; tot = float(pool.sum())
                thr = 1e-9 * max(1.0, abs(tot / N)); J_ = 1 - 3 / (4 * (N - 2) - 1)
                d = float(b.mean() - a.mean())
                sp_ = math.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (N - 2))
                gh = J_ * d / sp_ if sp_ > thr else NAN
                A = a[boot_indices(n1, 0)]; Bm = b[boot_indices(n2, 1)]
                db = Bm.mean(axis=1) - A.mean(axis=1)
                sb = np.sqrt(((n1 - 1) * A.var(axis=1, ddof=1) + (n2 - 1) * Bm.var(axis=1, ddof=1)) / (N - 2))
                gb = np.sort((J_ * db / np.where(sb > thr, sb, np.nan))[sb > thr]); db = np.sort(db)
                tol = 1e-9 * max(1e-300, float(np.abs(pool).mean())); ncomb = math.comb(N, n1)
                if ncomb <= PERM_EXACT_MAX:
                    sa = pool[comb_indices(N, n1)].sum(axis=1); kindn = 'exact'; nrel = ncomb
                    cnt = int((np.abs((tot - sa) / n2 - sa / n1) >= abs(d) - tol).sum()); pp = cnt / ncomb; fl = (2 if n1 == n2 else 1) / ncomb
                else:
                    sa = pool[perm_indices(N)[:, :n1]].sum(axis=1); kindn = 'monte_carlo'; nrel = PERM_B
                    cnt = int((np.abs((tot - sa) / n2 - sa / n1) >= abs(d) - tol).sum()); pp = (1 + cnt) / (PERM_B + 1); fl = 1 / (PERM_B + 1)
                Fa = np.searchsorted(a, pool, side='right') / n1; Fb = np.searchsorted(b, pool, side='right') / n2
                w1 = float((np.abs(Fa - Fb)[:-1] * np.diff(pool)).sum())
                crow.append(dict(contrast='%s minus %s' % (gs[ib], gs[ia]), epoch=ep, reference=rf, metric=met, unit=c['unit'], n_first=n1, n_second=n2,
                                 difference=d, difference_ci90_low=qtl(db, 0.05), difference_ci90_high=qtl(db, 0.95), hedges_g=gh,
                                 g_ci90_low=qtl(gb, 0.05) if len(gb) else NAN, g_ci90_high=qtl(gb, 0.95) if len(gb) else NAN,
                                 median_difference=qtl(b, 0.5) - qtl(a, 0.5), wasserstein_1=w1, permutation_p=pp, p_floor=fl, relabellings=nrel, null_kind=kindn,
                                 unit_of_inference=uname, data_kind=c['kind']))
    S = pd.DataFrame(srow); C = pd.DataFrame(crow)
    if len(S):
        S = S.sort_values(['unit_of_inference', 'group', 'epoch', 'reference', 'metric']).reset_index(drop=True)
    if len(C):
        C = C.sort_values(['unit_of_inference', 'contrast', 'epoch', 'reference', 'metric']).reset_index(drop=True)
    return S, C
_SIGNS = {}


def sign_patterns(n):
    """Sign patterns of the null: all 2^n when n <= EXACT_MAX, else NULL_B patterns from bits 8 to 31 of successive draws, row by row."""
    if n not in _SIGNS:
        if n <= EXACT_MAX:
            k = np.arange(2 ** n)[:, None]; j = np.arange(n)[None, :]
            _SIGNS[n] = np.where((k >> j) & 1, 1.0, -1.0)
        else:
            g = mrg32k3a((RNG_SEED + n, RNG_SEED, RNG_SEED, RNG_SEED, RNG_SEED + n, RNG_SEED))
            for _ in range(20):
                next(g)
            D = np.array([next(g) for _ in range(-(-NULL_B * n // 24))])
            i = np.arange(NULL_B * n)
            _SIGNS[n] = np.where(np.floor(D[i // 24] / 2.0 ** (8 + i % 24)) % 2 == 1, 1.0, -1.0).reshape(NULL_B, n)
    return _SIGNS[n]


def signflip_null(inc, eps):
    """Record count, record asymmetry and maximum of the walks made by flipping the signs of the increments."""
    S = sign_patterns(len(inc)); B = S.shape[0]
    y = np.zeros(B); mx = np.zeros(B); mn = np.zeros(B); rmax = np.ones(B); rmin = np.ones(B)
    for j in range(len(inc)):
        y = y + S[:, j] * inc[j]
        rmax += y > mx + eps; rmin += y < mn - eps
        mx = np.maximum(mx, y); mn = np.minimum(mn, y)
    return rmax + rmin, rmin - rmax, mx


HELD_MARGIN = 0.1   # a reference whose steps are zero this much more often than chance explains was not marked anew in every frame


def chance_unmoved(rms, q):
    """Share of steps of length zero expected of a point marked anew in every frame, when its steps have this root mean square and its marks are
    rounded to a lattice q. Per axis, with v the mean square step in units of q^2: 1 - v while steps span one lattice step at most (v < 0.28), else the
    mean of max(0, 1 - |d|/q) over a normal difference d of variance v - 1/6 (the 1/6 is the variance that rounding adds)."""
    if not (rms > 0) or not (q > 0):
        return NAN
    v = 0.5 * (rms / q) ** 2
    if v < 0.28:
        p = 1 - v
    else:
        s = math.sqrt(v - 1 / 6); p = math.erf(1 / (s * math.sqrt(2))) - s * math.sqrt(2 / math.pi) * (1 - math.exp(-0.5 / (s * s)))
    return p * p


def on_lattice(v, q):
    """Whether at least 99% of the coordinates v sit on multiples of q."""
    if not np.isfinite(q) or not q > 0 or not len(v):
        return False
    w = v / q
    return bool(np.mean(np.abs(w - np.round(w)) < 1e-6) >= 0.99)


def recording_lattice(v, own, whole):
    """The lattice of one recording (subject) from its coordinates v: the smallest increment of the recording when its coordinates sit on
    multiples of it, else that of the whole data set on the same condition, else 0 (continuous). Two steps equal to one part in a million are one."""
    if on_lattice(v, own):
        return whole if abs(own - whole) <= 1e-6 * whole else float(own)
    return whole if on_lattice(v, whole) else 0.0


def recording_lattices(metrology):
    """The lattice of every subject, from the metrology table."""
    m = metrology[metrology['quantity'] == 'n0.recording_lattice']
    return dict(zip(m['reference'].astype(str), m['value'].astype(float)))


def marks_metrology(obs, unit, eps=EPS_ZERO, d3=False):
    """Rows of the metrology table that come from the marks alone: the lattice of the data set and of every recording, and the steps of every
    reference. The share of zero steps that chance explains is the mean over the lattices present, weighted by their steps."""
    mrow = []
    od = obs.sort_values(['track_id', 'frame'])
    g1 = od.groupby('track_id')
    dfr = g1['frame'].diff().to_numpy(); ddx = g1['x'].diff().abs().to_numpy(); ddy = g1['y'].diff().abs().to_numpy()
    one = dfr == 1
    qv = np.concatenate([ddx[one], ddy[one]]); qv = qv[qv > eps]; q = float(qv.min()) if len(qv) else NAN
    mrow.append(dict(quantity='n0.quantization_step', reference='', value=q, unit=unit, n=int(len(qv))))
    roles = od['role'].to_numpy(); subj = od['subject_id'].astype(str).to_numpy(); xy = od[['x', 'y']].to_numpy(float); lat = {}
    for s in sorted(set(subj)):
        at = subj == s; w = np.concatenate([ddx[one & at], ddy[one & at]]); w = w[w > eps]; v = np.concatenate([xy[at, 0], xy[at, 1]])
        lat[s] = recording_lattice(v, float(w.min()) if len(w) else NAN, q)
        mrow.append(dict(quantity='n0.recording_lattice', reference=s, value=lat[s], unit=unit, n=int(len(v))))
    qs = np.array([lat[s] or q for s in subj], dtype=float)
    if d3:                                          # the spacing of the planes is a lattice of its own
        ddz = g1['z'].diff().abs().to_numpy(); zz = od['z'].to_numpy(float); w = ddz[one]; w = w[w > eps]; qz = float(w.min()) if len(w) else NAN; latz = {}
        mrow.append(dict(quantity='n0.quantization_step.z', reference='', value=qz, unit=unit, n=int(len(w))))
        for s in sorted(set(subj)):
            at = subj == s; w = ddz[one & at]; w = w[w > eps]; latz[s] = recording_lattice(zz[at], float(w.min()) if len(w) else NAN, qz)
            mrow.append(dict(quantity='n0.recording_lattice.z', reference=s, value=latz[s], unit=unit, n=int(at.sum())))
        qsz = np.nan_to_num(np.array([latz[s] or qz for s in subj], dtype=float))
    for role in sorted(set(r_ for r_ in roles if r_.startswith('reference:'))):
        sel = one & (roles == role)
        st = np.hypot(ddx[sel], ddy[sel]); nm_ = role.split(':', 1)[1]; rms = float(np.sqrt((st ** 2).mean())) if len(st) else NAN
        mrow.append(dict(quantity='n0.reference_jitter.rms_step', reference=nm_, value=rms, unit=unit, n=int(len(st))))
        mrow.append(dict(quantity='n0.reference_jitter.share_of_steps_moved', reference=nm_, value=float((st > eps).mean()) if len(st) else NAN, unit='1', n=int(len(st))))
        part = [(int((qs[sel] == u).sum()), chance_unmoved(float(np.sqrt((st[qs[sel] == u] ** 2).mean())), u)) for u in sorted(set(qs[sel][np.isfinite(qs[sel])]))]
        chance = sum(k * c for k, c in part if c == c) / sum(k for k, _ in part) if any(c == c for _, c in part) else NAN
        if d3:
            sz = ddz[sel]; mrow.append(dict(quantity='n0.reference_jitter.rms_step_plane', reference=nm_, value=rms, unit=unit, n=int(len(st))))
            mrow.append(dict(quantity='n0.reference_jitter.rms_step_z', reference=nm_, value=float(np.sqrt((sz ** 2).mean())) if len(sz) else NAN, unit=unit, n=int(len(st))))
            k = pc = 0.0
            for a_, b_ in sorted(set(zip(qs[sel][np.isfinite(qs[sel])], qsz[sel][np.isfinite(qs[sel])]))) if len(st) else []:      # plane and z are unmoved together
                at = (qs[sel] == a_) & (qsz[sel] == b_); c1 = chance_unmoved(float(np.sqrt((st[at] ** 2).mean())), a_)
                rz = float(np.sqrt((sz[at] ** 2).mean())); c2 = 1.0 if rz <= eps else math.sqrt(chance_unmoved(rz * math.sqrt(2), b_))
                k += at.sum(); pc += at.sum() * c1 * c2 if c1 == c1 else 0.0
            chance = pc / k if k and chance == chance else NAN; st = np.sqrt(st ** 2 + sz ** 2); rms = float(np.sqrt((st ** 2).mean())) if len(st) else NAN
            for r_ in mrow:                                     # the two rows above are of the steps in space
                if r_['reference'] == nm_ and r_['quantity'] == 'n0.reference_jitter.rms_step':
                    r_['value'] = rms
                if r_['reference'] == nm_ and r_['quantity'] == 'n0.reference_jitter.share_of_steps_moved':
                    r_['value'] = float((st > eps).mean()) if len(st) else NAN
        mrow.append(dict(quantity='n0.reference_jitter.unmoved_by_chance', reference=nm_, value=chance, unit='1', n=int(len(st))))
    return mrow


def reference_marks(metrology):
    """Per reference: root-mean-square step, share of steps of length zero, the share that chance explains, and whether its marks tell the marking
    error: it moves, and is unmoved at most HELD_MARGIN more often than chance explains. Otherwise marks were copied from frame to frame."""
    val = {(q, r): v for q, r, v in zip(metrology['quantity'], metrology['reference'], metrology['value'])}; out = {}
    for (q, r), v in val.items():
        if q == 'n0.reference_jitter.rms_step' and np.isfinite(v):
            z = 1 - val[('n0.reference_jitter.share_of_steps_moved', r)]; c = val[('n0.reference_jitter.unmoved_by_chance', r)]
            out[r] = dict(rms=float(v), unmoved=float(z), chance=float(c), usable=bool(v > 0 and z <= c + HELD_MARGIN))
    return out


def compute(ds, eps=EPS_ZERO, summaries=True):
    """Every table of the metric engine from a data set of read_dataset: a dict of data frames (steps, steps_reference, track_metrics_long,
    unit_metrics_long, field_metrics_long, curves, distributions, metrology, summaries, contrasts, selftest). eps is the numerical zero in data units."""
    obs, tracks, dt = ds['obs'], ds['tracks'], float(ds['acq']['frame_interval'])
    L, T = ds['acq']['length_unit'], ds['acq']['time_unit']
    AX = space.axes(ds); nd = len(AX); d3 = nd == 3; IS = 'not_defined_in_space'; hand = space.handedness(ds['acq']) if d3 else 1.0; into = -1.0 if ds['acq'].get('z_orientation') == 'out_of_sample' else 1.0
    pos = {tid: g.sort_values('frame', kind='stable') for tid, g in obs.groupby('track_id', sort=True)}
    refs = tracks[tracks['role'].str.startswith('reference:')]
    frames_all = obs['frame']
    steps, steps_ref, metrics = [], [], []
    store = {}      # (subject, unit, epoch, first frame, last frame) -> per-tip data, for the metrics of a unit
    curves = []; nshare = {}    # reference name -> range rates and the part of each that the reference's own step makes
    dcount = {}; dist_kind = {}

    def dadd(subject, epoch, ref, name, b, kind):
        key = (subject, epoch, ref, name, int(b)); dcount[key] = dcount.get(key, 0) + 1; dist_kind[key] = kind

    def abin(a):
        return min(23, int(math.floor((a + math.pi + 1e-9) / BIN_A)))

    def add2(tid, row, epoch, ref, metric, value, unit, n, need=1):
        if d3 and metric in space.PLANE_ONLY:
            return add(tid, row, epoch, ref, metric, NAN, unit, n, IS)
        v = NAN if value is None else float(value)
        add(tid, row, epoch, ref, metric, v, unit, n, '' if not math.isnan(v) else ('too_few_steps' if n < need else 'not_defined_for_epoch'))

    def add(tid, row, epoch, ref, metric, value, unit, n, reason=''):
        v = NAN if value is None else float(value)
        if math.isnan(v) and not reason:
            reason = 'too_few_steps'
        metrics.append(dict(dataset_id=ds['acq'].get('dataset_id', ''), subject_id=row['subject_id'], unit_id=row['unit_id'], track_id=tid, epoch=epoch,
                            reference=ref, metric=metric, value=v, unit=unit, n_steps=int(n), noise_floor=NAN, recoverable='unknown',
                            na_reason=reason if math.isnan(v) else '', mode='standard', data_kind=row['data_kind']))

    for _, tr in tracks[tracks['role'] == 'tip'].sort_values('track_id', kind='stable').iterrows():
        tid = tr['track_id']
        if tid not in pos:
            continue
        g = pos[tid]
        kind = g['data_kind'].iloc[0]
        row = dict(subject_id=tr['subject_id'], unit_id=tr['unit_id'], data_kind=kind)
        my_refs = refs[((refs['scope'] == 'unit') & (refs['unit_id'] == tr['unit_id'])) | ((refs['scope'] == 'subject') & (refs['subject_id'] == tr['subject_id'])) | (refs['scope'] == 'dataset')]
        for epoch, f_lo, f_hi in epochs_for(ds, tr['subject_id'], frames_all):
            e = g[(g['frame'] >= f_lo) & (g['frame'] <= f_hi)]
            fr = e['frame'].to_numpy(); xy = e[AX].to_numpy()
            n_obs = len(fr)
            if n_obs == 0:
                continue
            consec = np.where(np.diff(fr) == 1)[0] if n_obs > 1 else np.array([], int)
            u = xy[consec + 1] - xy[consec] if len(consec) else np.zeros((0, nd))
            ln = space.norm(u)
            sp = ln / dt
            hd = np.array([math.atan2(a[1], a[0]) if l > 0 else NAN for a, l in zip(u, ln)])
            turn = np.full(len(consec), NAN)
            for j in range(len(consec) - 1):
                if consec[j + 1] == consec[j] + 1 and ln[j] > 0 and ln[j + 1] > 0:
                    turn[j] = space.angle(u[j], u[j + 1]) if d3 else wrap(hd[j + 1] - hd[j])
            acc, jrk, kpa = cards.step_extras(u, consec, turn, ln, dt)
            for j, i in enumerate(consec):
                steps.append(dict(track_id=tid, epoch=epoch, frame0=int(fr[i]), dx=u[j, 0], dy=u[j, 1], planar_speed=sp[j], heading=hd[j], turning_angle=turn[j],
                                  acceleration_x=acc[j, 0], acceleration_y=acc[j, 1], jerk_x=jrk[j, 0], jerk_y=jrk[j, 1], path_curvature=kpa[j], data_kind=kind))
                if d3:
                    steps[-1].update(dz=u[j, 2], elevation=math.atan2(u[j, 2], math.hypot(u[j, 0], u[j, 1])) if ln[j] > 0 else NAN, acceleration_z=acc[j, 2], jerk_z=jrk[j, 2])
            ns = len(consec)
            has_gap = n_obs >= 2 and (fr[-1] - fr[0] + 1) != n_obs
            span = fr[-1] - fr[0] + 1
            add(tid, row, epoch, '', 'n0.gap_fraction', (span - n_obs) / span, '1', ns)
            add(tid, row, epoch, '', 'n0.track_completeness', n_obs / (f_hi - f_lo + 1), '1', ns)
            path = float(ln.sum()) if ns else NAN
            net = float(space.norm(xy[-1] - xy[0])) if n_obs >= 2 else NAN
            add(tid, row, epoch, '', 'n2.path_length', path, L, ns)
            add(tid, row, epoch, '', 'n2.net_displacement', net, L, ns)
            add(tid, row, epoch, '', 'n2.global_velocity', net / ((fr[-1] - fr[0]) * dt) if n_obs >= 2 else NAN, L + '/' + T, ns)
            if has_gap:
                add(tid, row, epoch, '', 'n2.straightness', NAN, '1', ns, 'gap_policy')
            else:
                add(tid, row, epoch, '', 'n2.straightness', net / path if ns and path > 0 else NAN, '1', ns)
            if n_obs >= 2:
                dmax = 0.0
                for a in range(n_obs - 1):
                    dd = space.norm(xy[a + 1:] - xy[a]).max()
                    dmax = max(dmax, float(dd))
                c = xy.mean(axis=0)
                rg = math.sqrt(float(((xy - c) ** 2).sum(axis=1).mean())); rg = rg if rg > EPS_ZERO else 0.0      # a point that never moves has none
            else:
                dmax = rg = NAN
            add(tid, row, epoch, '', 'n2.amplitude', dmax, L, ns)
            add(tid, row, epoch, '', 'n2.radius_of_gyration', rg, L, ns)
            add(tid, row, epoch, '', 'n3.mean_speed', sp.mean() if ns else NAN, L + '/' + T, ns)
            add(tid, row, epoch, '', 'n3.median_speed', float(np.median(sp)) if ns else NAN, L + '/' + T, ns)
            add(tid, row, epoch, '', 'n3.speed_cv', sp.std(ddof=1) / sp.mean() if ns >= 2 and sp.mean() > 0 else NAN, '1', ns)
            add(tid, row, epoch, '', 'n3.pause_fraction', float((sp == 0).mean()) if ns else NAN, '1', ns)
            chain0 = [j == 0 or consec[j] != consec[j - 1] + 1 for j in range(ns)]          # a step that starts a gap-free chain
            pj = [j for j in range(ns - 1) if consec[j + 1] == consec[j] + 1]                # consecutive step pairs (j, j + 1)
            if has_gap:
                add(tid, row, epoch, '', 'n2.tortuosity', NAN, '1', ns, 'gap_policy')
            else:
                add2(tid, row, epoch, '', 'n2.tortuosity', path / net if ns and net > 0 else NAN, '1', ns)
            H3 = space.hull3(xy) if d3 and n_obs >= 2 else None; ha, hp = (H3['area'], NAN) if H3 else (hull(xy) if n_obs >= 2 else (NAN, NAN))
            add(tid, row, epoch, '', 'n2.convex_hull_area', ha, L + '^2', ns)
            add(tid, row, epoch, '', 'n2.convex_hull_perimeter', hp, L, ns, IS if d3 else '')
            if d3:
                dur_ = float(fr[-1] - fr[0]) * dt; zz = xy[:, 2]
                add(tid, row, epoch, '', 'n2.convex_hull_volume', H3['volume'] if H3 else NAN, L + '^3', ns)
                add2(tid, row, epoch, '', 'n2.explored_volume_rate', space.explored_volume(xy) / dur_ if dur_ > 0 else NAN, L + '^3/' + T, ns)
                add(tid, row, epoch, '', 'n21.tip_depth.mean', into * float(zz.mean()), L, ns)
                add2(tid, row, epoch, '', 'n21.tip_depth.rate', into * float(u[:, 2].mean()) / dt if ns else NAN, L + '/' + T, ns)
            add2(tid, row, epoch, '', 'n3.fano_factor', ln.var(ddof=1) / ln.mean() if ns >= 2 and ln.mean() > 0 else NAN, L, ns, 2)
            add2(tid, row, epoch, '', 'n3.duty_cycle', float((sp > 0).mean()) if ns else NAN, '1', ns)
            rl = run_lengths([bool(v > 0) for v in sp], chain0) if ns else {}
            add2(tid, row, epoch, '', 'n3.run_durations.mean', float(np.mean(rl[True])) * dt if True in rl else NAN, T, ns)
            add2(tid, row, epoch, '', 'n3.pause_durations.mean', float(np.mean(rl[False])) * dt if False in rl else NAN, T, ns)
            if pj:
                ds_ = np.array([sp[j + 1] - sp[j] for j in pj]); m2 = float((ds_ ** 2).mean())
                tirr = float((ds_ ** 3).mean()) / m2 ** 1.5 if m2 > EPS2 else NAN
            else:
                tirr = NAN
            add2(tid, row, epoch, '', 'n3.time_irreversibility', tirr, '1', ns, 2)
            add2(tid, row, epoch, '', 'n5.drift_velocity', float(space.norm(u.mean(axis=0))) / dt if ns else NAN, L + '/' + T, ns)
            at = {int(f): i for i, f in enumerate(fr)}
            msd = []
            for k in (1, 2, 3, 4):
                sq = [((xy[at[f + k]] - xy[i]) ** 2).sum() for f, i in at.items() if f + k in at]
                msd.append(float(np.mean(sq)) if sq else NAN)
            add2(tid, row, epoch, '', 'n5.msd.lag1', msd[0], L + '^2', ns)
            if all((not math.isnan(v)) and v > 0 for v in msd):
                lx = np.log(np.array([1.0, 2.0, 3.0, 4.0])); ly = np.log(np.array(msd))
                alpha = float(((lx - lx.mean()) * (ly - ly.mean())).sum() / ((lx - lx.mean()) ** 2).sum())
            else:
                alpha = NAN
            add2(tid, row, epoch, '', 'n5.anomalous_exponent', alpha, '1', ns)
            for m_, v_, u_, n_, k_ in cards.kinematic(xy, fr, consec, sp, dt, L, T) + cards.kinematic2(xy, fr, consec, ln, turn, dt, L, T):
                add2(tid, row, epoch, '', m_, v_, u_, n_, k_)
            den = float((ln ** 2).mean()) if ns else 0.0
            add2(tid, row, epoch, '', 'n5.velocity_autocorrelation.lag1', float(np.mean([(u[j] * u[j + 1]).sum() for j in pj])) / den if pj and den > 0 else NAN, '1', ns, 2)
            tn = turn[~np.isnan(turn)]
            add2(tid, row, epoch, '', 'n5.turning_angle_distribution.mean_cosine', float(np.cos(tn).mean()) if len(tn) else NAN, '1', ns, 2)
            if ns >= 2:
                r2 = ((u - u.mean(axis=0)) ** 2).sum(axis=1)
                ngp = float((r2 ** 2).mean()) / ((5 / 3 if d3 else 2) * float(r2.mean()) ** 2) - 1 if r2.mean() > EPS2 else NAN
            else:
                ngp = NAN
            add2(tid, row, epoch, '', 'n5.non_gaussian_parameter', ngp, '1', ns, 2)
            hh = hd[~np.isnan(hd)]
            add2(tid, row, epoch, '', 'n16.rotational_isotropy.resultant_length', (float(space.norm((u[ln > 0] / ln[ln > 0][:, None]).mean(axis=0))) if d3 else math.hypot(float(np.cos(hh).mean()), float(np.sin(hh).mean()))) if len(hh) else NAN, '1', ns)
            tm = tn
            if d3:                                  # the signed angle of a path in space is its torsion
                tm = np.array([space.torsion(u[j], u[j + 1], u[j + 2]) for j in range(ns - 2) if consec[j + 2] == consec[j] + 2]); tm = hand * tm[~np.isnan(tm)]
                if len(tm) >= 3:                    # a torsion of half a turn has no sign: it counts half on each side
                    tm = np.concatenate([tm, np.where(np.abs(tm) >= math.pi, -tm, tm)])
            if len(tm) >= 3:
                c0 = tm - tm.mean(); v2 = float((c0 ** 2).mean())
                skew = float((c0 ** 3).mean()) / v2 ** 1.5 if v2 > EPS2 else NAN
            else:
                skew = NAN
            add2(tid, row, epoch, '', 'n16.mirror_asymmetry', skew, '1', ns, 3)
            mv = ln[ln > 0]
            sinu = NAN
            if len(mv) >= 2 and len(tn) >= 1:
                pbar = float(mv.mean()); bcv = float(mv.std(ddof=1)) / pbar; cbar = float(np.cos(tn).mean())
                if 1 - cbar > 1e-9:
                    den_s = pbar * ((1 + cbar) / (1 - cbar) + bcv ** 2)
                    sinu = 2.0 / math.sqrt(den_s) if den_s > EPS2 else NAN   # reversals of equal steps: not defined
            add2(tid, row, epoch, '', 'n2.sinuosity', sinu, L + '^-0.5', ns, 2)
            chain_id = np.cumsum(chain0) if ns else np.array([], int)
            ev = [j for j in range(ns) if sp[j] > 0]
            iv, iv_pairs = [], []
            iv_prev_chain = None
            for a_, b_ in zip(ev[:-1], ev[1:]):
                if chain_id[a_] == chain_id[b_]:
                    iv.append(float(fr[consec[b_]] - fr[consec[a_]]))
                    if len(iv) >= 2 and iv_prev_chain == chain_id[a_]:
                        iv_pairs.append((iv[-2], iv[-1]))
                    iv_prev_chain = chain_id[a_]
                else:
                    iv_prev_chain = None
            burst = NAN
            if len(iv) >= 2:
                nn = len(iv); mu_i = float(np.mean(iv)); rr_ = float(np.std(iv)) / mu_i
                den_b = (math.sqrt(nn + 1) - 2) * rr_ + math.sqrt(nn - 1)
                if den_b > 1e-12:
                    burst = (math.sqrt(nn + 1) * rr_ - math.sqrt(nn - 1)) / den_b
            add2(tid, row, epoch, '', 'n3.burstiness', burst, '1', ns, 3)
            memc = NAN
            if len(iv_pairs) >= 2:
                a1 = np.array([q_[0] for q_ in iv_pairs]); b1 = np.array([q_[1] for q_ in iv_pairs])
                if a1.var() > EPS2 and b1.var() > EPS2:
                    memc = float(((a1 - a1.mean()) * (b1 - b1.mean())).mean()) / math.sqrt(float(a1.var()) * float(b1.var()))
            add2(tid, row, epoch, '', 'n3.memory_coefficient', memc, '1', ns, 4)
            act = NAN
            if ns >= 3 and float(sp.var()) > EPS2:
                f0 = {int(fr[i]): j for j, i in enumerate(consec)}; m_s = float(sp.mean()); v_s = float(sp.var()); act = 0.0
                for k in range(1, min(ns, 31)):
                    pr = [(j, f0[f + k]) for f, j in f0.items() if f + k in f0]
                    if not pr:
                        break
                    ac = float(np.mean([(sp[a_] - m_s) * (sp[b_] - m_s) for a_, b_ in pr])) / v_s
                    if ac <= 0:
                        break
                    act += ac * dt
            add2(tid, row, epoch, '', 'n3.autocorrelation_time', act, T, ns, 3)
            pat = {}
            for j in range(ns - 2):
                if consec[j + 1] == consec[j] + 1 and consec[j + 2] == consec[j] + 2:
                    v3 = (sp[j], sp[j + 1], sp[j + 2])
                    code = tuple(sum(1 for b_ in range(3) if v3[b_] < v3[a_] - eps) + sum(1 for b_ in range(a_) if abs(v3[b_] - v3[a_]) <= eps) for a_ in range(3))
                    pat[code] = pat.get(code, 0) + 1
            if pat:
                tot = sum(pat.values()); pent = -sum(c_ / tot * math.log(c_ / tot) for c_ in pat.values()) / math.log(6.0)
            else:
                pent = NAN
            add2(tid, row, epoch, '', 'n3.permutation_entropy', pent, '1', ns, 3)
            if has_gap:
                add(tid, row, epoch, '', 'n15.hull_perimeter_ratio', NAN, '1', ns, IS if d3 else 'gap_policy')
                add(tid, row, epoch, '', 'n15.hull_area_ratio', NAN, '1', ns, 'gap_policy')
                if d3:
                    add(tid, row, epoch, '', 'n15.hull_volume_ratio', NAN, '1', ns, 'gap_policy')
            else:
                hpr = har = hvr = NAN
                if ns >= 2:
                    s2_ = float((ln ** 2).mean()) / nd
                    if d3 and s2_ > EPS2:
                        har, hvr = space.hull_ratios(H3, s2_, ns)
                    elif s2_ > EPS2:
                        sg_ = math.sqrt(s2_)
                        hpr = hp / (math.sqrt(2 * math.pi) * sg_ * sum(k ** -0.5 for k in range(1, ns + 1)))
                        har = ha / (s2_ / 2.0 * sum(1.0 / math.sqrt(i * j) for i in range(1, ns + 1) for j in range(1, ns - i + 1)))
                add2(tid, row, epoch, '', 'n15.hull_perimeter_ratio', hpr, '1', ns, 2)
                add2(tid, row, epoch, '', 'n15.hull_area_ratio', har, '1', ns, 2)
                if d3:
                    add2(tid, row, epoch, '', 'n15.hull_volume_ratio', hvr, '1', ns, 3)
            cells = [tuple(int(math.floor(a_ / GRID)) for a_ in p_) for p_ in xy]
            if has_gap:
                add(tid, row, epoch, '', 'n18.search_efficiency', NAN, L + '^2' if d3 else L, ns, 'gap_policy')
            else:
                add2(tid, row, epoch, '', 'n18.search_efficiency', len(set(cells)) * GRID ** nd / path if ns and path > 0 else NAN, L + '^2' if d3 else L, ns)
            seen = set(); rev = 0
            for i in range(n_obs):
                if i > 0 and fr[i] - fr[i - 1] == 1 and cells[i] in seen:
                    rev += 1
                seen.add(cells[i])
            add2(tid, row, epoch, '', 'n18.revisit_rate', rev / ns if ns else NAN, '1', ns)
            for k in range(1, MAX_LAG + 1):
                sq = [((xy[at[f + k]] - xy[i]) ** 2).sum() for f, i in at.items() if f + k in at]
                if sq:
                    curves.append(dict(track_id=tid, epoch=epoch, curve='n5.msd', lag=k, value=float(np.mean(sq)), n_pairs=len(sq), unit=L + '^2', data_kind=kind))
            sf0 = {int(fr[i]): j for j, i in enumerate(consec)}
            for k in range(0, MAX_LAG + 1):
                pr = [(j, sf0[f + k]) for f, j in sf0.items() if f + k in sf0]
                if pr:
                    curves.append(dict(track_id=tid, epoch=epoch, curve='n5.velocity_autocorrelation', lag=k,
                                       value=float(np.mean([(u[a_] * u[b_]).sum() for a_, b_ in pr])) / dt ** 2, n_pairs=len(pr), unit=L + '^2/' + T + '^2', data_kind=kind))
            # ---- distributions of a track, counted per subject and epoch
            for k in DIST_LAGS:
                for f, i in at.items():
                    if f + k in at:
                        r_ = float(space.norm(xy[at[f + k]] - xy[i]))
                        dadd(row['subject_id'], epoch, '', 'n5.displacement_distribution.lag%d' % k, math.floor((r_ + eps) / BIN_L), kind)
            for a_ in tn:
                dadd(row['subject_id'], epoch, '', 'n5.turning_angle_distribution', abin(float(a_)), kind)
            for i in range(1, n_obs):
                if fr[i] - fr[i - 1] > 1:
                    dadd(row['subject_id'], epoch, '', 'n0.gap_length_spectrum', int(fr[i] - fr[i - 1] - 1), kind)
            commit = {}
            ref_series = {}

            for _, rf in my_refs.sort_values('track_id', kind='stable').iterrows():
                if rf['track_id'] not in pos:
                    continue
                name = rf['role'].split(':', 1)[1]
                q = pos[rf['track_id']].set_index('frame')[AX]
                have = np.array([f in q.index for f in fr])
                if not have.any():
                    continue
                qxy = np.full((n_obs, nd), NAN)
                qxy[have] = q.loc[fr[have]].to_numpy()
                d = space.norm(xy - qxy)
                ok = np.array([have[i] and have[i + 1] for i in consec], bool) if ns else np.array([], bool)
                idx = consec[ok]
                rho = (d[idx + 1] - d[idx]) / dt
                uu, ll = u[ok], ln[ok]
                tang, cosv = np.full(len(idx), NAN), np.full(len(idx), NAN)
                bear = np.full(len(idx), NAN); hdk = hd[ok]
                beta = [math.atan2(xy[i, 1] - qxy[i, 1], xy[i, 0] - qxy[i, 0]) if d[i] > 0 else NAN for i in range(n_obs)]
                two = sorted(my_refs['role']) if len(my_refs) == 2 else None
                if two and not d3:                  # side of the axis from the first reference (alphabetical) to the second
                    ax = [pos[my_refs[my_refs['role'] == r_]['track_id'].iloc[0]].set_index('frame')[['x', 'y']].reindex(fr).to_numpy() for r_ in two]
                    cr_ = (ax[1][:, 0] - ax[0][:, 0]) * (xy[:, 1] - ax[0][:, 1]) - (ax[1][:, 1] - ax[0][:, 1]) * (xy[:, 0] - ax[0][:, 0])
                    side = [NAN if math.isnan(v_) else (1.0 if v_ > eps else -1.0 if v_ < -eps else 0.0) for v_ in cr_]
                else:
                    side = [NAN] * n_obs
                held = space.norm(xy[idx + 1] - qxy[idx]); nshare.setdefault(name, []).append((rho, (d[idx + 1] - held) / dt))
                for j, i in enumerate(idx):
                    follow = j + 1 < len(idx) and idx[j + 1] == i + 1
                    if d[i] > 0:
                        er = (xy[i] - qxy[i]) / d[i]
                        tang[j] = float(space.norm(space.cross(er, uu[j]))) / dt if d3 else (er[0] * uu[j, 1] - er[1] * uu[j, 0]) / dt
                        if ll[j] > 0:
                            cosv[j] = float(np.dot(uu[j], qxy[i] - xy[i])) / (ll[j] * d[i])
                            bear[j] = space.angle(uu[j], qxy[i] - xy[i]) if d3 else wrap(math.atan2(qxy[i, 1] - xy[i, 1], qxy[i, 0] - xy[i, 0]) - hdk[j])
                    cls = 'outward' if rho[j] > eps else ('inward' if rho[j] < -eps else 'zero')
                    steps_ref.append(dict(track_id=tid, epoch=epoch, reference=name, frame0=int(fr[i]), range0=d[i], range1=d[i + 1], range_rate=rho[j],
                                          tangential_rate=tang[j], directional_cosine=cosv[j], bearing=bear[j], radial_class=cls,
                                          relative_dx=uu[j, 0] - (qxy[i + 1, 0] - qxy[i, 0]), relative_dy=uu[j, 1] - (qxy[i + 1, 1] - qxy[i, 1]),
                                          radial_acceleration=(rho[j + 1] - rho[j]) / dt if follow else NAN,
                                          angular_velocity=(space.angle(xy[i] - qxy[i], xy[i + 1] - qxy[i + 1]) if d3 else wrap(beta[i + 1] - beta[i])) / dt if d[i] > 0 and d[i + 1] > 0 else NAN, axis_side=side[i], data_kind=kind))
                    if d3:
                        w_ = qxy[i] - xy[i]
                        steps_ref[-1].update(relative_dz=uu[j, 2] - (qxy[i + 1, 2] - qxy[i, 2]), target_azimuth=math.atan2(w_[1], w_[0]) if d[i] > 0 else NAN,
                                             target_elevation=math.atan2(w_[2], math.hypot(w_[0], w_[1])) if d[i] > 0 else NAN)
                nr = len(idx)
                cls = np.where(rho > eps, 1, np.where(rho < -eps, -1, 0))
                pairs = [(a, b) for a, b in zip(range(nr - 1), range(1, nr)) if idx[b] == idx[a] + 1]
                add(tid, row, epoch, name, 'n4.zero_rate_fraction', float((cls == 0).mean()) if nr else NAN, '1', nr)
                add(tid, row, epoch, name, 'n4.radial_persistence', 1 - float(np.mean([cls[a] != cls[b] for a, b in pairs])) if pairs else NAN, '1', nr)
                add(tid, row, epoch, name, 'n4.growth_velocity', rho[cls == 1].mean() if (cls == 1).any() else NAN, L + '/' + T, nr, '' if (cls == 1).any() else 'not_defined_for_epoch')
                add(tid, row, epoch, name, 'n4.shrink_velocity', -rho[cls == -1].mean() if (cls == -1).any() else NAN, L + '/' + T, nr, '' if (cls == -1).any() else 'not_defined_for_epoch')
                add(tid, row, epoch, name, 'n6.approach_rate', -rho.mean() if nr else NAN, L + '/' + T, nr)
                wd = np.where(have)[0]
                if has_gap:
                    add(tid, row, epoch, name, 'n6.chemotactic_index', NAN, '1', nr, 'gap_policy')
                else:
                    add(tid, row, epoch, name, 'n6.chemotactic_index', (d[wd[0]] - d[wd[-1]]) / path if ns and path > 0 and len(wd) >= 2 else NAN, '1', nr)
                cv = cosv[~np.isnan(cosv)]
                add(tid, row, epoch, name, 'n6.taxis_index', cv.mean() if len(cv) else NAN, '1', nr)
                nz = rho[np.abs(rho) > eps]
                add(tid, row, epoch, name, 'n15.sign_test_drift', sign_test_p(int((nz > 0).sum()), len(nz)), '1', nr)
                if nr >= 3 and pairs:
                    m = rho.mean(); den = float(((rho - m) ** 2).sum())
                    r1 = float(sum((rho[a] - m) * (rho[b] - m) for a, b in pairs)) / den if den > 0 else NAN
                else:
                    r1 = NAN
                add(tid, row, epoch, name, 'n15.increment_autocorrelation', r1, '1', nr, '' if not math.isnan(r1) else ('not_defined_for_epoch' if nr >= 3 else 'too_few_steps'))
                dd = d[have]; m = len(dd)
                add2(tid, row, epoch, name, 'n2.outreach_ratio', float(dd.max() / dd.mean()) if dd.mean() > 0 else NAN, '1', nr, 0)
                add2(tid, row, epoch, name, 'n4.state_occupancy.outward', float((cls == 1).mean()) if nr else NAN, '1', nr)
                add2(tid, row, epoch, name, 'n4.state_occupancy.inward', float((cls == -1).mean()) if nr else NAN, '1', nr)
                rchain = [j == 0 or idx[j] != idx[j - 1] + 1 for j in range(nr)]
                cat = res = 0; last = 0
                for j in range(nr):
                    if rchain[j]:
                        last = 0
                    if cls[j] == -1 and last == 1:
                        cat += 1
                    if cls[j] == 1 and last == -1:
                        res += 1
                    if cls[j] != 0:
                        last = int(cls[j])
                n_out, n_in = int((cls == 1).sum()), int((cls == -1).sum())
                add2(tid, row, epoch, name, 'n4.catastrophe_frequency', cat / (n_out * dt) if n_out else NAN, '1/' + T, nr)
                add2(tid, row, epoch, name, 'n4.rescue_frequency', res / (n_in * dt) if n_in else NAN, '1/' + T, nr)
                dw = run_lengths([int(c) for c in cls], rchain) if nr else {}
                for code, lab in ((1, 'outward'), (0, 'zero'), (-1, 'inward')):
                    add2(tid, row, epoch, name, 'n4.dwell_time_distribution.mean_' + lab, float(np.mean(dw[code])) * dt if code in dw else NAN, T, nr)
                cnt = {(a, b): 0 for a in (1, 0, -1) for b in (1, 0, -1)}
                for a, b in pairs:
                    cnt[(int(cls[a]), int(cls[b]))] += 1
                npair = len(pairs)
                if npair:
                    h = 0.0
                    for a in (1, 0, -1):
                        na = sum(cnt[(a, b)] for b in (1, 0, -1))
                        for b in (1, 0, -1):
                            if cnt[(a, b)]:
                                h -= (na / npair) * (cnt[(a, b)] / na) * math.log2(cnt[(a, b)] / na)
                    flux = (cnt[(1, 0)] - cnt[(0, 1)] + cnt[(0, -1)] - cnt[(-1, 0)] + cnt[(-1, 1)] - cnt[(1, -1)]) / (3.0 * npair)
                else:
                    h = flux = NAN
                add2(tid, row, epoch, name, 'n4.entropy_rate', h, 'bits/step', nr, 2)
                add2(tid, row, epoch, name, 'n4.cycle_flux', flux, '1/step', nr, 2)
                if has_gap:
                    add(tid, row, epoch, name, 'n6.forward_migration_index', NAN, '1', nr, 'gap_policy')
                else:
                    fmi = NAN
                    if have[0] and ns and path > 0 and d[0] > 0:
                        ex = (qxy[0] - xy[0]) / d[0]
                        fmi = float((u * ex).sum(axis=1).sum()) / path
                    add2(tid, row, epoch, name, 'n6.forward_migration_index', fmi, '1', nr)
                if nr >= 3:
                    xs, ys = d[idx], sp[ok]
                    vx = float(((xs - xs.mean()) ** 2).sum())
                    ortho = float(((xs - xs.mean()) * (ys - ys.mean())).sum()) / vx if vx > EPS2 else NAN
                else:
                    ortho = NAN
                add2(tid, row, epoch, name, 'n6.orthokinesis_index', ortho, '1/' + T, nr, 3)
                if m >= 2:
                    rmax = 1 + sum(1 for i in range(1, m) if dd[i] > dd[:i].max() + eps)
                    rmin = 1 + sum(1 for i in range(1, m) if dd[i] < dd[:i].min() - eps)
                    uu_ = 1.0
                    for j in range(1, m):
                        uu_ *= (2 * j - 1) / (2 * j)
                    exp_rec = 2.0 * (2 * (m - 1) + 1) * uu_
                    occ = float((dd[1:] > dd[0] + eps).mean()); tmax = int(np.argmax(dd >= dd.max() - eps)) / (m - 1)
                    inc = np.diff(dd); sg = math.sqrt(float((inc ** 2).mean()))
                    mexc = float((dd - dd[0]).max()) / sg if sg > EPS_ZERO else NAN
                else:
                    rmax = rmin = exp_rec = occ = tmax = mexc = NAN
                add2(tid, row, epoch, name, 'n15.record_count', rmax + rmin if m >= 2 else NAN, 'count', nr, 0)
                add2(tid, row, epoch, name, 'n15.record_asymmetry', rmin - rmax if m >= 2 else NAN, 'count', nr, 0)
                add2(tid, row, epoch, name, 'n15.record_count.expected_continuous', exp_rec, 'count', nr, 0)
                add2(tid, row, epoch, name, 'n15.arcsine_occupation', occ, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.time_of_maximum', tmax, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.maximum_excursion', mexc, '1', nr)
                sgn = np.sign(nz)
                n1, n2 = int((sgn > 0).sum()), int((sgn < 0).sum())
                zr = NAN
                if n1 > 0 and n2 > 0:
                    rr = 1 + int((sgn[1:] != sgn[:-1]).sum())
                    mu_r = 2.0 * n1 * n2 / (n1 + n2) + 1
                    var_r = 2.0 * n1 * n2 * (2.0 * n1 * n2 - n1 - n2) / ((n1 + n2) ** 2 * (n1 + n2 - 1.0))
                    zr = (rr - mu_r) / math.sqrt(var_r) if var_r > 0 else NAN
                add2(tid, row, epoch, name, 'n15.sign_runs_test.z', zr, '1', nr, 2)
                # ---- tests with a p-value, bearing, distributions by reference
                add2(tid, row, epoch, name, 'n15.sign_runs_test.p', math.erfc(abs(zr) / math.sqrt(2)) if not math.isnan(zr) else NAN, '1', nr, 2)
                tt = neff = ptt = NAN
                if nr >= 3 and not math.isnan(r1) and abs(r1) < 1 - 1e-9:
                    sd_ = float(rho.std(ddof=1))
                    if sd_ > EPS_ZERO:
                        neff = min(float(nr), max(2.0, nr * (1 - r1) / (1 + r1)))
                        tt = float(rho.mean()) / (sd_ / math.sqrt(neff)); df_ = neff - 1
                        ptt = float(_sp.betainc(df_ / 2, 0.5, df_ / (df_ + tt * tt)))
                add2(tid, row, epoch, name, 'n15.adjusted_drift_test.t', tt, '1', nr, 3)
                add2(tid, row, epoch, name, 'n15.adjusted_drift_test.n_eff', neff, 'count', nr, 3)
                add2(tid, row, epoch, name, 'n15.adjusted_drift_test.p', ptt, '1', nr, 3)
                nsv = psv = prec = pasy = pmx = pfl = NAN
                if m >= 2:
                    ex_ = dd - dd[0]; side = 0; nsv = m - 1
                    for j in range(1, m):
                        if side == 0:
                            side = 1 if ex_[j] > eps else (-1 if ex_[j] < -eps else 0)
                        elif ex_[j] * side < -eps:
                            nsv = j - 1
                            break
                    q_ = 1.0
                    for j in range(1, nsv + 1):
                        q_ *= (2 * j - 1) / (2 * j)
                    psv = min(1.0, 2 * q_)
                    recs, asym, mxs = signflip_null(np.diff(dd), eps)
                    Bn = len(recs); exact = m - 1 <= EXACT_MAX
                    pv_ = (lambda c: c / Bn) if exact else (lambda c: (1 + c) / (Bn + 1))
                    prec = pv_(int((recs >= rmax + rmin).sum())); pasy = pv_(int((np.abs(asym) >= abs(rmin - rmax)).sum()))
                    if not math.isnan(mexc):
                        mo = float(ex_.max())
                        pmx = min(1.0, 2 * min(pv_(int((mxs >= mo - eps).sum())), pv_(int((mxs <= mo + eps).sum()))))
                    pfl = 1 / Bn if exact else 1 / (Bn + 1)
                add2(tid, row, epoch, name, 'n15.survival_no_return.steps', nsv, 'count', nr, 0)
                add2(tid, row, epoch, name, 'n15.survival_no_return', psv, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.record_count.p_signflip', prec, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.record_asymmetry.p_signflip', pasy, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.maximum_excursion.p_signflip', pmx, '1', nr, 0)
                add2(tid, row, epoch, name, 'n15.record_count.p_floor', pfl, '1', nr, 0)
                bb = bear[~np.isnan(bear)]; kap = rl = pvt = NAN
                if len(bb) >= 3:
                    cb = float(np.cos(bb).mean()); rl = math.hypot(cb, float(np.sin(bb).mean()))
                    if rl < 0.53:
                        kap = 2 * rl + rl ** 3 + 5 * rl ** 5 / 6
                    elif rl < 0.85:
                        kap = -0.4 + 1.39 * rl + 0.43 / (1 - rl)
                    elif 1 - rl > 1e-9:
                        kap = 1 / (rl ** 3 - 4 * rl ** 2 + 3 * rl)
                    pvt = 0.5 * math.erfc(cb * math.sqrt(len(bb)))
                    if d3:                          # about the direction of the reference, in space
                        rl = abs(cb); kap = space.vmf_kappa(rl); pvt = 0.5 * math.erfc(cb * math.sqrt(1.5 * len(bb)))
                add2(tid, row, epoch, name, 'n6.angular_concentration', kap, '1', nr, 3)
                add2(tid, row, epoch, name, 'n6.angular_concentration.resultant_length', rl, '1', nr, 3)
                add2(tid, row, epoch, name, 'n6.angular_concentration.v_test_p', pvt, '1', nr, 3)
                for m_, v_, u_, n_, k_ in cards.radial(cls, rchain, kap, nr, d3):
                    add2(tid, row, epoch, name, m_, v_, u_, n_, k_)
                for i in idx:
                    dadd(row['subject_id'], epoch, name, 'n1.range_rate', math.floor((d[i + 1] - d[i] + eps) / BIN_L), kind)
                for b_ in bb:
                    dadd(row['subject_id'], epoch, name, 'n1.bearing_to_reference', abin(float(b_)), kind)
                if nr and d3:
                    rv = xy - qxy; am = float(space.norm(space.cross(rv[idx], uu).mean(axis=0))) / dt; wn = space.winding(rv, idx); sw = 0.5 * float(space.norm(space.cross(rv[idx], rv[idx + 1]).sum(axis=0)))
                elif nr:
                    am = float(np.mean([((xy[i, 0] - qxy[i, 0]) * uu[j, 1] - (xy[i, 1] - qxy[i, 1]) * uu[j, 0]) / dt for j, i in enumerate(idx)]))
                    wn = sum(wrap(math.atan2(xy[i + 1, 1] - qxy[i + 1, 1], xy[i + 1, 0] - qxy[i + 1, 0]) - math.atan2(xy[i, 1] - qxy[i, 1], xy[i, 0] - qxy[i, 0])) for i in idx) / (2 * math.pi)
                    sw = 0.5 * sum((xy[i, 0] - qxy[i, 0]) * (xy[i + 1, 1] - qxy[i + 1, 1]) - (xy[i, 1] - qxy[i, 1]) * (xy[i + 1, 0] - qxy[i + 1, 0]) for i in idx)
                else:
                    am = wn = sw = NAN
                add2(tid, row, epoch, name, 'n16.angular_momentum', am, L + '^2/' + T, nr)
                add2(tid, row, epoch, name, 'n16.winding_number', wn, 'turns', nr)
                add2(tid, row, epoch, name, 'n16.signed_swept_area', sw, L + '^2', nr)
                tt = tang[~np.isnan(tang)]
                npos, nneg = int((tt > eps).sum()), int((tt < -eps).sum())
                if d3:
                    npos, nneg = space.chirality(xy - qxy, idx); npos, nneg = (npos, nneg) if hand > 0 else (nneg, npos)
                add2(tid, row, epoch, name, 'n16.handedness_index', (npos - nneg) / (npos + nneg) if npos + nneg else NAN, '1', nr)
                lab3 = {1: 'outward', 0: 'zero', -1: 'inward'}
                for a_ in (1, 0, -1):
                    na_ = sum(cnt[(a_, b_)] for b_ in (1, 0, -1))
                    for b_ in (1, 0, -1):
                        add2(tid, row, epoch, name, 'n4.transition_matrix.%s_to_%s' % (lab3[a_], lab3[b_]), cnt[(a_, b_)] / na_ if na_ else NAN, '1', nr, 2)
                trn = turn[ok] if nr else np.array([])
                ap = [abs(trn[j]) for j in range(nr) if rho[j] < -eps and not math.isnan(trn[j])]
                rc = [abs(trn[j]) for j in range(nr) if rho[j] > eps and not math.isnan(trn[j])]
                add2(tid, row, epoch, name, 'n6.klinokinesis_index', float(np.mean(ap)) - float(np.mean(rc)) if ap and rc else NAN, 'rad', nr, 3)
                ct = NAN
                if nr:
                    cum = np.cumsum(-rho * dt)
                    if cum[-1] > eps:
                        jj = int(np.argmax(cum >= cum[-1] / 2 - eps))
                        ct = (int(fr[idx[jj]]) + 1 - f_lo) * dt
                add2(tid, row, epoch, name, 'n6.commitment_time', ct, T, nr)
                commit[name] = (ct, float(dd[0]), rf['scope'])
                pe_ = NAN
                if nr >= 3:
                    d_r = float(rho.var(ddof=1)) * dt / 2.0
                    if d_r > EPS2:
                        pe_ = abs(float(rho.mean())) * float(dd.mean()) / d_r
                add2(tid, row, epoch, name, 'n20.peclet_number', pe_, '1', nr, 3)
                qm = pos[rf['track_id']]; qm = qm[(qm['frame'] >= f_lo) & (qm['frame'] <= f_hi)]
                ref_series[name] = dict(scope=rf['scope'], have=have, q=qxy, d=d, rho={int(fr[i]): float(rho[j]) for j, i in enumerate(idx)},
                                        cls={int(fr[i]): int(cls[j]) for j, i in enumerate(idx)},
                                        qmap={int(f): v_ for f, v_ in zip(qm['frame'], qm[AX].to_numpy(float))})

            # ---- two references: anchor of scope unit, target of wider scope
            for an in sorted(k for k, v in ref_series.items() if v['scope'] == 'unit'):
                for tg in sorted(k for k, v in ref_series.items() if v['scope'] != 'unit'):
                    A, B = ref_series[an], ref_series[tg]
                    ys, zs, tw = [], [], []
                    for j, i in enumerate(consec):
                        if not (A['have'][i] and A['have'][i + 1] and B['have'][i] and B['have'][i + 1]):
                            continue
                        ax_ = B['q'][i + 1] - A['q'][i + 1]; la = float(space.norm(ax_))
                        if la == 0:
                            continue
                        ex, ey = ax_[0] / la, ax_[1] / la
                        wx = (xy[i + 1, 0] - A['q'][i + 1, 0]) - (xy[i, 0] - A['q'][i, 0]); wy = (xy[i + 1, 1] - A['q'][i + 1, 1]) - (xy[i, 1] - A['q'][i, 1])
                        if d3:
                            ew = ax_ / la; wv = (xy[i + 1] - A['q'][i + 1]) - (xy[i] - A['q'][i])
                            ys.append(float(space.dot(wv, ew)) / dt); zs.append(float(space.norm(space.cross(ew, wv))) / dt)
                        else:
                            ys.append((wx * ex + wy * ey) / dt); zs.append(abs(ex * wy - ey * wx) / dt)
                        ra, rb = (A['d'][i + 1] - A['d'][i]) / dt, (B['d'][i + 1] - B['d'][i]) / dt
                        if abs(ra) + abs(rb) > eps:
                            tw.append((ra + rb) / (abs(ra) + abs(rb)))
                    lab = an + '>' + tg; n2r = len(ys)
                    add2(tid, row, epoch, lab, 'n6.axis_projected_velocity', float(np.mean(ys)) if ys else NAN, L + '/' + T, n2r)
                    add2(tid, row, epoch, lab, 'n6.off_axis_rate', float(np.mean(zs)) if zs else NAN, L + '/' + T, n2r)
                    add2(tid, row, epoch, lab, 'n6.tug_of_war_index', float(np.mean(tw)) if tw else NAN, '1', n2r)
            store.setdefault((tr['subject_id'], tr['unit_id'], epoch, f_lo, f_hi), []).append(
                dict(tid=tid, fr=fr, xy=xy, steps={int(fr[i]): tuple(float(a_) for a_ in u[j]) + (float(sp[j]),) for j, i in enumerate(consec)}, refs=ref_series, kind=kind,
                     cells=cells, ms=float(sp.mean()) if ns else NAN, commit=commit, sx=[float(xy[i, 0]) for i in consec], sy=[float(xy[i, 1]) for i in consec], sp=xy[consec] if ns else np.zeros((0, nd)), su=u))

    # ------------------------------------------------------------ metrics of a unit (level N9)
    umet = []

    def addu(k, ref, metric, value, unit, n, kind, need=1):
        v = NAN if value is None else float(value)
        umet.append(dict(dataset_id=ds['acq'].get('dataset_id', ''), subject_id=k[0], unit_id=k[1], epoch=k[2], reference=ref, metric=metric, value=v, unit=unit,
                         n=int(n), na_reason='' if not math.isnan(v) else ('too_few_steps' if n < need else 'not_defined_for_epoch'), mode='standard', data_kind=kind))

    for k in sorted(store):
        tl = sorted(store[k], key=lambda t: t['tid']); f_lo, f_hi = k[3], k[4]; kind = tl[0]['kind']
        F = sorted(set(f for t in tl for f in t['steps']))
        addu(k, '', 'n9.active_protrusion_count', float(np.mean([sum(1 for t in tl if f in t['steps'] and t['steps'][f][-1] > 0) for f in F])) if F else NAN, 'count', len(F), kind)
        dur = (f_hi - f_lo + 1) * dt
        addu(k, '', 'n9.protrusion_birth_rate', sum(1 for t in tl if t['fr'][0] > f_lo) / dur, '1/' + T, len(tl), kind)
        addu(k, '', 'n9.protrusion_death_rate', sum(1 for t in tl if t['fr'][-1] < f_hi) / dur, '1/' + T, len(tl), kind)
        for an in sorted({nm for t in tl for nm, r in t['refs'].items() if r['scope'] == 'unit'}):
            geo = {}
            for t in tl:
                r = t['refs'].get(an)
                if r is None:
                    continue
                for i, f in enumerate(t['fr']):
                    if r['have'][i] and r['d'][i] > 0:
                        geo.setdefault(int(f), []).append(tuple(t['xy'][i] - r['q'][i]) + (r['d'][i],))
            pol, order, cov = [], [], []
            for f in sorted(geo):
                g_ = geo[f]
                if len(g_) < 2:
                    continue
                if d3:
                    G_ = np.array(g_, float); pol.append(float(space.norm(G_[:, :3].sum(axis=0))) / float(G_[:, 3].sum())); G_ = G_[:, :3] / G_[:, 3:]
                    order.append(float(space.norm(G_.mean(axis=0)))); cov.append((1 + math.cos(space.largest_empty_cap(G_))) / 2)
                    continue
                pol.append(math.hypot(sum(a_[0] for a_ in g_), sum(a_[1] for a_ in g_)) / sum(a_[2] for a_ in g_))
                ang = sorted(math.atan2(a_[1], a_[0]) for a_ in g_)
                order.append(math.hypot(float(np.mean([math.cos(a_) for a_ in ang])), float(np.mean([math.sin(a_) for a_ in ang]))))
                gaps = [ang[i + 1] - ang[i] for i in range(len(ang) - 1)] + [2 * math.pi - (ang[-1] - ang[0])]
                cov.append(1 - max(gaps) / (2 * math.pi))
            addu(k, an, 'n9.polarity_vector', float(np.mean(pol)) if pol else NAN, '1', len(pol), kind)
            addu(k, an, 'n9.polarization_order', float(np.mean(order)) if order else NAN, '1', len(order), kind)
            addu(k, an, 'n9.angular_coverage', float(np.mean(cov)) if cov else NAN, '1', len(cov), kind)
            rs = [(t['refs'][an]['rho'], t['refs'][an]['cls']) for t in tl if an in t['refs'] and t['refs'][an]['rho']]
            cors, kap = [], []
            for a_ in range(len(rs)):
                for b_ in range(a_ + 1, len(rs)):
                    cm = sorted(set(rs[a_][0]) & set(rs[b_][0]))
                    if len(cm) < 3:
                        continue
                    va = np.array([rs[a_][0][f] for f in cm]); vb = np.array([rs[b_][0][f] for f in cm])
                    if va.var() > EPS2 and vb.var() > EPS2:
                        cors.append(float(((va - va.mean()) * (vb - vb.mean())).mean()) / math.sqrt(float(va.var()) * float(vb.var())))
                    ca = np.array([rs[a_][1][f] for f in cm]); cb = np.array([rs[b_][1][f] for f in cm])
                    po = float((ca == cb).mean()); pe = sum(float((ca == c_).mean()) * float((cb == c_).mean()) for c_ in (1, 0, -1))
                    if 1 - pe > 1e-9:
                        kap.append((po - pe) / (1 - pe))
            addu(k, an, 'n9.tip_cross_correlation', float(np.mean(cors)) if cors else NAN, '1', len(cors), kind)
            addu(k, an, 'n9.synchrony_index', float(np.mean(kap)) if kap else NAN, '1', len(kap), kind)
            comp = NAN; ncm = 0
            if len(rs) >= 2:
                cm = sorted(set.intersection(*[set(r_[0]) for r_ in rs])); ncm = len(cm)
                if ncm >= 3:
                    mat = np.array([[r_[0][f] for f in cm] for r_ in rs])
                    den_c = float(mat.var(axis=1, ddof=1).sum())
                    if den_c > EPS2:
                        comp = float(mat.sum(axis=0).var(ddof=1)) / den_c
            addu(k, an, 'n9.extension_retraction_compensation', comp, '1', ncm, kind, 3)
            qmap = next(t['refs'][an]['qmap'] for t in tl if an in t['refs'])
            num = den_s = 0.0; nf = 0
            for f in F:
                if f in qmap and f + 1 in qmap:
                    st = [t['steps'][f] for t in tl if f in t['steps']]
                    mv_ = [float(np.mean([a_[c_] for a_ in st])) for c_ in range(nd)]
                    num += sum((qmap[f + 1][c_] - qmap[f][c_]) * mv_[c_] for c_ in range(nd)); den_s += sum(v_ ** 2 for v_ in mv_); nf += 1
            addu(k, an, 'n9.soma_tip_coupling', num / den_s if nf and den_s > EPS2 else NAN, '1', nf, kind)

    # ------------------------------------------------------------ territory of a unit, field of a subject, response of a track
    fmet = []

    def addf(subject, epoch, ref, metric, value, unit, n, kind, need=1):
        v = NAN if value is None else float(value)
        fmet.append(dict(dataset_id=ds['acq'].get('dataset_id', ''), subject_id=subject, epoch=epoch, reference=ref, metric=metric, value=v, unit=unit, n=int(n),
                         na_reason='' if not math.isnan(v) else ('too_few_steps' if n < need else 'not_defined_for_epoch'), mode='standard', data_kind=kind))

    fields = {}
    for k in sorted(store):
        tl = sorted(store[k], key=lambda t: t['tid']); f_lo = k[3]; kind = tl[0]['kind']
        byf = {}
        for t in tl:
            for f, c_ in zip(t['fr'], t['cells']):
                byf.setdefault(int(f), set()).add(c_)
        allc = set().union(*byf.values()); pts = np.vstack([t['xy'] for t in tl])
        ha_u = (space.hull3(pts)['volume'] if d3 else hull(pts)[0]) if len(pts) >= 2 else NAN
        addu(k, '', 'n10.territory_coverage', len(allc) * GRID ** nd / ha_u if not math.isnan(ha_u) and ha_u > EPS2 else NAN, '1', len(pts), kind)
        acc = set(); tsv = NAN
        for f in sorted(byf):
            acc |= byf[f]
            if len(acc) >= HALF * len(allc) - 1e-12:
                tsv = (f - f_lo) * dt
                break
        addu(k, '', 'n10.full_surveillance_time', tsv, T, len(allc), kind)
        fields.setdefault((k[0], k[2]), []).append((k[1], allc, tl))
    for (subject, epoch) in sorted(fields):
        us = sorted(fields[(subject, epoch)], key=lambda z: z[0]); kind = us[0][2][0]['kind']
        ov = [len(us[a_][1] & us[b_][1]) / len(us[a_][1] | us[b_][1]) for a_ in range(len(us)) for b_ in range(a_ + 1, len(us))]
        addf(subject, epoch, '', 'n10.territory_overlap', float(np.mean(ov)) if ov else NAN, '1', len(ov), kind)
        tips_ = sorted([t for u_ in us for t in u_[2]], key=lambda t: t['tid'])
        mt = [t for t in tips_ if not math.isnan(t['ms'])]
        mor = NAN
        if len(mt) >= 3:
            z = np.array([t['ms'] for t in mt]); z = z - z.mean(); cx = [np.array([float(t['xy'][:, c_].mean()) for c_ in range(nd)]) for t in mt]
            num = w_ = 0.0
            for a_ in range(len(mt)):
                for b_ in range(len(mt)):
                    if a_ != b_:
                        dist = float(space.norm(cx[a_] - cx[b_]))
                        if dist > EPS_ZERO:
                            num += z[a_] * z[b_] / dist; w_ += 1.0 / dist
            if float((z ** 2).sum()) > EPS2 and w_ > 0:
                mor = (len(mt) / w_) * num / float((z ** 2).sum())
        addf(subject, epoch, '', 'n10.speed_spatial_autocorrelation', mor, '1', len(mt), kind, 3)
        X = np.array([a_ for t in tips_ for a_ in t['sx']]); Y = np.array([a_ for t in tips_ for a_ in t['sy']])
        DX = np.array([t['steps'][f][0] for t in tips_ for f in sorted(t['steps'])]); DY = np.array([t['steps'][f][1] for t in tips_ for f in sorted(t['steps'])])
        div = NAN
        if d3 and len(X) >= 4:
            P_ = np.vstack([t['sp'] for t in tips_]); U_ = np.vstack([t['su'] for t in tips_]); P_ = P_ - P_.mean(axis=0); G_ = P_.T @ P_; H_ = P_.T @ U_
            a_ = [space.solve3(G_, H_[:, c_]) for c_ in range(3)]; div = float(a_[0][0] + a_[1][1] + a_[2][2]) / dt if a_[0] is not None else NAN
        elif not d3 and len(X) >= 3:
            xc, yc = X - X.mean(), Y - Y.mean()
            sxx, syy, sxy = float((xc * xc).sum()), float((yc * yc).sum()), float((xc * yc).sum())
            det = sxx * syy - sxy * sxy
            if sxx > EPS2 and syy > EPS2 and det > 1e-9 * sxx * syy:
                a11 = (syy * float((xc * DX).sum()) - sxy * float((yc * DX).sum())) / det
                a22 = (sxx * float((yc * DY).sum()) - sxy * float((xc * DY).sum())) / det
                div = (a11 + a22) / dt
        addf(subject, epoch, '', 'n10.velocity_divergence', div, '1/' + T, len(X), kind, 3)
        for rn in sorted({nm for t in tips_ for nm, c_ in t['commit'].items() if c_[2] != 'unit'}):
            pr = [(t['commit'][rn][0], t['commit'][rn][1]) for t in tips_ if rn in t['commit'] and not math.isnan(t['commit'][rn][0])]
            fs_ = NAN
            if len(pr) >= 3:
                xs = np.array([a_[0] for a_ in pr]); ys = np.array([a_[1] for a_ in pr]); vx = float(((xs - xs.mean()) ** 2).sum())
                if vx > EPS2:
                    fs_ = float(((xs - xs.mean()) * (ys - ys.mean())).sum()) / vx
            addf(subject, epoch, rn, 'n10.recruitment_front_speed', fs_, L + '/' + T, len(pr), kind, 3)
    bytid = {}
    for k in store:
        for t in store[k]:
            bytid.setdefault(t['tid'], {})[k[2]] = (k, t)
    for tid in sorted(bytid):
        if 'post' not in bytid[tid]:
            continue
        kp, tp = bytid[tid]['post']; row = dict(subject_id=kp[0], unit_id=kp[1], data_kind=tp['kind'])
        post = [tp['steps'][f][-1] for f in sorted(tp['steps'])]; pf = sorted(tp['steps'])
        base = [bytid[tid]['baseline'][1]['steps'][f][-1] for f in sorted(bytid[tid]['baseline'][1]['steps'])] if 'baseline' in bytid[tid] else []
        gain = lat = NAN
        if base and post:
            mb = float(np.mean(base))
            if mb > EPS_ZERO:
                gain = float(np.mean(post)) / mb - 1
            lo_, hi_ = min(base), max(base)
            for f, v_ in zip(pf, post):
                if v_ > hi_ + eps or v_ < lo_ - eps:
                    lat = (f - kp[3] + 1) * dt
                    break
        add2(tid, row, 'post', '', 'n12.response_gain', gain, '1', len(post))
        add2(tid, row, 'post', '', 'n12.response_latency', lat, T, len(post))

    # ------------------------------------------------------------ metrology of the data set (level N0)
    mrow = marks_metrology(obs, L, eps, d3)
    od = obs.sort_values(['track_id', 'frame']); dfr = od.groupby('track_id')['frame'].diff().to_numpy(); roles = od['role'].to_numpy()

    for nm_ in sorted(nshare):
        a_ = np.concatenate([v_[0] for v_ in nshare[nm_]]); b_ = np.concatenate([v_[1] for v_ in nshare[nm_]])
        mrow.append(dict(quantity='n0.reference_noise_share.range_rate', reference=nm_, value=float(b_.var() / a_.var()) if len(a_) >= 2 and a_.var() > EPS2 else NAN, unit='1', n=int(len(a_))))
    v1, v2, nf_ = cards.field_drift(obs, dt, AX)
    mrow.append(dict(quantity='n0.field_drift.rms_speed', reference='', value=v1, unit=L + '/' + T, n=nf_)); mrow.append(dict(quantity='n0.field_drift.net_speed', reference='', value=v2, unit=L + '/' + T, n=nf_))
    tg = dfr[(roles == 'tip') & ~np.isnan(dfr)]
    mrow.append(dict(quantity='n0.effective_temporal_resolution', reference='', value=2 * dt * float(tg.mean()) if len(tg) else NAN, unit=T, n=int(len(tg))))

    key = ['track_id', 'epoch', 'frame0']
    S = pd.DataFrame(steps).sort_values(key).reset_index(drop=True) if steps else pd.DataFrame(columns=key)
    R = pd.DataFrame(steps_ref).sort_values(['track_id', 'epoch', 'reference', 'frame0']).reset_index(drop=True) if steps_ref else pd.DataFrame()
    M = pd.DataFrame(metrics).sort_values(['track_id', 'epoch', 'reference', 'metric']).reset_index(drop=True)
    U = pd.DataFrame(umet).sort_values(['unit_id', 'epoch', 'reference', 'metric']).reset_index(drop=True) if umet else pd.DataFrame()
    Q = pd.DataFrame(mrow).sort_values(['quantity', 'reference']).reset_index(drop=True)
    Fd = pd.DataFrame(fmet).sort_values(['subject_id', 'epoch', 'reference', 'metric']).reset_index(drop=True) if fmet else pd.DataFrame()
    Cv = pd.DataFrame(curves).sort_values(['track_id', 'epoch', 'curve', 'lag']).reset_index(drop=True) if curves else pd.DataFrame()
    drow = []
    for (sj, ep, rf_, nm, b), c in dcount.items():
        if nm.startswith('n5.displacement'):
            lo, hi, un = b * BIN_L, (b + 1) * BIN_L, L
        elif nm == 'n1.range_rate':
            lo, hi, un = b * BIN_L / dt, (b + 1) * BIN_L / dt, L + '/' + T
        elif nm == 'n0.gap_length_spectrum':
            lo, hi, un = float(b), float(b), 'frame'
        else:
            lo, hi, un = -math.pi + b * BIN_A, -math.pi + (b + 1) * BIN_A, 'rad'
        drow.append(dict(dataset_id=ds['acq'].get('dataset_id', ''), subject_id=sj, epoch=ep, reference=rf_, distribution=nm, bin=b, lower=lo, upper=hi, count=c,
                         unit=un, data_kind=dist_kind[(sj, ep, rf_, nm, b)]))
    Dd = pd.DataFrame(drow).sort_values(['subject_id', 'epoch', 'reference', 'distribution', 'bin']).reset_index(drop=True) if drow else pd.DataFrame()
    g_ = mrg32k3a((RNG_SEED,) * 6)
    St = pd.DataFrame([dict(quantity='mrg32k3a.draw%d' % (i + 1), value=next(g_) * MRG_NORM) for i in range(3)]
                      + [dict(quantity='normal.two_sided.z1', value=math.erfc(1 / math.sqrt(2))),
                         dict(quantity='student_t.two_sided.t2_df2', value=float(_sp.betainc(1.0, 0.5, 2.0 / 6.0)))]).sort_values('quantity', kind='stable').reset_index(drop=True)
    Sm, Ct = infer([(M, 'track'), (U, 'unit'), (Fd, 'subject')], ds['subjects'], ds['acq'].get('contrasts')) if summaries else (pd.DataFrame(), pd.DataFrame())
    return dict(summaries=Sm, contrasts=Ct, steps=S, steps_reference=R, track_metrics_long=M, unit_metrics_long=U, metrology=Q, field_metrics_long=Fd, curves=Cv, distributions=Dd, selftest=St)
