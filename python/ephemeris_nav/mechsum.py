"""Mechanism summaries for simulation-based inference: statistics that read a rung's module directly from the tracks.

The track metrics leave three parameters close to their prior (contraction under 0.2 at the sizes of the reference tables): the
activator time tauA of rung 4, the half-saturation K of the shared pool of rung 5 and the contact repulsion f_r of rung 6. Each
leaves a mark that a per-track median averages away; the summaries below keep it.

  rung 4, response   the approach velocity toward the lesion (minus the rate of change of the tip-lesion distance) after the event,
                     averaged over tips in bins of time since the event, and the same velocity aligned on each tip's own onset
                     (first frame of the smoothed velocity above the baseline noise) and scaled by its peak: the rise after onset
                     is set by the activator, the time of onset against the squared distance to the lesion by the cue.
  rung 5, pool       growth rate of the tips (outward steps of the tip-soma range) in bins of the summed extension of the cell's
                     tips at the start of the step, scaled by the mean growth rate, with the bin centres: a pool that saturates
                     (small K) keeps growth flat and then stops it; a soft one (large K) lowers it gradually. Also the ceiling
                     of the summed extension (95% quantile over its mean) and its fluctuation within cells.
  rung 6, contact    pairs of tips of different cells of one field: the share of pairs in distance bins below 18 um over the pairs
                     at 18 to 30 um, and the mean change of the pair distance over the next frame in the same bins, minus its
                     value at 20 to 30 um: repulsion empties the short distances and pushes close pairs apart. Also the median
                     and 10% quantile of each tip's nearest tip of another cell.

Every summary is computed per group and epoch (the epochs of core.epochs_for); rung-4 summaries exist only after the event.
"""
import numpy as np
import pandas as pd

from . import core

EPS = 1e-9
T_BINS = [0, 2, 5, 10, 20, 40, 80, 180]                 # min since the event
ALIGN = [0, 1, 2, 3, 5, 8]                              # min after the onset of each tip
D_BINS = [0, 3, 6, 9, 12, 18, 30]                       # um, tip-tip distance of different cells
V_BINS = [0, 4, 8, 12, 20, 30]


def _groups(ds):
    S = ds['subjects']; gcol = [c for c in S.columns if c not in ('dataset_id', 'subject_id')][0]
    return dict(zip(S['subject_id'], S[gcol]))


def _epoch_frames(ds, sid, frames):
    return core.epochs_for(ds, sid, np.asarray(sorted(frames)))


def _smooth(v):
    if len(v) < 3:
        return v
    return np.convolve(np.pad(v, 1, mode='edge'), np.ones(3) / 3, mode='valid')


# ---- rung 4 -----------------------------------------------------------------------------------------------------------------
def response(ds):
    O = ds['obs']; dt = float(ds['acq']['frame_interval']); grp = _groups(ds); E = ds.get('events')
    if E is None or not len(E):
        return pd.DataFrame()
    acc = {}
    for _, e in E.iterrows():
        sid = e['scope_id']; ev = int(e['frame']); L = O[O['track_id'] == e['reference_track_id']]
        if not len(L):
            continue
        lx, ly = float(L['x'].iloc[0]), float(L['y'].iloc[0])
        tips = O[(O['subject_id'] == sid) & (O['role'] == 'tip')]
        for tid, g in tips.groupby('track_id'):
            g = g.sort_values('frame', kind='stable'); f = g['frame'].to_numpy(); d = np.hypot(g['x'].to_numpy() - lx, g['y'].to_numpy() - ly)
            ok = np.diff(f) == 1; u = -np.diff(d) / dt; t0 = (f[:-1] - ev) * dt
            pre = u[ok & (t0 < 0)]; post = ok & (t0 >= 0)
            if len(pre) < 10 or post.sum() < 20:
                continue
            a = acc.setdefault(grp[sid], dict(bins=[[] for _ in T_BINS[:-1]], al=[[] for _ in ALIGN], onset=[], d0=[], peak=[], rise=[]))
            for b in range(len(T_BINS) - 1):
                m = post & (t0 >= T_BINS[b]) & (t0 < T_BINS[b + 1])
                if m.any():
                    a['bins'][b].append(float(u[m].mean()))
            up = u[post]; tp = t0[post]; sm = _smooth(up); thr = 3 * pre.std(ddof=1) / np.sqrt(3) + max(pre.mean(), 0)
            above = np.nonzero(sm > thr)[0]
            if not len(above):
                continue
            i0 = above[0]; pk = float(sm[i0:].max())
            if pk <= EPS:
                continue
            ipk = i0 + int(np.argmax(sm[i0:]))
            for k, lag in enumerate(ALIGN):
                j = i0 + int(round(lag / dt))
                if j < len(sm):
                    a['al'][k].append(float(sm[j] / pk))
            a['onset'].append(float(tp[i0])); a['d0'].append(float(d[np.searchsorted(f, ev)] if ev in f else d[0])); a['peak'].append(pk)
            a['rise'].append(float(tp[ipk] - tp[i0]))
    rows = []
    for gname, a in acc.items():
        r = dict(group=gname, epoch='post')
        for b, v in enumerate(a['bins']):
            r['m.app_t%d' % b] = float(np.mean(v)) if v else np.nan
        for k, v in enumerate(a['al']):
            r['m.align_%d' % ALIGN[k]] = float(np.median(v)) if v else np.nan
        on = np.array(a['onset']); d0 = np.array(a['d0'])
        r['m.onset_median'] = float(np.median(on)) if len(on) else np.nan
        r['m.rise_median'] = float(np.median(a['rise'])) if a['rise'] else np.nan
        r['m.peak_median'] = float(np.median(a['peak'])) if a['peak'] else np.nan
        r['m.responders'] = len(on)
        if len(on) >= 4 and np.ptp(d0 ** 2) > 0:
            sl, ic = np.polyfit(d0 ** 2, on, 1); r['m.onset_slope'] = float(sl); r['m.onset_intercept'] = float(ic)
        rows.append(r)
    return pd.DataFrame(rows).set_index(['group', 'epoch']) if rows else pd.DataFrame()


# ---- rung 5 -----------------------------------------------------------------------------------------------------------------
def pool(ds, nb=5):
    O = ds['obs']; dt = float(ds['acq']['frame_interval']); grp = _groups(ds); acc = {}
    soma = O[O['role'] == 'reference:soma'].set_index(['unit_id', 'frame'])[['x', 'y']]
    tips = O[O['role'] == 'tip']
    for (sid, uid), g in tips.groupby(['subject_id', 'unit_id']):
        if (uid, g['frame'].iloc[0]) not in soma.index:
            continue
        s = soma.loc[uid]; g = g.join(s, on='frame', rsuffix='_s').dropna(subset=['x_s'])
        g = g.assign(r=np.hypot(g['x'] - g['x_s'], g['y'] - g['y_s']))
        W = g.pivot_table(index='frame', columns='track_id', values='r').dropna()
        if W.shape[1] < 2 or len(W) < 10:
            continue
        for ep, lo, hi in _epoch_frames(ds, sid, W.index):
            w = W.loc[(W.index >= lo) & (W.index <= hi)]
            if len(w) < 10:
                continue
            ext = w - w.min(); tot = ext.sum(axis=1).to_numpy(); fr = w.index.to_numpy(); R = w.to_numpy()
            ok = np.diff(fr) == 1; rate = np.diff(R, axis=0) / dt
            a = acc.setdefault((grp[sid], ep), dict(t=[], v=[], tot=[], cv=[], n=[]))
            grow = (rate > EPS) & ok[:, None]
            a['t'].append(np.repeat(tot[:-1, None], R.shape[1], axis=1)[grow]); a['v'].append(rate[grow])
            a['tot'].append(tot); a['n'].append(R.shape[1])
            if tot.mean() > 0:
                a['cv'].append(float(tot.std() / tot.mean()))
    rows = []
    for (gname, ep), a in acc.items():
        if not a['v']:
            continue
        t = np.concatenate(a['t']); v = np.concatenate(a['v']); tot = np.concatenate(a['tot'])
        r = dict(group=gname, epoch=ep); vm = v.mean() if len(v) else np.nan
        q = np.quantile(t, np.linspace(0, 1, nb + 1)) if len(t) >= 5 * nb else None
        for b in range(nb):
            if q is None:
                r['m.grow_e%d' % b] = np.nan; r['m.ext_q%d' % b] = np.nan; continue
            m = (t >= q[b]) & (t <= q[b + 1])
            r['m.grow_e%d' % b] = float(v[m].mean() / vm) if m.any() and vm > 0 else np.nan
            r['m.ext_q%d' % b] = float(np.median(t[m])) if m.any() else np.nan
        r['m.grow_mean'] = float(vm)
        r['m.ext_ceiling'] = float(np.quantile(tot, 0.95) / tot.mean()) if tot.mean() > 0 else np.nan
        r['m.ext_per_tip'] = float(tot.mean() / np.mean(a['n']))
        r['m.ext_cv'] = float(np.median(a['cv'])) if a['cv'] else np.nan
        if len(t) >= 20 and np.ptp(t) > 0:
            c2, c1, c0 = np.polyfit((t - t.mean()) / (t.std() + EPS), v / (vm + EPS), 2); r['m.grow_slope'] = float(c1); r['m.grow_curv'] = float(c2)
        rows.append(r)
    return pd.DataFrame(rows).set_index(['group', 'epoch']) if rows else pd.DataFrame()


# ---- rung 6 -----------------------------------------------------------------------------------------------------------------
def contact(ds):
    O = ds['obs']; grp = _groups(ds); acc = {}
    tips = O[O['role'] == 'tip']
    for sid, g in tips.groupby('subject_id'):
        X = g.pivot_table(index='frame', columns='track_id', values='x'); Y = g.pivot_table(index='frame', columns='track_id', values='y')
        cell = g.drop_duplicates('track_id').set_index('track_id')['unit_id'].reindex(X.columns).to_numpy()
        diff = cell[:, None] != cell[None, :]; iu = np.triu_indices(len(cell), 1); pair = diff[iu]
        for ep, lo, hi in _epoch_frames(ds, sid, X.index):
            m = (X.index >= lo) & (X.index <= hi); x = X.to_numpy()[m]; y = Y.to_numpy()[m]; fr = X.index.to_numpy()[m]
            if len(fr) < 5:
                continue
            a = acc.setdefault((grp[sid], ep), dict(d=[], dd=[], d1=[], nn=[]))
            Dm = np.hypot(x[:, :, None] - x[:, None, :], y[:, :, None] - y[:, None, :])
            P = Dm[:, iu[0], iu[1]][:, pair]
            a['d'].append(P[np.isfinite(P)])
            cons = np.diff(fr) == 1
            a['d1'].append(P[:-1][cons].ravel()); a['dd'].append((P[1:] - P[:-1])[cons].ravel())
            Dn = np.where(diff[None, :, :], Dm, np.inf); a['nn'].append(np.min(Dn, axis=2)[np.isfinite(np.min(Dn, axis=2))])
    rows = []
    for (gname, ep), a in acc.items():
        d = np.concatenate(a['d']); d1 = np.concatenate(a['d1']); dd = np.concatenate(a['dd']); nn = np.concatenate(a['nn'])
        ok = np.isfinite(d1) & np.isfinite(dd); d1, dd = d1[ok], dd[ok]
        r = dict(group=gname, epoch=ep); ref = max(int(((d >= 18) & (d < 30)).sum()), 1)
        for b in range(len(D_BINS) - 2):
            r['m.pairs_%d_%d' % (D_BINS[b], D_BINS[b + 1])] = float(((d >= D_BINS[b]) & (d < D_BINS[b + 1])).sum() / ref)
        far = (d1 >= 20) & (d1 < 30); base = float(dd[far].mean()) if far.any() else 0.0
        for b in range(len(V_BINS) - 2):
            mm = (d1 >= V_BINS[b]) & (d1 < V_BINS[b + 1])
            r['m.sep_%d_%d' % (V_BINS[b], V_BINS[b + 1])] = float(dd[mm].mean() - base) if mm.sum() >= 5 else np.nan
        r['m.nn_median'] = float(np.median(nn)) if len(nn) else np.nan
        r['m.nn_q10'] = float(np.quantile(nn, 0.10)) if len(nn) else np.nan
        rows.append(r)
    return pd.DataFrame(rows).set_index(['group', 'epoch']) if rows else pd.DataFrame()


FUNCS = {4: response, 5: pool, 6: contact}


def summaries(rung, ds):
    f = FUNCS.get(rung)
    return f(ds) if f else pd.DataFrame()
