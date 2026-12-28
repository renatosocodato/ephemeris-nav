"""Protrusions of one cell sharing a polymer pool (rung 5, level N9), from the ranges of the tips to their soma.

Per cell (the unit of inference of N9), epoch by epoch:
  extension      the range of each tip above its minimum in the epoch; the mean over tips and frames is the cell's mean extension;
  pool_coupling  the least-squares slope, within tips and over their growing (outward) steps, of a tip's range rate on the summed
                 extension of the cell's other tips at the start of the step (frames at which every tip of the cell is marked);
                 negative when the tips draw on one pool;
  n_tips         the number of tips of the cell.
Per group and epoch:
  sharing_exponent  the slope of log mean extension per tip against log n_tips across cells: zero when tips are independent,
                    negative when a fixed pool is shared among more tips (a pool shared equally gives -1);
  medians of the pool coupling and of the engine's extension-retraction compensation (n9), and the cells behind them.
90% intervals resample cells.
"""
import numpy as np
import pandas as pd

from . import core


def per_cell(SR, tips):
    rows = []
    z = SR[SR['reference'] == 'soma'].merge(tips[['track_id', 'unit_id']], on='track_id')
    for (uid, ep), g in z.groupby(['unit_id', 'epoch'], sort=True):
        tids = sorted(g['track_id'].unique()); n = len(tids)
        if n < 2:
            continue
        floor = g.groupby('track_id')['range0'].transform('min'); g = g.assign(ext=g['range0'] - floor)
        wide = g.pivot_table(index='frame0', columns='track_id', values='ext'); rate = g.pivot_table(index='frame0', columns='track_id', values='range_rate')
        cls = g.pivot_table(index='frame0', columns='track_id', values='range_rate', aggfunc=lambda v: float(v.iloc[0] > core.EPS_ZERO))
        full = wide.dropna(); rate = rate.loc[full.index]; cls = cls.loc[full.index]
        xs, ys = [], []
        for t in tids:
            grow = cls[t].to_numpy() > 0.5                      # growing (outward) steps only: a shared pool acts on growth
            other = full.drop(columns=t).sum(axis=1).to_numpy()[grow]; r = rate[t].to_numpy()[grow]
            if len(r) >= 5:
                xs.append(other - other.mean()); ys.append(r - r.mean())
        beta = np.nan
        if xs:
            x = np.concatenate(xs); y = np.concatenate(ys); sxx = float((x * x).sum())
            beta = float((x * y).sum() / sxx) if sxx > core.EPS2 else np.nan
        rows.append(dict(unit_id=uid, epoch=ep, n_tips=n, mean_extension=float(g['ext'].mean()), pool_coupling=beta, frames_all_tips=int(len(full))))
    return pd.DataFrame(rows)


def groups(C, U, unit_groups):
    rows = []
    C = C.merge(unit_groups, on='unit_id')
    comp = U[(U['metric'] == 'n9.extension_retraction_compensation') & (U['reference'] == 'soma')][['unit_id', 'epoch', 'value']].rename(columns={'value': 'compensation'}) if len(U) else pd.DataFrame(columns=['unit_id', 'epoch', 'compensation'])
    C = C.merge(comp, on=['unit_id', 'epoch'], how='left')
    for (g, ep), z in C.groupby(['group', 'epoch'], sort=True):
        z = z[(z['mean_extension'] > 0)]
        x = np.log(z['n_tips'].to_numpy(float)); y = np.log(z['mean_extension'].to_numpy())
        def slope(xx, yy):
            if not len(xx):
                return np.nan
            xc = xx - xx.mean(); s = float((xc * xc).sum())
            return float((xc * (yy - yy.mean())).sum() / s) if s > 0 else np.nan
        e = slope(x, y); lo = hi = np.nan
        if len(z) >= 5:
            B = core.boot_indices(len(z), 4); b = np.sort(np.array([slope(x[r], y[r]) for r in B])); b = b[np.isfinite(b)]
            if len(b):
                lo, hi = core.qtl(b, 0.05), core.qtl(b, 0.95)
        pc = z['pool_coupling'].dropna().to_numpy(); pcl = pch = np.nan
        if len(pc) >= 3:
            m = np.sort(np.median(pc[core.boot_indices(len(pc), 5)], axis=1)); pcl, pch = core.qtl(m, 0.05), core.qtl(m, 0.95)
        rows.append(dict(group=g, epoch=ep, n_cells=int(len(z)), sharing_exponent=e, sharing_ci90_low=lo, sharing_ci90_high=hi,
                         pool_coupling_median=float(np.median(pc)) if len(pc) else np.nan, pool_coupling_ci90_low=pcl, pool_coupling_ci90_high=pch,
                         compensation_median=float(z['compensation'].median()) if z['compensation'].notna().any() else np.nan,
                         tips_per_cell_median=float(z['n_tips'].median())))
    return pd.DataFrame(rows)


def run(ds, res):
    SR = res['steps_reference']
    if not len(SR) or not (SR['reference'] == 'soma').any():
        return {}
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    tips = ds['tracks'][ds['tracks']['role'] == 'tip'][['track_id', 'subject_id', 'unit_id']]
    C = per_cell(SR, tips)
    if not len(C):
        return {}
    ug = tips.drop_duplicates('unit_id')[['unit_id', 'subject_id']].merge(ds['subjects'][['subject_id', gcol]], on='subject_id').rename(columns={gcol: 'group'})[['unit_id', 'group', 'subject_id']]
    kind = ds['acq'].get('data_kind', 'empirical')
    C = C.merge(ug, on='unit_id'); C['data_kind'] = kind
    G = groups(C.drop(columns=['group', 'subject_id']), res.get('unit_metrics_long', pd.DataFrame()), ug[['unit_id', 'group']]); G['data_kind'] = kind
    G['causal_use'] = 'competition for a shared pool, conditional on the rung-5 reading; the unit of inference is the cell'
    return dict(cells=C, groups=G)
