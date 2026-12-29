"""A tissue of cells searching their surroundings (rung 6, levels N10 and N18), from the positions of their tips.

On the grid of visited cells of the engine (side core.GRID), epoch by epoch:
  neighbour_redundancy  per cell (unit): the share of the grid cells its tips visit that tips of another cell of the same subject
                        also visit in the epoch (card N18); low when territories tile, high when they overlap;
  tissue_coverage       per subject: grid cells visited by any tip, times the cell area, over the area of the convex hull of all tip
                        positions of the subject.
Per group and epoch: the median redundancy over cells with a 90% interval resampling cells, and the median coverage over subjects.
"""
import math

import numpy as np
import pandas as pd

from . import core, space


def run(ds, res=None):
    obs = ds['obs'][ds['obs']['role'] == 'tip']
    if not len(obs) or obs['unit_id'].nunique() < 2:
        return {}
    AX = space.axes(ds); d3 = len(AX) == 3; ev = ds['events']; dt = float(ds['acq']['frame_interval'])
    gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
    grp = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    rows, srows = [], []
    for sid, g in obs.groupby('subject_id', sort=True):
        if g['unit_id'].nunique() < 2:
            continue
        for ep, lo, hi in core.epochs_for(ds, sid, g['frame']):
            z = g[(g['frame'] >= lo) & (g['frame'] <= hi)]
            if not len(z):
                continue
            cells = {u: set(zip(*[np.floor(q[c] / core.GRID).astype(int) for c in AX])) for u, q in z.groupby('unit_id')}
            allv = {}
            for u, v in cells.items():
                for c in v:
                    allv[c] = allv.get(c, 0) + 1
            for u, v in sorted(cells.items()):
                shared = sum(1 for c in v if allv[c] > 1)
                rows.append(dict(subject_id=sid, unit_id=u, epoch=ep, group=grp.get(sid, ''), visited_cells=len(v), neighbour_redundancy=shared / len(v) if v else np.nan))
            pts = z[AX].to_numpy(float); area = (space.hull3(pts)['volume'] if d3 else core.hull(pts)[0]) if len(pts) >= 3 else np.nan
            srows.append(dict(subject_id=sid, epoch=ep, group=grp.get(sid, ''), cells=len(cells), visited_cells=len(allv),
                              tissue_coverage=len(allv) * core.GRID ** len(AX) / area if area and area > core.EPS2 else np.nan))
    C = pd.DataFrame(rows); Sb = pd.DataFrame(srows)
    if not len(C):
        return {}
    kind = ds['acq'].get('data_kind', 'empirical'); C['data_kind'] = kind; Sb['data_kind'] = kind
    G = []
    for (g, ep), z in C.groupby(['group', 'epoch'], sort=True):
        v = z['neighbour_redundancy'].dropna().to_numpy(); lo = hi = np.nan
        if len(v) >= 3:
            m = np.sort(np.median(v[core.boot_indices(len(v), 6)], axis=1)); lo, hi = core.qtl(m, 0.05), core.qtl(m, 0.95)
        sc = Sb[(Sb['group'] == g) & (Sb['epoch'] == ep)]
        G.append(dict(group=g, epoch=ep, n_cells=int(len(v)), n_subjects=int(len(sc)), redundancy_median=float(np.median(v)) if len(v) else np.nan,
                      redundancy_ci90_low=lo, redundancy_ci90_high=hi, coverage_median=float(sc['tissue_coverage'].dropna().median()) if len(sc) else np.nan, data_kind=kind,
                      causal_use='overlap of territories between neighbouring cells; the unit of inference is the cell for redundancy and the subject for coverage'))
    return dict(cells=C, subjects=Sb, groups=pd.DataFrame(G))
