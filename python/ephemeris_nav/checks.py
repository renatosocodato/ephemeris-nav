"""Checks of a data set against other sources, configured by files: no project, cohort or label is named in this module.

compare(a, b)            two canonical data sets, mark by mark (track_id, frame), subject by subject
bundle_summary(bundle)   counts of a bundle (files, subjects, tips per group, metrics, figures, report pages, validation)

Every function returns a dictionary of counts and differences; no coordinate is copied into the result.
"""
import glob, json, os

import numpy as np
import pandas as pd

from . import space
from .paths import EXACT, TEXT

TABLES = ('observations', 'tracks', 'events')


def load(d):
    ds = {t: pd.read_csv(os.path.join(d, t + '.csv'), keep_default_na=False, dtype=TEXT,
                         **EXACT) for t in TABLES if t != 'events' or os.path.exists(os.path.join(d, 'events.csv'))}
    ds['acq'] = json.load(open(os.path.join(d, 'acquisition.json'), encoding='utf-8'))
    return ds


def compare(a, b, tol=0.0):
    """Mark-by-mark comparison of two canonical data sets keyed by (track_id, frame), for every subject present in either."""
    P, Q = load(a), load(b); A, B = P['observations'], Q['observations']; AX = space.axes(P)
    if space.axes(Q) != AX:
        raise ValueError('one data set holds z and the other does not')
    A, B = [o.astype({c: float for c in AX}) for o in (A, B)]
    k = ['track_id', 'frame']; rows = []
    for s in list(dict.fromkeys(list(A['subject_id']) + list(B['subject_id']))):
        x, y = A[A['subject_id'] == s], B[B['subject_id'] == s]
        m = x[k + AX].merge(y[k + AX], on=k, how='outer', indicator=True); both = m[m['_merge'] == 'both']
        d = float(space.norm(np.column_stack([both[c + '_x'] - both[c + '_y'] for c in AX])).max()) if len(both) else 0.0
        oa, ob = int((m['_merge'] == 'left_only').sum()), int((m['_merge'] == 'right_only').sum())
        rows.append(dict(subject_id=s, rows_a=int(len(x)), rows_b=int(len(y)), compared=int(len(both)), largest_difference=d,
                         only_a=oa, only_b=ob, identical=bool(oa == 0 and ob == 0 and d <= tol and len(both) > 0),
                         tracks_only_a=sorted(set(x['track_id']) - set(y['track_id']))[:10],
                         tracks_only_b=sorted(set(y['track_id']) - set(x['track_id']))[:10]))
    return dict(a=os.path.abspath(a), b=os.path.abspath(b), tolerance=tol, subjects=len(rows),
                identical=sum(r['identical'] for r in rows), per_subject=rows)


def bundle_summary(B):
    man = json.load(open(os.path.join(B, 'manifest.json'), encoding='utf-8'))
    T = pd.read_csv(os.path.join(B, 'tables', 'ingest', 'tracks.csv'), keep_default_na=False, dtype=str)
    S = pd.read_csv(os.path.join(B, 'tables', 'ingest', 'subjects.csv'), keep_default_na=False, dtype=str)
    S = S.rename(columns={[c for c in S.columns if c not in ('dataset_id', 'subject_id')][0]: 'group'})      # the first factor is the group
    M = pd.read_parquet(os.path.join(B, 'tables', 'metrics', 'track_metrics_long.parquet'))
    tips = T[T['role'] == 'tip'].merge(S, on=['dataset_id', 'subject_id'])
    c = M[M['metric'] == 'n0.track_completeness'].merge(tips[['track_id', 'group']], on='track_id')
    V = json.load(open(os.path.join(B, 'tables', 'ingest', 'validation_report.json'), encoding='utf-8'))
    return dict(files=man['n_files'], data_kind=man['data_kind'], subjects=int(len(S)),
                groups=S.groupby('group', sort=False).size().astype(int).to_dict(), tips=int(len(tips)),
                tips_per_group=tips.groupby('group', sort=False).size().astype(int).to_dict(), units=int(tips['unit_id'].nunique()),
                tips_with_values_per_epoch=c.groupby('epoch').size().astype(int).to_dict(),
                completeness_median_per_epoch=c.groupby('epoch')['value'].median().round(3).to_dict(),
                track_metric_rows=int(len(M)), metrics=int(M['metric'].nunique()),
                figures=len(glob.glob(os.path.join(B, 'figures', '**', '*.pdf'), recursive=True)),
                validation=dict(status=V['status'], warnings=[(i['rule'], i['n']) for i in V['issues']]))
