"""The warehouse: bundles kept in one local store of Parquet tables under one schema, and read across data sets.

  add(store, bundle)                 a new version of the data set, or nothing when the same tables are already there
  catalog(store)                     one row per version
  query(store, table, ...)           a table over data sets, with columns dataset and version; the latest version of each unless told otherwise
  reference(store, dataset)          where each group mean of a data set lies among the group means of the others, epoch by epoch
  collapse(store)                    n20.scaling_collapse: displacement curves rescaled by speed and persistence, and how much closer that brings them
  remove(store, dataset, version)    the only way anything leaves
Layout: tables/<layer>/<table>/dataset=<id>/version=<n>/part.parquet (a layout any columnar engine reads), bundles/<id>/<n>/ and catalog.csv.
Reference tables of the simulators (tables/quality, apart from the noise of the data set, and tables/synthetic) stay in the bundles.
"""
import datetime
import glob
import hashlib
import json
import math
import os
import shutil
from urllib.parse import quote

import numpy as np
import pandas as pd

from .paths import EXACT, TEXT
import pyarrow as pa
import pyarrow.parquet as pq

from .physical import TO_MIN, TO_UM

SCHEMA = 1
QUALITY = ('noise', 'recoverability', 'recovery_at_design', 'twin_parameters')
KEY = ['epoch', 'reference', 'metric']


def _tables(bundle):
    out = []
    for f in sorted(glob.glob(os.path.join(bundle, 'tables', '*', '*.csv'))):
        layer, name = f.split(os.sep)[-2], os.path.basename(f)[:-4]
        if layer != 'synthetic' and (layer != 'quality' or name in QUALITY):
            out.append((layer + '/' + name, f))
    return out


def _path(store, table, dataset, version):
    return os.path.join(store, 'tables', *table.split('/'), 'dataset=' + quote(dataset, safe=''), 'version=%d' % version)


def catalog(store):
    """The catalogue of a warehouse: one row per version of a data set."""
    f = os.path.join(store, 'catalog.csv')
    if not os.path.exists(f):
        raise SystemExit('%s is not a warehouse (no catalog.csv)' % store)
    return pd.read_csv(f, dtype={'dataset': str, 'fingerprint': str}, keep_default_na=False)


def _latest(C):
    return C[C['version'] == C.groupby('dataset')['version'].transform('max')]


def add(store, bundle):
    """Keep a finished bundle as a new version of its data set. Returns its row of the catalogue and whether it is new: the same tables again add
    nothing. The tables are written before the catalogue, so that a run cut short leaves no version behind."""
    man = os.path.join(bundle, 'manifest.json'); acq = os.path.join(bundle, 'tables', 'ingest', 'acquisition.json')
    for f in (man, acq):
        if not os.path.exists(f):
            raise SystemExit('%s is not a finished bundle: %s absent' % (bundle, os.path.relpath(f, bundle)))
    A, T = json.load(open(acq, encoding='utf-8')), _tables(bundle); h = hashlib.sha256()
    for t, f in T:
        h.update(t.encode()); h.update(open(f, 'rb').read())
    ds, fp = str(A['dataset_id']), h.hexdigest(); os.makedirs(store, exist_ok=True); cf = os.path.join(store, 'catalog.csv'); C = catalog(store) if os.path.exists(cf) else pd.DataFrame()
    if not len(C) and os.listdir(store) and not os.path.exists(cf):
        raise SystemExit('%s is neither empty nor a warehouse' % store)
    mine = C[C['dataset'] == ds] if len(C) else C
    if len(mine) and fp in set(mine['fingerprint']):
        return mine[mine['fingerprint'] == fp].iloc[0].to_dict(), False
    n = int(mine['version'].max()) + 1 if len(mine) else 1; rows = {}
    for t, f in T:
        d = pd.read_csv(f, dtype=TEXT, **EXACT, low_memory=False); rows[t] = len(d)
        d = pd.DataFrame({c: (d[c].astype(float) if d[c].dtype.kind in 'iuf' else d[c].where(d[c].isna(), d[c].astype(str)).astype(object)) for c in d.columns})      # one type per kind of column, so that data sets join
        p = _path(store, t, ds, n); shutil.rmtree(p, ignore_errors=True); os.makedirs(p); pq.write_table(pa.Table.from_pandas(d, preserve_index=False), os.path.join(p, 'part.parquet'))
    b = os.path.join(store, 'bundles', quote(ds, safe=''), str(n)); os.makedirs(b, exist_ok=True); shutil.copy(man, b); shutil.copy(acq, b); M = json.load(open(man, encoding='utf-8'))
    row = dict(dataset=ds, version=n, added=datetime.date.today().isoformat(), fingerprint=fp, bundle=os.path.basename(os.path.abspath(bundle)), software=str(M.get('run', {}).get('software_version', '')), specification=str(M.get('run', {}).get('spec_version', '')), subjects=rows.get('ingest/subjects', 0), tracks=rows.get('ingest/tracks', 0),
               tables=len(T), frame_interval=A['frame_interval'], time_unit=A['time_unit'], length_unit=A['length_unit'], data_kind=A.get('data_kind', 'empirical'), causal_use=A.get('causal_use', ''), schema=SCHEMA)
    C = pd.concat([C, pd.DataFrame([row])], ignore_index=True); C.to_csv(cf + '.new', index=False, lineterminator='\n'); os.replace(cf + '.new', cf)
    return row, True


def remove(store, dataset, version):
    """Delete one version of a data set from the warehouse."""
    C = catalog(store); k = (C['dataset'] == dataset) & (C['version'] == int(version))
    if not k.any():
        raise SystemExit('%s version %s is not in the warehouse' % (dataset, version))
    C[~k].to_csv(os.path.join(store, 'catalog.csv'), index=False, lineterminator='\n')
    for t in glob.glob(os.path.join(store, 'tables', '*', '*')):
        shutil.rmtree(_path(store, os.path.relpath(t, os.path.join(store, 'tables')).replace(os.sep, '/'), dataset, int(version)), ignore_errors=True)
    shutil.rmtree(os.path.join(store, 'bundles', quote(dataset, safe=''), str(version)), ignore_errors=True)


def query(store, table, datasets=None, metric=None, all_versions=False):
    """One table over the data sets of a warehouse, for instance 'metrics/track_metrics_long': the latest version of each unless all_versions."""
    C = catalog(store); C = C if all_versions else _latest(C); bad = sorted(set(datasets or []) - set(C['dataset']))
    if bad:
        raise SystemExit('not in the warehouse: %s' % ', '.join(bad))
    if not os.path.isdir(os.path.join(store, 'tables', *table.split('/'))):
        raise SystemExit('no table %s; there are: %s' % (table, ', '.join(sorted(os.path.relpath(t, os.path.join(store, 'tables')).replace(os.sep, '/') for t in glob.glob(os.path.join(store, 'tables', '*', '*'))))))
    out = []
    for r in C.itertuples():
        f = os.path.join(_path(store, table, r.dataset, r.version), 'part.parquet')
        if (datasets and r.dataset not in datasets) or not os.path.exists(f):
            continue
        d = pq.ParquetFile(f).read().to_pandas()
        if metric:
            if 'metric' not in d.columns:
                raise SystemExit('table %s has no column metric' % table)
            d = d[d['metric'] == metric]
        d.insert(0, 'dataset', r.dataset); d.insert(1, 'version', r.version); out.append(d)
    out = [d for d in out if len(d)]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def reference(store, dataset):
    """Each group mean of `dataset` beside the group means of the other data sets, for the same metric, epoch, reference and unit. The unit of
    inference stays the track inside each data set; across data sets a group mean counts once. position: share of the other means below."""
    S = query(store, 'summaries/summaries')
    if not len(S) or dataset not in set(S['dataset']):
        raise SystemExit('%s is not in the warehouse' % dataset)
    S['reference'] = S['reference'].fillna('') if 'reference' in S else ''; S = S[S['mean'].notna()]; K = KEY + ['unit']; S['unit'] = S['unit'].fillna(''); a, o = S[S['dataset'] == dataset], S[S['dataset'] != dataset]; g = {k: z for k, z in o.groupby(K, sort=True)}; rows = []
    for r in a.itertuples():
        z = g.get((r.epoch, r.reference, r.metric, r.unit)); v = np.sort(z['mean'].to_numpy(float)) if z is not None else np.array([]); q = (lambda p: float(np.quantile(v, p))) if len(v) else (lambda p: math.nan)
        rows.append(dict(dataset=dataset, group=r.group, epoch=r.epoch, reference=r.reference, metric=r.metric, unit=r.unit, mean=r.mean, ci90_low=r.ci90_low, ci90_high=r.ci90_high, n_tracks=r.n_tracks, others=len(v), other_datasets=z['dataset'].nunique() if z is not None else 0,
                         others_low=q(0.05), others_median=q(0.5), others_high=q(0.95), position=float((v < r.mean).mean()) if len(v) else math.nan, data_kind=r.data_kind, others_kind=', '.join(sorted(set(z['data_kind']))) if z is not None else '', causal_use='descriptive'))
    return pd.DataFrame(rows)


def _apart(p, q):
    """Mean distance of two curves in log10 over the abscissae they share; missing when they share less than a factor of two."""
    lo, hi = max(p[0][0], q[0][0]), min(p[0][-1], q[0][-1])
    if hi - lo < math.log10(2):
        return math.nan
    x = np.linspace(lo, hi, 50); return float(np.abs(np.interp(x, *p) - np.interp(x, *q)).mean())


def collapse(store, datasets=None):
    """(curves, quality). A curve is the mean squared displacement of one group and epoch of a data set, against lag, in um and min; rescaled, it is
    divided by (S P)^2 and the lag by P, S the mean speed and P the persistence time of the same group and epoch. quality = 1 - D / D0, D the mean
    distance of the pairs of curves from different data sets after rescaling and D0 before it: 1 when the curves fall on one another, 0 when the
    rescaling brings nothing, below 0 when it drives them apart."""
    C, S, A = query(store, 'curves/curve_summaries', datasets), query(store, 'summaries/summaries', datasets), _latest(catalog(store)).set_index('dataset')
    m = {(r.dataset, r.group, r.epoch, r.metric): r.mean for r in S[S['metric'].isin(['n3.mean_speed', 'n5.persistence_time'])].itertuples()}; rows, cur = [], {}
    for (d, g, e), z in C[(C['curve'] == 'n5.msd') & (C['n_tracks'] >= 5) & (C['mean'] > 0)].groupby(['dataset', 'group', 'epoch'], sort=True):
        fl, ft = TO_UM.get(A.loc[d, 'length_unit']), TO_MIN.get(A.loc[d, 'time_unit']); s, p = m.get((d, g, e, 'n3.mean_speed'), math.nan), m.get((d, g, e, 'n5.persistence_time'), math.nan)
        if fl is None or ft is None or not (s > 0 and p > 0) or len(z) < 2:
            continue
        z = z.sort_values('lag_time', kind='stable'); t, y = z['lag_time'].to_numpy(float) * ft, z['mean'].to_numpy(float) * fl * fl; s, p = s * fl / ft, p * ft; xr, yr = t / p, y / (s * p) ** 2
        cur[(d, g, e)] = ((np.log10(t), np.log10(y)), (np.log10(xr), np.log10(yr)))
        rows += [dict(dataset=d, group=g, epoch=e, lag_time=a, msd=b, lag_rescaled=c, msd_rescaled=v, speed=s, persistence_time=p, data_kind=z['data_kind'].iloc[0], causal_use='descriptive') for a, b, c, v in zip(t, y, xr, yr)]
    Q = []
    for e in sorted({k[2] for k in cur}):
        K = [k for k in sorted(cur) if k[2] == e]; P = [(i, j) for a, i in enumerate(K) for j in K[a + 1:] if i[0] != j[0]]; D = np.array([[_apart(cur[i][w], cur[j][w]) for w in (0, 1)] for i, j in P]).reshape(-1, 2); ok = ~np.isnan(D).any(axis=1); D = D[ok]
        Q.append(dict(metric='n20.scaling_collapse', epoch=e, value=float(1 - D[:, 1].mean() / D[:, 0].mean()) if len(D) and D[:, 0].mean() > 0 else math.nan, distance_before=float(D[:, 0].mean()) if len(D) else math.nan, distance_after=float(D[:, 1].mean()) if len(D) else math.nan,
                      pairs=int(len(D)), pairs_apart=int((~ok).sum()), curves=len(K), datasets=len({k[0] for k in K}), unit='1', causal_use='descriptive', na_reason='' if len(D) else 'needs_additional_data'))
    return pd.DataFrame(rows), pd.DataFrame(Q)
