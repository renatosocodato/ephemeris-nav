#!/usr/bin/env python3
"""Tests of three-dimensional data (n_dim: 3): the readers and writers of every format with z, the declared projection, every fault by
name, and what the metrics must obey in space: a plane at constant z gives the values of the plane, a rotation of space changes nothing
but what refers to the axes, a mirror image reverses the handedness and nothing else.

Usage: python3 conformance/space_contract.py          (exit code 1 on any failure)
"""
import json, os, shutil, sys, tempfile
import numpy as np
import pandas as pd
import yaml
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import core, imagej, ingest, space  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402
DEMO = os.path.join(HERE, 'examples', 'demo_dataset'); SPEC = yaml.safe_load(open(os.path.join(HERE, 'spec', 'three_dimensions.yaml'), encoding='utf-8')); fail = []


def check(name, ok, detail=''):
    print('  %-92s %s' % (name, 'ok' if ok else 'FAIL ' + str(detail)[:400]))
    if not ok:
        fail.append(name)


def rd(d, t):
    return pd.read_csv(os.path.join(d, t + '.csv'), dtype=dict(subject_id=str, unit_id=str, track_id=str), keep_default_na=False, **EXACT)


def make(out, z, subjects=('S1', 'S4'), n_dim=3, turn=None, **more):
    """Two subjects of the demonstration with a depth z(track number, frame, role), turned or not by an orthogonal matrix."""
    os.makedirs(out); O, K, S, E = (rd(DEMO, t) for t in ('observations', 'tracks', 'subjects', 'events')); g = np.random.default_rng(3)
    O, K, S, E = O[O['subject_id'].isin(subjects)].copy(), K[K['subject_id'].isin(subjects)], S[S['subject_id'].isin(subjects)], E[E['scope_id'].isin(subjects)]
    O['z'] = z(O, g); P = O[['x', 'y', 'z']].to_numpy()
    if turn is not None:
        O[['x', 'y', 'z']] = P @ np.asarray(turn).T
    if n_dim == 2:
        O = O.drop(columns='z')
    for n, t in zip(('observations', 'tracks', 'subjects', 'events'), (O, K, S, E)):
        t.to_csv(os.path.join(out, n + '.csv'), index=False, float_format='%.17g', lineterminator='\n')
    A = json.load(open(os.path.join(DEMO, 'acquisition.json'), encoding='utf-8')); A.update(n_dim=n_dim, **(dict(z_orientation='into_sample') if n_dim == 3 else {})); A.update(more)
    json.dump(A, open(os.path.join(out, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1); return out


def wander(O, g):
    """Every tip moves along z; the somas and the lesion stay at the depth of their cell; planes 0.5 um apart."""
    n = O.groupby('track_id').ngroup().to_numpy(); tip = (O['role'] == 'tip').to_numpy(); step = np.where(tip, g.normal(0, 0.7, len(O)), 0.0)
    walk = pd.Series(step).groupby(n).cumsum().to_numpy(); return np.round((g.normal(0, 5, n.max() + 1)[n] * tip + walk) / 0.5) * 0.5


def stops(f):
    try:
        f()
    except (ValueError, OSError) as e:
        return str(e)
    return ''


def same_marks(a, b):
    key = ['subject_id', 'unit_id', 'track_id', 'frame']; A, B = (rd(d, 'observations').sort_values(key).reset_index(drop=True) for d in (a, b))
    return len(A) == len(B) and (A[key] == B[key]).all().all() and np.allclose(A[['x', 'y', 'z']].astype(float), B[['x', 'y', 'z']].astype(float), rtol=0, atol=1e-9)


def meta_of(d):
    A = json.load(open(os.path.join(d, 'acquisition.json'), encoding='utf-8')); S = rd(d, 'subjects'); K = rd(d, 'tracks')
    return dict(acquisition={k: v for k, v in A.items() if k != 'declared'}, subjects={r['subject_id']: {k: v for k, v in r.items() if k not in ('dataset_id', 'subject_id')} for r in S.to_dict('records')},
                event=dict(name='lesion', reference_role='reference:lesion', boundary_policy='exclude_crossing_step'), labels={r.label_original: dict(role=r.role, scope=r.scope) for r in K.itertuples()})


def readers(tmp):
    print('three dimensions: readers and writers')
    d = make(os.path.join(tmp, 'src'), wander); r = ingest.validate(d); check('a data set with z passes', r['status'] == 'pass' and not {'W12'} & {i['rule'] for i in r['issues']}, ingest.summary(r))
    M = meta_of(d); M['acquisition']['dataset_id'] = 'trip'; w = os.path.join(tmp, 'books'); base = os.path.join(tmp, 'base')
    B = ingest.write_workbook_single(d, w); ingest.read_workbook_single(B, M, base); O = rd(base, 'observations')
    src = rd(d, 'observations'); K = lambda t: t.groupby(['subject_id', 'frame'])[['x', 'y', 'z']].sum(); check('workbooks with x, y, z under every label give the marks back', len(O) == len(src) and np.allclose(K(O), K(src), atol=1e-6), (len(O), len(src)))
    L = O.assign(subject=O['subject_id'], unit=O['unit_id'].map(lambda u: u.split('|')[-1]), label=O['track_id'].map(dict(zip(rd(base, 'tracks')['track_id'], rd(base, 'tracks')['label_original']))))
    first = L[L['unit_id'] != '']['unit'].iloc[0]; L.loc[L['unit_id'] == '', 'unit'] = first; T = L[['subject', 'unit', 'label', 'frame', 'x', 'y', 'z']]; p = os.path.join(tmp, 'long.csv'); T.to_csv(p, index=False, float_format='%.17g')
    ingest.read_long_table([p], M, os.path.join(tmp, 'l3')); check('a long table with z', same_marks(base, os.path.join(tmp, 'l3')))
    for form in imagej.FORMS:
        o = os.path.join(tmp, form); files, _ = imagej.write_imagej(base, o, form, 0.25); imagej.read_imagej(files, os.path.join(o, 'imagej_metadata.yaml'), os.path.join(o, 'back')); check('%s, there and back' % form, same_marks(base, os.path.join(o, 'back')))
    # n_dim 2 and a source with a depth
    M2 = dict(M, acquisition={k: v for k, v in M['acquisition'].items() if k != 'z_orientation'}); M2['acquisition']['n_dim'] = 2; MP = dict(M2, acquisition=dict(M2['acquisition'], z='project')); say = 'the source holds a depth'
    J = lambda form: ([os.path.join(tmp, form, f) for f in sorted(os.listdir(os.path.join(tmp, form))) if f.endswith(imagej.FORMS[form])], yaml.safe_load(open(os.path.join(tmp, form, 'imagej_metadata.yaml'), encoding='utf-8')))
    ways = [('workbooks', lambda m, o: ingest.read_workbook_single(B, m, o)), ('a long table', lambda m, o: ingest.read_long_table([p], m, o)), ('a session of TrackMate', lambda m, o: imagej.read_imagej(J('trackmate')[0], dict(J('trackmate')[1], acquisition=m['acquisition']), o)),
            ('MTrackJ', lambda m, o: imagej.read_imagej(J('mtrackj')[0], dict(J('mtrackj')[1], acquisition=m['acquisition']), o))]
    for i, (what, f) in enumerate(ways):
        o = os.path.join(tmp, 'p%d' % i); e = stops(lambda: f(M2, o)); check('stopped: %s with z and n_dim 2' % what, say in e and not os.path.exists(o), e)
        r = f(MP, o); P = rd(o, 'observations'); check('  read with z: project, and the projection is recorded', r['status'] == 'pass' and 'z' not in P and len(P) == len(O) and json.load(open(os.path.join(o, 'acquisition.json'), encoding='utf-8'))['z'] == 'project')
    q = os.path.join(tmp, 'other.csv'); T.rename(columns={'z': 'Position Z'}).to_csv(q, index=False); check('stopped: a depth under another name', 'column Position Z' in stops(lambda: ingest.read_long_table([q], M2, os.path.join(tmp, 'x1'))))
    T.assign(z=0.0).to_csv(q, index=False); check('a column z that never varies is no depth', ingest.read_long_table([q], M2, os.path.join(tmp, 'x2'))['status'] == 'pass')
    T.drop(columns='z').to_csv(q, index=False); check('stopped: n_dim 3 and a table without z', 'columns z absent' in stops(lambda: ingest.read_long_table([q], M, os.path.join(tmp, 'x3'))))
    H = T.copy(); H.loc[H.index[4], 'z'] = np.nan; H.to_csv(q, index=False); check('stopped: a mark without its z', 'row 5: x, y and z not all present' in stops(lambda: ingest.read_long_table([q], M, os.path.join(tmp, 'x4'))))
    for k, v, what in (('n_dim', 4, 'four dimensions'), ('z', 'project', 'a projection and n_dim 3'), ('z_orientation', 'up', 'an unknown direction of z'), ('localization_error_z', -1, 'a negative marking error along z')):
        e = stops(lambda: ingest.read_long_table([p], dict(M, acquisition=dict(M['acquisition'], **{k: v})), os.path.join(tmp, 'x5'))); check('stopped: ' + what, k in e, e)


def tables(d):
    """Every value per track, unit and field, as one column."""
    R = core.compute(core.read_dataset(d)); L = [R[n] for n in ('track_metrics_long', 'unit_metrics_long', 'field_metrics_long')]
    T = pd.concat([x.assign(entity=x[c]) for x, c in zip(L, ('track_id', 'unit_id', 'subject_id'))]); return T.assign(reference=T['reference'].fillna('')).set_index(['entity', 'epoch', 'reference', 'metric'])[['value']].sort_index()


def differs(a, b, sign=1.0, tol=1e-7):
    """Metrics whose values differ between two tables, by card."""
    j = a.index.union(b.index); a, b = a.reindex(j), b.reindex(j); u, v = a['value'].astype(float).to_numpy(), sign * b['value'].astype(float).to_numpy()
    bad = (np.isnan(u) != np.isnan(v)) | (np.abs(u - v) > tol * np.maximum(1.0, np.abs(u))); return {'.'.join(m.split('.')[:2]) for m in a.index.get_level_values('metric')[bad]}


def laws(tmp):
    print('three dimensions: what the metrics obey')
    defined = {k for part in ('definition', 'not_defined', 'space_only') for k in SPEC[part]}
    a = tables(make(os.path.join(tmp, 'flat2'), lambda O, g: 0.0 * O['x'], n_dim=2)); b = tables(make(os.path.join(tmp, 'flat3'), lambda O, g: 0.0 * O['x'] + 7.5)); D = differs(a, b)
    check('a plane at constant z: only the metrics with a definition of their own in space differ', D <= defined, sorted(D - defined))
    q, _ = np.linalg.qr(np.random.default_rng(5).normal(size=(3, 3))); q = q * np.sign(np.linalg.det(q)); s = tables(make(os.path.join(tmp, 'space'), wander)); t = tables(make(os.path.join(tmp, 'turned'), wander, turn=q)); D = differs(s, t)
    grid = {'n2.path_fractal_dimension', 'n2.explored_volume_rate', 'n10.full_surveillance_time', 'n10.territory_coverage', 'n10.territory_overlap', 'n18.revisit_rate', 'n18.search_efficiency'}; axis = grid | {'n21.tip_depth'}      # counted in cubes along the axes, or measured along z
    check('a rotation of space: nothing differs but what refers to the axes', D <= axis, sorted(D - axis))
    m = tables(make(os.path.join(tmp, 'mirror'), wander, turn=np.diag([1.0, 1.0, -1.0]))); D = differs(s, m); hand = {'n16.handedness_index', 'n16.mirror_asymmetry', 'n21.tip_depth'}
    check('a mirror image: only the handedness, the depth and the counts of cubes differ', D and D <= hand | grid, sorted(D - hand - grid)); pick = lambda x: x[x.index.get_level_values('metric').str.startswith(tuple(hand))]
    check('  and they change sign', not differs(pick(s), pick(m), -1.0), sorted(differs(pick(s), pick(m), -1.0)))
    o = tables(make(os.path.join(tmp, 'out'), wander, z_orientation='out_of_sample')); D = differs(s, o); check('z out of the sample instead of into it: only the handedness and the depth change sign', D <= hand and not differs(pick(s), pick(o), -1.0), sorted(D))
    from scipy.spatial import ConvexHull
    g = np.random.default_rng(11); worst = 0.0
    for i in range(300):
        P = g.normal(size=(int(g.integers(5, 60)), 3)); P = np.round(P * 4) / 4 if i % 2 else P
        try:
            H = ConvexHull(P)
        except Exception:
            continue
        h = space.hull3(P); worst = max(worst, abs(h['volume'] - H.volume) / H.volume, abs(h['area'] - H.area) / H.area)
    check('the convex hull: volume and surface as Qhull gives them, on 300 clouds', worst < 1e-9, worst)


def main():
    tmp = tempfile.mkdtemp(prefix='nav_space_')
    try:
        readers(tmp); laws(tmp)
    finally:
        shutil.rmtree(tmp)
    print('three dimensions: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail))); return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
