#!/usr/bin/env python3
"""The evidence on real tracks, from the tables of evidence/data to every table and figure, in one command.

    python3 evidence/run.py [--out evidence/results] [--celltrackr <directory with the R package>] [--no-figures]

1. agreement: the same tracks through this software, celltrackR, and TrackMate and CellTracksColab (the values their authors published).
2. published: the directedness of an article, computed again from its deposited tracks, and what the other levels add.
3. truth: tracks made from known motion at the design of the article, seen with more and more marking error.
"""
import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import yaml

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'python'))
from ephemeris_nav import bundle, core, ingest, noise  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402

EF = os.path.join(HERE, 'data', 'electric_field'); FI = os.path.join(HERE, 'data', 'filopodia')
SEED = 20261224
SAME = 1e-7                                   # largest relative difference that counts as the same value (an arc cosine keeps about eight digits)
LATTICE = 0.6198                              # one pixel of the article's images, um
ERRORS = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0)      # marking error of the simulated tracks, um per axis
N_TRUE = 150


def data_set(marks, dt, group='all'):
    """Canonical tables in memory from track, frame, x, y; each track is a unit of its own."""
    m = marks.sort_values(['track', 'frame'], kind='stable')
    obs = pd.DataFrame(dict(dataset_id='evidence', subject_id=group, unit_id=m['track'], track_id=m['track'], role='tip', frame=m['frame'].astype(int), x=m['x'], y=m['y'], data_kind='empirical')).reset_index(drop=True)
    tracks = obs.drop_duplicates('track_id')[['dataset_id', 'track_id', 'unit_id', 'subject_id', 'role']].assign(scope='track').reset_index(drop=True)
    return dict(obs=obs, tracks=tracks, subjects=pd.DataFrame([dict(dataset_id='evidence', subject_id=group, group=group)]), events=pd.DataFrame(),
                acq=dict(dataset_id='evidence', frame_interval=dt, time_unit='min', length_unit='um', n_dim=2, axis_orientation='y_down'), path='')


def wide(res):
    """One row per track: the metrics that need no reference, and the mean absolute turning angle and the largest speed of its steps."""
    T = res['track_metrics_long']; W = T[T['reference'] == ''].pivot(index='track_id', columns='metric', values='value')
    s = res['steps']; W['mean_abs_turning'] = s['turning_angle'].abs().groupby(s['track_id']).mean(); W['max_speed'] = s['planar_speed'].groupby(s['track_id']).max()
    W['has_zero_step'] = (s['planar_speed'] == 0).groupby(s['track_id']).any()
    return W


def celltrackr(marks, lib, tmp, name):
    p, o = os.path.join(tmp, name + '.csv'), os.path.join(tmp, name + '_celltrackr.csv')
    marks[['track', 't', 'x', 'y']].to_csv(p, index=False, float_format='%.17g', lineterminator='\n')
    r = subprocess.run(['Rscript', os.path.join(HERE, 'celltrackr.R'), p, o, lib or ''], capture_output=True, text=True, encoding='utf-8')
    if r.returncode:
        raise SystemExit('celltrackR did not run (install.packages("celltrackR"), or name its directory with --celltrackr):\n' + r.stderr[-600:])
    return pd.read_csv(o).set_index('track'), r.stdout.strip()


def their_way(marks, dt):
    """The other programs' definitions, applied here to the same marks: a missing frame is bridged by a straight step that lasts as long as the gap."""
    out = {}
    for t, m in marks.groupby('track', sort=True):
        x = m[['x', 'y']].to_numpy(); u = np.diff(x, axis=0); ln = np.hypot(u[:, 0], u[:, 1]); d = np.diff(m['frame'].to_numpy()) * (dt[t] if hasattr(dt, 'index') else dt); s = ln / d
        c = [math.acos(max(-1.0, min(1.0, float(u[i] @ u[i + 1]) / (ln[i] * ln[i + 1])))) if ln[i] * ln[i + 1] > 0 else np.nan for i in range(len(u) - 1)]
        c = np.array(c); k = ~np.isnan(c); net = float(np.hypot(*(x[-1] - x[0]))); far = float(np.hypot(*(x - x[0]).T).max())
        out[t] = dict(path=ln.sum(), net=net, whole=net / d.sum(), overall_speed=ln.sum() / d.sum(), mean_speed=s.mean(), median_speed=np.median(s), max_speed=s.max(), straight=net / ln.sum() if ln.sum() > 0 else np.nan, tortuous=ln.sum() / net if net > 0 else np.nan,
                      cv=s.std() / s.mean() if s.mean() > 0 else np.nan, far=far, msd=(ln ** 2).mean(), turn=c[k].mean() if k.any() else np.nan, turn_rate=(c / d[1:])[k].mean() if k.any() else np.nan)
    return pd.DataFrame(out).T


def rows(data, program, A, B, U, pairs):
    """Agreement of two programs on the same tracks, apart for tracks without a missing frame, and with one; then with their definition applied here."""
    out = []
    for ours, theirs, a, b, key, note in pairs(A, B):
        for gaps, sel in (('none', ~A['gap']), ('some', A['gap'])):
            x, y = a[sel].astype(float), b[sel].astype(float); ok = np.isfinite(x) & np.isfinite(y)
            if not sel.any():
                continue
            d = (x[ok] - y[ok]).abs() / np.maximum(y[ok].abs(), 1e-12); d = d.where((x[ok] - y[ok]).abs() > 1e-9, 0.0)
            w = U[key][sel].astype(float) if key else x; k2 = np.isfinite(w) & np.isfinite(y); e = (w[k2] - y[k2]).abs(); e = (e / np.maximum(y[k2].abs(), 1e-12)).where(e > 1e-9, 0.0)
            out.append(dict(data=data, program=program, metric=ours, their_name=theirs, missing_frames=gaps, tracks=int(sel.sum()), both_defined=int(ok.sum()),
                            only_ours=int((np.isfinite(x) & ~np.isfinite(y)).sum()), only_theirs=int((~np.isfinite(x) & np.isfinite(y)).sum()),
                            same=int((d <= SAME).sum()), same_with_their_definition=int((e <= SAME).sum()), median_ratio=float((x[ok] / y[ok].where(y[ok] != 0)).median()) if ok.any() else np.nan,
                            largest_relative_difference=float(d.max()) if ok.any() else np.nan, why_they_differ=note))
    return out


BRIDGE = 'a missing frame: they join the two marks around it by a straight step, here no step is made'


def with_celltrackr(A, B):
    yield 'n2.path_length', 'trackLength', A['n2.path_length'], B['trackLength'], 'path', BRIDGE
    yield 'n2.net_displacement', 'displacement', A['n2.net_displacement'], B['displacement'], '', ''
    yield 'n3.mean_speed', 'speed', A['n3.mean_speed'], B['speed'], 'overall_speed', BRIDGE
    yield 'n2.straightness', 'straightness', A['n2.straightness'], B['straightness'], 'straight', 'a missing frame: the ratio is not given here'
    yield 'n2.gyration_anisotropy', 'asphericity', A['n2.gyration_anisotropy'], B['asphericity'], '', ''
    yield 'n5.msd.lag1', 'squareDisplacement, one step', A['n5.msd.lag1'], B['msd1'], 'msd', BRIDGE
    yield 'n2.amplitude', 'maxDisplacement', A['n2.amplitude'], B['maxDisplacement'], 'far', 'farthest two positions here; farthest from the first position there'
    yield 'mean absolute n1.turning_angle', 'meanTurningAngle', A['mean_abs_turning'], B['meanTurningAngle'], 'turn', BRIDGE


def with_published(A, P):
    yield 'n2.path_length', 'Total Distance Traveled', A['n2.path_length'], P['Total Distance Traveled'], 'path', BRIDGE
    yield 'n2.net_displacement', 'TRACK_DISPLACEMENT', A['n2.net_displacement'], P['TRACK_DISPLACEMENT'], '', ''
    yield 'n2.global_velocity', 'MEAN_STRAIGHT_LINE_SPEED', A['n2.global_velocity'] / 60, P['MEAN_STRAIGHT_LINE_SPEED'], '', ''
    yield 'n3.mean_speed', 'Mean Speed', A['n3.mean_speed'] / 60, P['Mean Speed'], 'mean_speed', BRIDGE
    yield 'n3.median_speed', 'Median Speed', A['n3.median_speed'] / 60, P['Median Speed'], 'median_speed', BRIDGE
    yield 'largest n1.planar_speed', 'Max Speed', A['max_speed'] / 60, P['Max Speed'], 'max_speed', BRIDGE
    yield 'n2.straightness', 'Directionality', A['n2.straightness'], P['Directionality'], 'straight', 'a missing frame: the ratio is not given here'
    yield 'n2.straightness', 'CONFINEMENT_RATIO', A['n2.straightness'], P['CONFINEMENT_RATIO'], 'straight', 'a missing frame: the ratio is not given here'
    yield 'n2.tortuosity', 'Tortuosity', A['n2.tortuosity'], P['Tortuosity'], 'tortuous', 'a missing frame: the ratio is not given here'
    yield 'n2.convex_hull_area', 'Spatial Coverage', A['n2.convex_hull_area'], P['Spatial Coverage'], '', ''
    yield 'n3.speed_cv', 'Speed Standard Deviation / Mean Speed', A['n3.speed_cv'], P['Speed Standard Deviation'] / P['Mean Speed'], 'cv', 'sum of squares over n - 1 here, over n there; ' + BRIDGE
    yield 'n2.amplitude', 'MAX_DISTANCE_TRAVELED', A['n2.amplitude'], P['MAX_DISTANCE_TRAVELED'], 'far', 'farthest two positions here; farthest from the first position there'
    yield 'mean absolute n1.turning_angle / interval', 'MEAN_DIRECTIONAL_CHANGE_RATE', A['mean_abs_turning'] / P['dt'], P['MEAN_DIRECTIONAL_CHANGE_RATE'], 'turn_rate', 'turns next to a step of length zero; ' + BRIDGE


# ---------------------------------------------------------------- 1. agreement
def agreement(tmp, lib):
    M = pd.read_csv(os.path.join(EF, 'marks.csv.gz')); M['track'] = M['experiment'] + '|' + M['cell']; M = M.rename(columns=dict(x_um='x', y_um='y')); M['t'] = 5.0 * M['frame']
    A = wide(core.compute(data_set(M, 5.0), summaries=False)); A['gap'] = A['n0.gap_fraction'] > 0
    B, version = celltrackr(M, lib, tmp, 'electric_field'); out = rows('electric field', 'celltrackR ' + version, A, B.reindex(A.index), their_way(M, 5.0), with_celltrackr)
    S = pd.read_csv(os.path.join(FI, 'spots.csv.gz')).rename(columns=dict(x_um='x', y_um='y')); V = pd.read_csv(os.path.join(FI, 'movies.csv'), **EXACT).set_index('movie')
    S['t'] = S['frame'] * S['movie'].map(V['frame_interval_s']) / 60
    A2 = pd.concat([wide(core.compute(data_set(g, V['frame_interval_s'][m] / 60, m), summaries=False)) for m, g in S.groupby('movie', sort=True)]); A2['gap'] = A2['n0.gap_fraction'] > 0
    dt = S.groupby('track')['movie'].first().map(V['frame_interval_s']); U = their_way(S, dt / 60); B2, _ = celltrackr(S, lib, tmp, 'filopodia'); out += rows('filopodia', 'celltrackR ' + version, A2, B2.reindex(A2.index), U, with_celltrackr)
    P = pd.read_csv(os.path.join(FI, 'published_metrics.csv.gz'), **EXACT).set_index('track').reindex(A2.index)
    # one movie of the published table carries the columns of TrackMate of other tracks: its counts of spots are not those of the positions
    P['dt'] = dt; n = S.groupby('track').size(); V['published_counts_agree'] = (P['NUMBER_SPOTS'] == n.reindex(P.index)).groupby(P['movie']).all(); good = P['movie'].map(V['published_counts_agree']).astype(bool)
    Us = U.copy()
    for c in ('overall_speed', 'mean_speed', 'median_speed', 'max_speed', 'turn_rate', 'whole'):        # published per second
        Us[c] = Us[c] / 60
    out += rows('filopodia', 'TrackMate and CellTracksColab, as published', A2[good], P[good], Us[good], with_published)
    T = pd.DataFrame([dict(construct=V['construct'][m], movie=m, interval_in_the_file_s=V['frame_interval_s'][m], interval_in_the_record_s=5.0, published_counts_agree=bool(V['published_counts_agree'][m])) for m in V.index])
    return pd.DataFrame(out), T


# ---------------------------------------------------------------- 2. the published result
def prepare(tmp):
    """The article's tracks through the reader of long tables; the direction of the field is a point 1 m away on the cathode side."""
    M = pd.read_csv(os.path.join(EF, 'marks.csv.gz')); E = pd.read_csv(os.path.join(EF, 'experiments.csv')); M['point'] = 'protrusion 1'
    R = M.groupby(['experiment', 'frame'], as_index=False).agg(cell=('cell', 'min')).assign(x_um=1e6, y_um=160.0, point='far point on the cathode side')
    f = os.path.join(tmp, 'marks.csv'); pd.concat([M, R])[['experiment', 'cell', 'point', 'frame', 'x_um', 'y_um']].to_csv(f, index=False, lineterminator='\n')
    meta = yaml.safe_load(open(os.path.join(EF, 'metadata.yaml'), encoding='utf-8')); meta['subjects'] = {e.subject: dict(group=e.group, genotype=e.genotype, substrate=e.substrate, field=e.field, date=e.date) for e in E.itertuples()}
    d = os.path.join(tmp, 'electric_field'); rep = ingest.read_long_table([f], meta, d)
    if rep['status'] != 'pass':
        raise SystemExit(ingest.summary(rep))
    return d


def published(tmp):
    d = os.path.join(tmp, 'electric_field'); b = os.path.join(tmp, 'bundle'); bundle.build(d, b, os.path.join(ROOT, 'spec'), with_twin=False)
    T = pd.read_csv(os.path.join(b, 'tables', 'metrics', 'track_metrics_long.csv'), keep_default_na=False, na_values=['NaN', ''], low_memory=False); T['reference'] = T['reference'].fillna('')
    g = lambda m, r='': T[(T['metric'] == m) & (T['reference'] == r)].set_index('track_id')['value'].astype(float)
    E = pd.read_csv(os.path.join(EF, 'experiments.csv')).set_index('subject'); K = T.drop_duplicates('track_id').set_index('track_id')['subject_id']
    # the cosine of the angle between the net displacement and the field: (net approach / path) / (net displacement / path)
    D = pd.DataFrame(dict(experiment=K, directedness=g('n6.chemotactic_index', 'cathode') / g('n2.straightness'), mean_speed=g('n3.mean_speed'), approach_rate=g('n6.approach_rate', 'cathode'), straightness=g('n2.straightness'),
                          step_directedness=g('n6.taxis_index', 'cathode'), pause_fraction=g('n3.pause_fraction'), approaching_steps=g('n4.state_occupancy.inward', 'cathode'), retreating_steps=g('n4.state_occupancy.outward', 'cathode'),
                          approach_speed=g('n4.shrink_velocity', 'cathode'), retreat_speed=g('n4.growth_velocity', 'cathode'))).join(E, on='experiment')
    X = D.groupby('experiment', sort=False).agg(cells=('directedness', 'size'), still_cells=('directedness', lambda v: int(v.isna().sum())), recomputed_over_moving_cells=('directedness', 'mean')).reset_index()
    X['recomputed'] = X['recomputed_over_moving_cells'] * (X['cells'] - X['still_cells']) / X['cells']           # the article counts a cell without net displacement as zero
    P = pd.read_csv(os.path.join(EF, 'published_summary.csv')); C = P.merge(E.reset_index().rename(columns=dict(subject='experiment')), on=['genotype', 'field', 'substrate', 'date'], how='left').merge(X, on='experiment', how='left')
    C['difference'] = C['recomputed'] - C['directedness']
    rng = np.random.default_rng(SEED); G = []; S = []
    names = ['directedness', 'step_directedness', 'mean_speed', 'approach_rate', 'straightness', 'pause_fraction', 'approaching_steps', 'retreating_steps', 'approach_speed', 'retreat_speed']
    boot = {}
    for grp, q in D.groupby('group', sort=False):
        for m in names:
            v = q[m].dropna().to_numpy(); bt = rng.choice(v, (4000, len(v))).mean(axis=1); boot[grp, m] = (v.mean(), bt)
            S.append(dict(group=grp, metric=m, n=len(v), mean=v.mean(), ci90_low=np.quantile(bt, .05), ci90_high=np.quantile(bt, .95), unit_of_inference='track', data_kind='empirical'))
    for a, z in (('wt, flat, no field', 'wt, flat, field'), ('pax6, flat, no field', 'pax6, flat, field'), ('pax6, grooves, no field', 'pax6, grooves, field'), ('wt, flat, field', 'pax6, flat, field'), ('wt, flat, no field', 'pax6, flat, no field')):
        for m in names:
            (ma, ba), (mz, bz) = boot[a, m], boot[z, m]
            G.append(dict(contrast='%s minus %s' % (z, a), metric=m, difference=mz - ma, ci90_low=np.quantile(bz - ba, .05), ci90_high=np.quantile(bz - ba, .95), ratio=mz / ma, unit_of_inference='track', data_kind='empirical'))
    return C, pd.DataFrame(S), pd.DataFrame(G), D.reset_index()


# ---------------------------------------------------------------- 3. known truth
def true_paths():
    """Persistent random walks (velocity an Ornstein-Uhlenbeck process, persistence 20 min) seen every 5 min for 3 h; the speed scale differs between tracks as a log-normal."""
    rng = np.random.default_rng(SEED); n, sub, dt, P = 37, 50, 5.0, 20.0; h = dt / sub; a = math.exp(-h / P); s = 0.3 * np.exp(0.7 * rng.standard_normal(N_TRUE)) / math.sqrt(2)
    v = s[:, None] * rng.standard_normal((N_TRUE, 2)); x = np.zeros((N_TRUE, 2)); out = [x.copy()]
    for _ in range(n - 1):
        for _ in range(sub):
            v = a * v + s[:, None] * math.sqrt(1 - a * a) * rng.standard_normal((N_TRUE, 2)); x = x + v * h
        out.append(x.copy())
    return np.stack(out, 1) + rng.uniform(0, 400, (N_TRUE, 1, 2))


def as_marks(X):
    n, k = X.shape[:2]
    return pd.DataFrame(dict(track=np.repeat(['T%03d' % i for i in range(n)], k), frame=np.tile(np.arange(1, k + 1), n), x=X[:, :, 0].ravel(), y=X[:, :, 1].ravel())).assign(t=lambda d: 5.0 * d['frame'])


JUDGED = ['n2.path_length', 'n2.net_displacement', 'n3.mean_speed', 'n2.straightness', 'n2.gyration_anisotropy', 'n5.msd.lag1', 'n5.turning_angle_distribution.mean_cosine', 'n2.radius_of_gyration', 'n5.persistence_time', 'n5.generalized_diffusion_coefficient']


def truth(level):
    sigma = ERRORS[level]; X = true_paths(); clean = core.compute(data_set(as_marks(X), 5.0), summaries=False)
    rng = np.random.default_rng([SEED, level]); Y = np.round((X + sigma * rng.standard_normal(X.shape)) / LATTICE) * LATTICE; seen = as_marks(Y)
    ds = data_set(seen, 5.0); ds['acq']['localization_error'] = sigma; res = core.compute(ds, summaries=False); par = noise.parameters(ds, res['metrology']); Q = noise.quality(ds, res, par)
    T = clean['track_metrics_long']; T = T[T['metric'].isin(JUDGED)].set_index(['track_id', 'metric'])['value']
    Q = Q[(Q['table'] == 'track_metrics_long') & Q['metric'].isin(JUDGED)][['entity', 'metric', 'value', 'floor_mean', 'distinguishable', 'stable', 'undrifted', 'recoverable']].rename(columns=dict(entity='track_id'))
    three = (Q['distinguishable'] == True) & (Q['stable'] == True) & (Q.pop('undrifted') == True)   # noqa: E712
    Q['without_path_condition'] = np.where(Q['recoverable'] == 'unknown', 'unknown', np.where(three, 'yes', 'no'))
    Q['without_drift_condition'] = np.where(Q['recoverable'] == 'unknown', 'unknown', np.where((Q.pop('distinguishable') == True) & (Q.pop('stable') == True), 'yes', 'no'))   # noqa: E712 (objects, some None)
    Q['truth'] = [T[(k, m)] for k, m in zip(Q['track_id'], Q['metric'])]; Q['marking_error_um'] = sigma
    return Q, seen


def judge(Q):
    sd = Q[Q['marking_error_um'] == 0].groupby('metric')['truth'].std(ddof=1); Q = Q.assign(error=(Q['value'] - Q['truth']).abs() / Q['metric'].map(sd)); out = []
    for (m, s), q in Q.groupby(['metric', 'marking_error_um']):
        r = dict(metric=m, marking_error_um=s, tracks=len(q), median_ratio_to_truth=float((q['value'] / q['truth']).median()))
        for f in ('yes', 'no'):
            e = q.loc[q['recoverable'] == f, 'error'].dropna(); r['n_' + f] = len(e); r['median_error_' + f] = e.median(); r['p90_error_' + f] = e.quantile(.9) if len(e) else np.nan
        for c in ('without_path_condition', 'without_drift_condition'):
            e = q.loc[q[c] == 'yes', 'error'].dropna(); r['n_yes_' + c] = len(e); r['median_error_yes_' + c] = e.median()
        out.append(dict(r, data_kind='in_silico'))
    return Q, pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(HERE, 'results')); ap.add_argument('--celltrackr', default=os.environ.get('CELLTRACKR_LIB', '')); ap.add_argument('--no-figures', action='store_true'); ap.add_argument('--jobs', type=int, default=4)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); tmp = tempfile.mkdtemp(prefix='nav_evidence_')
    save = lambda d, n: d.to_csv(os.path.join(a.out, n), index=False, float_format='%.10g', lineterminator='\n')
    try:
        prepare(tmp)
        with ProcessPoolExecutor(a.jobs) as pool:
            f1 = pool.submit(published, tmp); f2 = pool.submit(agreement, tmp, a.celltrackr); f3 = [pool.submit(truth, i) for i in reversed(range(len(ERRORS)))]
            A, V = f2.result(); C, S, G, D = f1.result(); Z = [f.result() for f in reversed(f3)]
        save(A, 'agreement.csv'); save(V, 'frame_intervals.csv'); save(C, 'published_directedness.csv'); save(S, 'group_means.csv'); save(G, 'contrasts.csv'); save(D, 'tracks_electric_field.csv')
        # celltrackR on the simulated tracks: the marking error reaches every program alike
        W = []
        for s, (q, seen) in zip(ERRORS, Z):
            B, _ = celltrackr(seen, a.celltrackr, tmp, 'sim'); ours = q[q['metric'] == 'n3.mean_speed'].set_index('track_id')
            W.append(dict(marking_error_um=s, tracks=len(B), median_true_speed=ours['truth'].median(), median_speed_here=ours['value'].median(), median_speed_celltrackr=B['speed'].median(), median_noise_floor=ours['floor_mean'].median(), data_kind='in_silico'))
        Q, J = judge(pd.concat([q for q, _ in Z], ignore_index=True)); save(Q, 'truth_tracks.csv'); save(J, 'truth_summary.csv'); save(pd.DataFrame(W), 'truth_speed.csv')
        if not a.no_figures and os.path.exists(os.path.join(HERE, 'figures.R')):
            subprocess.run(['Rscript', os.path.join(HERE, 'figures.R'), a.out, ROOT], check=True)
    finally:
        shutil.rmtree(tmp)
    print('written: ' + a.out)


if __name__ == '__main__':
    main()
