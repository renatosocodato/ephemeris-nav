#!/usr/bin/env python3
"""The warehouse: what goes in comes out unchanged, versions, reference distributions, and a collapse with a known answer."""
import json, os, shutil, subprocess, sys, tempfile
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import warehouse as W  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402
B = os.path.join(HERE, 'examples', 'demo_bundle'); fail = []


def check(name, ok, detail=''):
    print('  %-86s %s' % (name, 'ok' if ok else 'FAIL ' + str(detail)[:300]))
    if not ok:
        fail.append(name)


def rd(p):
    return pd.read_csv(p, **EXACT, low_memory=False)


def stops(f, *a, **k):
    try:
        f(*a, **k); return False
    except SystemExit:
        return True


def twin(tmp, name, length=1.0, time=1.0, units=('um', 'min'), bend=0.0):
    """The curves and summaries of the demonstration, one group, as the bundle of a data set whose lengths and times are so many times larger."""
    d = os.path.join(tmp, 'b_' + name); shutil.copytree(os.path.join(B, 'tables'), os.path.join(d, 'tables'), ignore=lambda p, n: [x for x in n if x in ('primitives', 'quality', 'models', 'synthetic', 'metrics', 'distributions') or x == 'observations.csv'])
    shutil.copy(os.path.join(B, 'manifest.json'), d); a = os.path.join(d, 'tables', 'ingest', 'acquisition.json'); A = json.load(open(a, encoding='utf-8')); A.update(dataset_id=name, length_unit=units[0], time_unit=units[1]); json.dump(A, open(a, 'w', encoding='utf-8', newline='\n'))
    f = os.path.join(d, 'tables', 'curves', 'curve_summaries.csv'); c = rd(f); c = c[c['group'] == 'Group A']; m = c['curve'] == 'n5.msd'; c.loc[m, 'mean'] *= length ** 2 * c.loc[m, 'lag_time'] ** bend; c['lag_time'] *= time; c.to_csv(f, index=False, lineterminator='\n')
    f = os.path.join(d, 'tables', 'summaries', 'summaries.csv'); s = rd(f); s = s[s['group'] == 'Group A']; k = s['metric'] == 'n3.mean_speed'; s.loc[k, 'mean'] *= length / time; k = s['metric'] == 'n5.persistence_time'; s.loc[k, 'mean'] *= time; s.to_csv(f, index=False, lineterminator='\n'); return d


def main():
    tmp = tempfile.mkdtemp(prefix='nav_wh_')
    try:
        print('warehouse'); st = os.path.join(tmp, 'store'); r, new = W.add(st, B); check('a bundle goes in as version 1', new and r['version'] == 1 and r['software'] != '')
        bad = []
        for t, f in W._tables(B):
            a, b = rd(f), W.query(st, t)
            if not len(a) and not len(b):
                continue
            b = b.drop(columns=['dataset', 'version']); same = list(a.columns) == list(b.columns) and len(a) == len(b)
            for c in a.columns if same else []:
                x, y = a[c], b[c]
                same &= bool((x.isna().to_numpy() == y.isna().to_numpy()).all()) and ((x.dropna().to_numpy(float) == y.dropna().to_numpy(float)).all() if x.dtype.kind in 'iuf' else (x.dropna().astype(str).to_numpy() == y.dropna().astype(str).to_numpy()).all())
            if not same:
                bad.append(t)
        check('every one of its %d tables comes out unchanged' % r['tables'], not bad, bad)
        check('the same tables again add nothing', not W.add(st, B)[1] and len(W.catalog(st)) == 1)
        x = os.path.join(tmp, 'same'); y = twin(tmp, 'one'); z = twin(tmp, 'two', 3.0, 2.0); shutil.copytree(z, x); f = os.path.join(x, 'tables', 'summaries', 'summaries.csv'); s = rd(f); s['mean'] *= 2; s.to_csv(f, index=False, lineterminator='\n')
        W.add(x_ := os.path.join(tmp, 'v'), z); n = W.add(x_, x)[0]['version']; a, b = W.query(x_, 'summaries/summaries'), W.query(x_, 'summaries/summaries', all_versions=True)
        check('a changed bundle is version 2; a query reads it, and both when asked', n == 2 and set(a['version']) == {2} and len(b) == 2 * len(a)); W.remove(x_, 'two', 2); check('removing a version brings the one before back', set(W.query(x_, 'summaries/summaries')['version']) == {1})
        c, q = W.collapse(st); check('one data set alone: the collapse is missing, with its reason', q['value'].isna().all() and set(q['na_reason']) == {'needs_additional_data'})
        s2 = os.path.join(tmp, 's2'); W.add(s2, y); W.add(s2, z); c, q = W.collapse(s2)
        check('lengths three times and times twice as large: a full collapse', len(q) == 2 and np.allclose(q['value'], 1, atol=1e-9) and (q['distance_before'] > 0.1).all(), q.to_string())
        R = W.reference(s2, 'two'); W.add(s2, twin(tmp, 'three', 1000.0, 60.0, ('nm', 's'))); c, q = W.collapse(s2, ['one', 'three'])
        check('the same movement in nm and s: no distance before or after', (q['distance_before'] < 1e-9).all() and (q['distance_after'] < 1e-9).all(), q.to_string())
        s3 = os.path.join(tmp, 's3'); W.add(s3, y); W.add(s3, twin(tmp, 'bent', 3.0, 7.0, bend=-0.5)); _, q3 = W.collapse(s3); check('a curve of another shape does not collapse', (q3['value'] < 0.95).all() and (q3['distance_after'] > 0.05).all(), q3.to_string())
        k = R[(R['metric'] == 'n3.mean_speed') & (R['epoch'] == 'baseline')].iloc[0]; other = W.query(s2, 'summaries/summaries', ['one']); v = other[(other['metric'] == 'n3.mean_speed') & (other['epoch'] == 'baseline')]['mean'].iloc[0]
        check('reference: a mean beside those of the others in the same unit and epoch', k['others'] == 1 and k['others_median'] == v and k['position'] == float(v < k['mean']) and k['mean'] == v * 1.5, k.to_dict())
        check('stopped: an unfinished bundle, a missing table, a missing data set, a directory that is no warehouse', stops(W.add, st, tmp) and stops(W.query, st, 'metrics/nothing') and stops(W.query, st, 'summaries/summaries', ['none']) and stops(W.add, B, y))
        p = subprocess.run([sys.executable, '-m', 'ephemeris_nav', 'warehouse', 'collapse', s2, '--out', os.path.join(tmp, 'c')], capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=os.path.join(HERE, 'python')), encoding='utf-8', errors='replace'); check('command line: tables and figure of the collapse', p.returncode == 0 and os.path.exists(os.path.join(tmp, 'c', 'collapse_quality.csv')) and (os.path.exists(os.path.join(tmp, 'c', 'collapse.pdf')) or '--no-figures' in sys.argv and 'no figure' in p.stdout), p.stdout[-300:] + p.stderr[-300:])
    finally:
        shutil.rmtree(tmp)
    print('warehouse: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail))); return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
