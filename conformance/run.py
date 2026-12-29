#!/usr/bin/env python3
"""Conformance: every implementation against the analytic expected values, and against each other.

Usage: python3 conformance/run.py [--only python|r|julia] [--no-demo] [--no-suites] [--jobs 4] [--also <data set>] [--sets a,b]     (exit code 1 on any disagreement)

Each language computes all its data sets in one start; the languages, the twin and the contract suites are independent and run
at the same time, at most --jobs processes together. The comparisons then read the tables they wrote.
"""
import glob, json, math, os, shutil, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import core, declared, ensemble, filaments, fits, noise, systems, landscape, mechanics, physical, pool, signalling, tissue
from ephemeris_nav.paths import TEXT
import awkward

LKEYS = {'landscape_fields': ['group', 'epoch', 'reference', 'bin'], 'landscape_potential': ['group', 'epoch', 'bin'],
         'landscape_tracks': ['track_id', 'epoch', 'metric'], 'response_radius': ['group', 'epoch'],
         'speed_length_tracks': ['track_id', 'epoch', 'metric'], 'rung3_evidence': ['group', 'epoch'],
         'signalling_tracks': ['track_id'], 'signalling_groups': ['group'], 'signalling_long': ['track_id', 'metric'],
         'pool_cells': ['unit_id', 'epoch'], 'pool_groups': ['group', 'epoch'],
         'tissue_cells': ['unit_id', 'epoch'], 'tissue_subjects': ['subject_id', 'epoch'], 'tissue_groups': ['group', 'epoch'],
         'filament_groups': ['group', 'epoch'], 'ensemble_metrics': ['group', 'epoch', 'reference', 'metric'],
         'ensemble_maps': ['metric', 'group', 'epoch', 'reference', 'bin1', 'bin2'], 'fingerprints': ['track_id', 'epoch'],
         'physical_tracks': ['track_id', 'epoch', 'reference', 'metric'], 'physical_groups': ['group', 'epoch', 'reference', 'metric'],
         'declared_tracks': ['track_id', 'epoch', 'reference'], 'declared_units': ['unit_id', 'epoch'], 'declared_groups': ['group', 'epoch', 'reference', 'metric'],
         'equivalence': ['contrast', 'epoch', 'reference', 'metric', 'unit_of_inference', 'scale'],
         'fit_groups': ['group', 'epoch', 'reference', 'metric'], 'fit_curves': ['metric', 'group', 'epoch', 'coordinate', 'lag'], 'fit_tracks': ['track_id', 'epoch', 'reference', 'metric'],
         'fit_steps': ['track_id', 'epoch', 'frame', 'quantity'],
         'system_groups': ['group', 'epoch', 'reference', 'metric'], 'system_curves': ['metric', 'group', 'epoch', 'lag'], 'system_units': ['subject_id', 'unit_id', 'epoch', 'metric'],
         'system_holes': ['subject_id', 'unit_id', 'epoch', 'rank']}

EKEYS = {'steps': ['track_id', 'epoch', 'frame0'], 'steps_reference': ['track_id', 'epoch', 'reference', 'frame0'], 'metrology': ['quantity', 'reference']}

TOL = 1e-9
REPS = 3        # replicates of the noise pass in this comparison; a bundle draws 20
fail = []


def run_python(ds_path, out):
    ds = core.read_dataset(ds_path); res = core.compute(ds)
    L = landscape.run(ds, res)
    res = dict(res, **{'landscape_fields': L.get('fields', pd.DataFrame()), 'landscape_potential': L.get('potential', pd.DataFrame()),
                       'landscape_tracks': L.get('tether', pd.DataFrame()), 'response_radius': L.get('response_radius', pd.DataFrame())})
    MX = mechanics.run(ds, res) or {}
    res = dict(res, speed_length_tracks=MX.get('speed_length', pd.DataFrame()), rung3_evidence=MX.get('evidence', pd.DataFrame()))
    SG = signalling.run(ds, res) or {}
    res = dict(res, signalling_tracks=SG.get('tracks', pd.DataFrame()), signalling_groups=SG.get('groups', pd.DataFrame()), signalling_long=SG.get('long', pd.DataFrame()))
    PL = pool.run(ds, res) or {}
    res = dict(res, pool_cells=PL.get('cells', pd.DataFrame()), pool_groups=PL.get('groups', pd.DataFrame()))
    TS = tissue.run(ds, res) or {}
    res = dict(res, tissue_cells=TS.get('cells', pd.DataFrame()), tissue_subjects=TS.get('subjects', pd.DataFrame()), tissue_groups=TS.get('groups', pd.DataFrame()))
    FL = filaments.run(ds, res, filaments.load(os.path.join(HERE, 'reference', 'recovery', 'rung7_emulator.json')), 0.0) or {}
    res = dict(res, filament_groups=FL.get('groups', pd.DataFrame()))
    EN = ensemble.run(ds, res) or {}
    res = dict(res, ensemble_metrics=EN.get('metrics', pd.DataFrame()), ensemble_maps=EN.get('maps', pd.DataFrame()), fingerprints=EN.get('fingerprints', pd.DataFrame()))
    PH = physical.run(ds, res) or {}
    res = dict(res, physical_tracks=PH.get('tracks', pd.DataFrame()), physical_groups=PH.get('groups', pd.DataFrame()))
    DE = declared.run(ds, res)
    res = dict(res, declared_tracks=DE['tracks'], declared_units=DE['units'], declared_groups=DE['groups'], equivalence=DE['equivalence'])
    FI = fits.run(ds, res)
    SY = systems.run(ds, res)
    res = dict(res, **{'system_' + k: SY.get(k, pd.DataFrame()) for k in ('groups', 'curves', 'units', 'holes')})
    res = dict(res, **{'fit_' + k: FI.get(k, pd.DataFrame()) for k in ('groups', 'curves', 'tracks', 'steps')})
    par = dict(noise.parameters(ds, res['metrology']), replicates=REPS); N = noise.quality(ds, res, par); noise.attach(res, N); res['noise'] = N
    for k, v in res.items():
        v.to_csv(os.path.join(out, k + '.csv'), index=False, float_format='%.17g', lineterminator='\n')


JL = ['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav')]
ENGINE = {'python': [sys.executable, os.path.abspath(__file__), '--engine'], 'r': ['Rscript', os.path.join(HERE, 'r', 'run_navigator.R'), '--noise', str(REPS)],
          'julia': JL + [os.path.join(HERE, 'julia', 'run_navigator.jl'), '--noise', str(REPS)]}
TWIN = {'python': [sys.executable, os.path.abspath(__file__), '--twin'], 'r': ['Rscript', os.path.join(HERE, 'r', 'run_twin.R')],
        'julia': JL + [os.path.join(HERE, 'julia', 'run_twin.jl')]}


def python_worker(args, twin):
    """The Python side of the batch commands: pairs (dataset, output), or triples with the twin's parameters."""
    step = 3 if twin else 2; bad = 0
    for i in range(0, len(args), step):
        try:
            if twin:
                from ephemeris_nav import twin as tw
                tw.write(tw.observe(core.read_dataset(args[i]), json.load(open(args[i + 2], encoding='utf-8'))), args[i + 1])
            else:
                run_python(args[i], args[i + 1])
        except Exception as ex:
            bad += 1; open(os.path.join(args[i + 1], 'error.txt'), 'w', encoding='utf-8', newline='\n').write('%s: %s' % (type(ex).__name__, ex))
    return 1 if bad else 0


def command(cmd):
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1', PYTHONUNBUFFERED='1'); t = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, encoding='utf-8', errors='replace')
    return r, time.time() - t


def outcome(out, r):
    """None when the run of one data set left its tables, else the reason."""
    p = os.path.join(out, 'error.txt')
    if os.path.exists(p):
        return open(p, encoding='utf-8').read()[-800:]
    return None if os.listdir(out) and any(f.endswith('.csv') for f in os.listdir(out)) else (r.stderr[-800:] or 'no output')


def same(a, b):
    if a is None or (isinstance(a, float) and math.isnan(a)):
        return b is None or (isinstance(b, float) and math.isnan(b))
    if b is None or (isinstance(b, float) and math.isnan(b)):
        return False
    return abs(float(a) - float(b)) <= TOL * max(1.0, abs(float(b)))


def load(out, name):
    p = os.path.join(out, name + '.csv')
    return pd.read_csv(p, keep_default_na=False, na_values=['', 'NA', 'NaN', 'nan'], dtype=TEXT) if os.path.exists(p) and os.path.getsize(p) > 2 else pd.DataFrame()


def twin_cases():
    cases = [(c, json.load(open(os.path.join(HERE, 'fixtures', 'twin', c, 'params.json'), encoding='utf-8'))) for c in sorted(os.listdir(os.path.join(HERE, 'fixtures', 'twin')))]
    if os.path.exists(os.path.join(HERE, 'examples', 'demo_dataset')) and '--no-demo' not in sys.argv:
        cases.append(('demo', dict(dataset='examples/demo_dataset', params=dict(frame_step=2, sigma=0.2, sigma_reference=0.1, quantum=0.142, p_gap=0.05, seed=777, replicate=3))))
    return cases


def twin_conformance(cases, dirs, runs):
    """The twin against its fixtures, and the three languages against each other on the demonstration data."""
    n_exp = n_cross = 0
    for case, P in cases:
        outs = {}
        for name in dirs:
            why = outcome(dirs[name][case], runs[name])
            if why:
                fail.append('twin %s failed on %s: %s' % (name, case, why))
            else:
                outs[name] = dirs[name][case]
        tabs = {n: pd.read_csv(os.path.join(o, 'observations.csv'), dtype={'track_id': str}).sort_values(['track_id', 'frame']).reset_index(drop=True) for n, o in outs.items()}
        acqs = {n: json.load(open(os.path.join(o, 'acquisition.json'), encoding='utf-8')) for n, o in outs.items()}
        evs = {n: (list(pd.read_csv(os.path.join(o, 'events.csv'))['frame']) if os.path.exists(os.path.join(o, 'events.csv')) else []) for n, o in outs.items()}
        ep = os.path.join(HERE, 'fixtures', 'twin', case, 'expected.json')
        if os.path.exists(ep):
            E = json.load(open(ep, encoding='utf-8')); exp = {(m['track_id'], m['frame']): tuple(m[c] for c in 'xyz' if c in m) for m in E['marks']}
            for n, t in tabs.items():
                got = {(r.track_id, int(r.frame)): tuple(getattr(r, c) for c in 'xyz' if c in t) for r in t.itertuples()}
                n_exp += len(exp) + 2
                if set(got) != set(exp):
                    fail.append('twin %s %s: marks differ %s' % (n, case, sorted(set(got) ^ set(exp))[:4]))
                for k_, v in exp.items():
                    if k_ in got and not (len(got[k_]) == len(v) and all(same(a, b) for a, b in zip(got[k_], v))):
                        fail.append('twin %s %s %s: %s against %s' % (n, case, k_, got[k_], v))
                if not same(acqs[n]['frame_interval'], E['frame_interval']):
                    fail.append('twin %s %s: frame interval' % (n, case))
                if [int(f) for f in evs[n]] != E['events']:
                    fail.append('twin %s %s: events %s against %s' % (n, case, evs[n], E['events']))
        names = list(tabs)
        for n in names[1:]:
            a_, b_ = tabs[names[0]], tabs[n]
            if len(a_) != len(b_) or list(a_['track_id']) != list(b_['track_id']) or list(a_['frame']) != list(b_['frame']):
                fail.append('twin %s vs %s, %s: different marks' % (names[0], n, case)); continue
            if ('z' in a_) != ('z' in b_):
                fail.append('twin %s vs %s, %s: z in one only' % (names[0], n, case)); continue
            for c_ in [c for c in 'xyz' if c in a_]:
                for i_, (u_, v_) in enumerate(zip(a_[c_], b_[c_])):
                    n_cross += 1
                    if not same(u_, v_):
                        fail.append('twin %s vs %s, %s row %d %s: %r against %r' % (names[0], n, case, i_, c_, u_, v_)); break
    return n_exp, n_cross


def main():
    impls = ['python']
    if shutil.which('Rscript') and os.path.exists(os.path.join(HERE, 'r', 'run_navigator.R')):
        impls.append('r')
    if shutil.which('julia') and os.path.exists(os.path.join(HERE, 'julia', 'run_navigator.jl')):
        impls.append('julia')
    if '--only' in sys.argv:
        only = sys.argv[sys.argv.index('--only') + 1]; impls = [k for k in impls if k == only]
    sets = [os.path.join(HERE, 'fixtures', 'analytic', d) for d in sorted(os.listdir(os.path.join(HERE, 'fixtures', 'analytic')))]
    demo = os.path.join(HERE, 'examples', 'demo_dataset')
    if os.path.exists(demo) and '--no-demo' not in sys.argv:
        sets.append(demo)
        # declared contrasts: three groups, one contrast declared against the group order (its sign must follow the declaration)
        decl = os.path.join(tempfile.mkdtemp(prefix='nav_decl_'), 'demo_declared'); shutil.copytree(demo, decl)
        S_ = pd.read_csv(os.path.join(decl, 'subjects.csv')); S_['group'] = ['Group A', 'Group A', 'Group B', 'Group B', 'Group C', 'Group C'][:len(S_)]
        S_.to_csv(os.path.join(decl, 'subjects.csv'), index=False, lineterminator='\n')
        A_ = json.load(open(os.path.join(decl, 'acquisition.json'), encoding='utf-8')); A_['contrasts'] = [dict(first='Group C', second='Group A')]
        json.dump(A_, open(os.path.join(decl, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1); sets.append(decl)
    if os.path.exists(demo):                                                  # correct but awkward: names 001, accents, a byte-order mark, rows out of order
        aw = tempfile.mkdtemp(prefix='nav_awk_'); sets += [awkward.make(k, os.path.join(aw, k)) for k in (('awkward', 'short', 'space', 'space_told') if '--no-demo' not in sys.argv else ('short', 'space'))]
    if '--also' in sys.argv:                                                  # one more data set, of the reader's own
        sets.append(os.path.abspath(sys.argv[sys.argv.index('--also') + 1]))
    quick = sys.argv[sys.argv.index('--sets') + 1].split(',') if '--sets' in sys.argv else None                 # some data sets only, engines only: a first look, not a pass
    sets = [s for s in sets if quick is None or os.path.basename(s) in quick]
    jobs = int(sys.argv[sys.argv.index('--jobs') + 1]) if '--jobs' in sys.argv else 4
    work = tempfile.mkdtemp(prefix='nav_conf_'); cases = [] if quick else twin_cases(); cmds = {}; dirs = {}; tdirs = {}
    for name in impls:
        dirs[name] = [os.path.join(work, name, '%02d' % i) for i in range(len(sets))]; tdirs[name] = {c: os.path.join(work, 'twin_' + name, c) for c, _ in cases}
        for d in dirs[name] + list(tdirs[name].values()):
            os.makedirs(d)
        ta = []
        for c, P in cases:
            pj = os.path.join(work, 'twin_%s_%s.json' % (name, c)); json.dump(P['params'], open(pj, 'w', encoding='utf-8', newline='\n')); ta += [os.path.join(HERE, P['dataset']), tdirs[name][c], pj]
        parts = 3 if name == 'r' else 1                                       # R is the slowest: its data sets in three processes
        for k in range(parts):
            mine = [x for d, o in list(zip(sets, dirs[name]))[::-1][k::parts] for x in (d, o)]; cmds['engine %s%s' % (name, k or '')] = ENGINE[name] + mine if mine else [sys.executable, '-c', '']
        cmds['twin ' + name] = TWIN[name] + ta if ta else [sys.executable, '-c', '']
    suites = [('input contract', 'input_contract.py'), ('ordinary mistakes', 'mistakes_contract.py'), ('positions in space', 'space_contract.py'), ('ImageJ readers', 'imagej_contract.py'), ('faults stopped by the engines', 'faults_contract.py')]
    if os.path.exists(os.path.join(HERE, 'examples', 'demo_bundle', 'tables')):
        suites += [('invariants', 'invariants_contract.py'), ('warehouse', 'warehouse_contract.py'), ('literature', 'literature_contract.py'), *([] if os.name == 'nt' else [('tutorials', 'tutorials_contract.py')]), ('package', 'package_contract.py')]
    if 'r' in impls:
        suites.append(('parquet in R', 'parquet_contract.py'))
    if shutil.which('Rscript') and '--no-demo' not in sys.argv:
        suites.append(('figures of awkward data', 'figures_contract.py'))
    suites = [(lab, os.path.join(HERE, 'conformance', f)) for lab, f in suites] + [(os.path.basename(f)[:-3], f) for f in sorted(glob.glob(os.path.join(HERE, 'internal', '*_contract.py')))]
    for lab, f in ([] if quick or '--no-suites' in sys.argv else suites):
        cmds[lab] = [sys.executable, f]
    first = sorted(cmds, key=lambda k: ('julia' not in k, 'invariants' not in k, 'engine' not in k))      # the longest first
    with ThreadPoolExecutor(jobs) as pool_:
        done = dict(zip(first, pool_.map(lambda k: command(cmds[k]), first)))
    print('times: ' + ', '.join('%s %.0f s' % (k, v[1]) for k, v in done.items()))
    t_exp, t_cross = twin_conformance(cases, tdirs, {n: done['twin ' + n][0] for n in impls})
    n_expected = n_cross = 0
    for i_, ds in enumerate(sets):
        outs = {}
        for name in impls:
            why = outcome(dirs[name][i_], done['engine %s%s' % (name, ((len(sets) - 1 - i_) % 3 or '') if name == 'r' else '')][0])
            if why:
                fail.append('%s failed on %s: %s' % (name, os.path.basename(ds), why))
            else:
                outs[name] = dirs[name][i_]
        if os.path.basename(ds) == 'demo_declared':
            for name, out in outs.items():
                got = sorted(set(load(out, 'contrasts').get('contrast', pd.Series(dtype=str))))
                if got != ['Group A minus Group C']:
                    fail.append('%s: declared contrasts give %s' % (name, got))
            print('  declared contrasts: only the declared one, signed as declared, in %d implementation(s)' % len(outs))
        exp_path = os.path.join(ds, 'expected.json')
        if os.path.exists(exp_path):
            for name, out in outs.items():
                m = load(out, 'track_metrics_long')
                m['reference'] = m['reference'].fillna('')
                idx = {(r.track_id, r.epoch, r.reference, r.metric): r.value for r in m.itertuples()}
                um = load(out, 'unit_metrics_long')
                if len(um):
                    um['reference'] = um['reference'].fillna('')
                    idx.update({('unit:' + str(r.unit_id), r.epoch, r.reference, r.metric): r.value for r in um.itertuples()})
                fm = load(out, 'field_metrics_long')
                if len(fm):
                    fm['reference'] = fm['reference'].fillna('')
                    idx.update({('subject:' + str(r.subject_id), r.epoch, r.reference, r.metric): r.value for r in fm.itertuples()})
                cv = load(out, 'curves')
                if len(cv):
                    idx.update({('curve:' + str(r.track_id), r.epoch, r.curve, int(r.lag)): r.value for r in cv.itertuples()})
                dd_ = load(out, 'distributions')
                if len(dd_):
                    dd_['reference'] = dd_['reference'].fillna('')
                    idx.update({('dist:' + str(r.subject_id), r.epoch, r.reference, r.distribution, int(r.bin)): float(r.count) for r in dd_.itertuples()})
                st_ = load(out, 'selftest')
                if len(st_):
                    idx.update({('selftest', r.quantity): r.value for r in st_.itertuples()})
                for tab, kc in (('contrasts', 'contrast'), ('summaries', 'group')):
                    t_ = load(out, tab)
                    if len(t_):
                        t_['reference'] = t_['reference'].fillna('')
                        for r in t_.to_dict('records'):
                            for c_, v_ in r.items():
                                if isinstance(v_, (int, float)):
                                    idx[(tab, r[kc], r['epoch'], r['reference'], r['metric'], c_)] = float(v_)
                for tab, kc in list(LKEYS.items()) + list(EKEYS.items()):
                    t_ = load(out, tab)
                    if len(t_):
                        for c in {'reference', 'coordinate'} & set(t_.columns):
                            t_[c] = t_[c].fillna('')
                        for r in t_.to_dict('records'):
                            for c_, v_ in r.items():
                                if isinstance(v_, (int, float)):
                                    idx[(tab,) + tuple(str(r[c]) for c in kc) + (c_,)] = float(v_)
                for e in json.load(open(exp_path, encoding='utf-8')):
                    if 'landscape' in e:
                        k = (e['landscape'],) + tuple(str(e['key'][c]) for c in EKEYS.get(e['landscape']) or LKEYS[e['landscape']]) + (e['column'],)
                    elif 'column' in e:
                        k = (('contrasts', e['contrast']) if 'contrast' in e else ('summaries', e['group'])) + (e['epoch'], e['reference'], e['metric'], e['column'])
                    elif 'selftest' in e:
                        k = ('selftest', e['selftest'])
                    elif 'distribution' in e:
                        k = ('dist:' + e['subject_id'], e['epoch'], e['reference'], e['distribution'], e['bin'])
                    elif 'curve' in e:
                        k = ('curve:' + e['track_id'], e['epoch'], e['curve'], e['lag'])
                    elif 'subject_id' in e:
                        k = ('subject:' + e['subject_id'], e['epoch'], e['reference'], e['metric'])
                    else:
                        k = (('unit:' + e['unit_id']) if 'unit_id' in e else e['track_id'], e['epoch'], e['reference'], e['metric'])
                    n_expected += 1
                    if k not in idx:
                        fail.append('%s %s: %s missing' % (name, os.path.basename(ds), k))
                    elif not same(idx[k], e['value']):
                        fail.append('%s %s: %s = %r, expected %r' % (name, os.path.basename(ds), k, idx[k], e['value']))
        names = list(outs)
        for other in names[1:]:
            for table, keys in [('steps', ['track_id', 'epoch', 'frame0']), ('steps_reference', ['track_id', 'epoch', 'reference', 'frame0']),
                                ('track_metrics_long', ['track_id', 'epoch', 'reference', 'metric']),
                                ('unit_metrics_long', ['unit_id', 'epoch', 'reference', 'metric']), ('metrology', ['quantity', 'reference']),
                                ('field_metrics_long', ['subject_id', 'epoch', 'reference', 'metric']), ('curves', ['track_id', 'epoch', 'curve', 'lag']),
                                ('distributions', ['subject_id', 'epoch', 'reference', 'distribution', 'bin']), ('selftest', ['quantity']),
                                ('summaries', ['unit_of_inference', 'group', 'epoch', 'reference', 'metric']), ('contrasts', ['unit_of_inference', 'contrast', 'epoch', 'reference', 'metric']), ('noise', ['table', 'entity', 'epoch', 'reference', 'metric'])] + list(LKEYS.items()):
                a, b = load(outs[names[0]], table), load(outs[other], table)
                if len(a) != len(b):
                    fail.append('%s vs %s, %s, %s: %d rows against %d' % (names[0], other, os.path.basename(ds), table, len(a), len(b))); continue
                if not len(a):
                    continue
                for df in (a, b):
                    for kcol in keys:
                        df[kcol] = df[kcol].fillna('').astype(str)
                a = a.sort_values(keys).reset_index(drop=True); b = b.sort_values(keys).reset_index(drop=True)
                for col in a.columns:
                    if col not in b.columns:
                        fail.append('%s lacks column %s in %s' % (other, col, table)); continue
                    for i, (va, vb) in enumerate(zip(a[col], b[col])):
                        n_cross += 1
                        num = isinstance(va, (int, float)) and isinstance(vb, (int, float))
                        okv = same(va, vb) if num else (str(va) == str(vb) or (pd.isna(va) and pd.isna(vb)))
                        if not okv:
                            fail.append('%s vs %s, %s, %s row %d col %s: %r against %r' % (names[0], other, os.path.basename(ds), table, i, col, va, vb))
                            break
    print('implementations: %s' % ', '.join(impls))
    print('data sets: %d; expected values checked: %d; cross-language cells compared: %d' % (len(sets), n_expected, n_cross))
    print('instrument twin: expected values checked: %d; cross-language marks compared: %d' % (t_exp, t_cross))
    for lab, f in ([] if quick or '--no-suites' in sys.argv else suites):    # input contract (N0), the eight invariants, Parquet in R
        r = done[lab][0]; sys.stdout.write(r.stdout)
        if r.returncode:
            fail.append('%s: %s' % (lab, '; '.join(l.strip() for l in r.stdout.splitlines() if 'FAIL' in l) or r.stderr[-800:]))
    shutil.rmtree(work, ignore_errors=True)
    if fail:
        print('%d FAILURES' % len(fail))
        for f in fail[:40]:
            print(' -', f)
        sys.exit(1)
    print('conformance passed at tolerance %g' % TOL + (' on %s only (a first look, not a pass)' % ', '.join(quick) if quick else ''))


if __name__ == '__main__':
    if '--engine' in sys.argv or '--twin' in sys.argv:
        sys.exit(python_worker(sys.argv[2:], sys.argv[1] == '--twin'))
    if '--help' in sys.argv or '-h' in sys.argv:
        print(__doc__); sys.exit(0)
    known = {'--only': 1, '--also': 1, '--sets': 1, '--jobs': 1, '--no-demo': 0, '--no-suites': 0}; rest = sys.argv[1:]
    while rest:
        if rest[0] not in known or len(rest) <= known[rest[0]]:
            sys.exit('unknown or incomplete option: %s\n\n%s' % (rest[0], __doc__))
        rest = rest[1 + known[rest[0]]:]
    main()
