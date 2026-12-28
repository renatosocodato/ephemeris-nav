#!/usr/bin/env python3
"""The eight cross-level invariants: each check can be violated, each model-dependent check stops when its model is absent, the
constants of the fitted models agree with the models, and Python, R and Julia give the same rows.

A copy of the demonstration bundle is changed one table at a time so that one check must flip; the three implementations then run
on the unchanged bundle and on a copy that carries every change at once.

Usage: python3 conformance/invariants_contract.py [--bundle examples/demo_bundle] [--only python]
"""
import json, math, os, shutil, subprocess, sys, tempfile
import numpy as np
import pandas as pd
import yaml
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import bundle, filaments, invariants, sbi  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402

fail = []
TOL = 1e-9
KEY = ['invariant', 'check', 'group', 'epoch', 'reference']


def check(name, ok, detail=''):
    print('  %-74s %s%s' % (name, 'ok' if ok else 'FAIL', ('  ' + detail) if (detail and not ok) else ''))
    if not ok:
        fail.append(name)


def copy_bundle(src, dst):
    """Only the tables the invariants read are copied."""
    for sub in ('ingest', 'primitives', 'models'):
        shutil.copytree(os.path.join(src, 'tables', sub), os.path.join(dst, 'tables', sub), ignore=shutil.ignore_patterns('*.parquet'))
    return dst


def rd(b, sub, name):
    return pd.read_csv(os.path.join(b, 'tables', sub, name + '.csv'), keep_default_na=False, na_values=['', 'NA', 'NaN', 'nan'],
                       dtype={'unit_id': str, 'subject_id': str, 'track_id': str}, **EXACT)


def wr(D, b, sub, name):
    D.to_csv(os.path.join(b, 'tables', sub, name + '.csv'), index=False, float_format='%.17g', lineterminator='\n')


def st(R, inv, chk=None, **kw):
    z = R[(R['invariant'] == inv) & ((R['check'] == chk) if chk else True)]
    for k, v in kw.items():
        z = z[z[k] == v]
    return set(z['status'])


# the changes, each meant to flip one check
def ch_geometry(b):
    S = rd(b, 'primitives', 'steps_reference'); i = S.index[(S['epoch'] == 'baseline') & (S['reference'] == 'soma')][0]
    S.loc[i, 'range1'] = S.loc[i, 'range1'] + 5.0; wr(S, b, 'primitives', 'steps_reference')


def ch_pool(b):
    P = rd(b, 'models', 'sbi_posteriors'); k = (P['rung'] == 5) & (P['parameter'] == 'pool'); P.loc[k, 'ci90_high'] = 1e-3; wr(P, b, 'models', 'sbi_posteriors')


def ch_load(b):
    F = rd(b, 'models', 'filament_groups'); F['load_force'] = 1e4; wr(F, b, 'models', 'filament_groups')


def ch_energy(b):
    p = os.path.join(b, 'tables', 'ingest', 'acquisition.json'); A = json.load(open(p, encoding='utf-8')); A['physics'] = dict(atp_free_energy_kT=1e-12)
    json.dump(A, open(p, 'w', encoding='utf-8', newline='\n'), indent=1)


def ch_activity(b):
    S = rd(b, 'primitives', 'steps_reference'); k = (S['epoch'] == 'baseline') & (S['reference'] == 'soma')
    d = S.loc[k, 'range1'] - S.loc[k, 'range0']; S.loc[k, 'range1'] = S.loc[k, 'range0'] + np.where(d > 0, d * 4.0, d * 0.25)
    wr(S, b, 'primitives', 'steps_reference')


def ch_control(b):
    P = rd(b, 'models', 'sbi_predictive'); k = (P['rung'] == 4) & (P['summary'] == 'm.onset_median|post')
    P.loc[k, 'observed'] = P.loc[k, 'predictive_high'] + 10 * (P.loc[k, 'predictive_high'] - P.loc[k, 'predictive_low']) + 1.0
    wr(P, b, 'models', 'sbi_predictive')


def ch_sensing(b):
    P = rd(b, 'models', 'physical_groups'); k = P['metric'] == 'n11.sensing_limit_ratio'; P.loc[k, 'value'] = 0.5; wr(P, b, 'models', 'physical_groups')


def ch_absent(b):
    for f in ('filament_groups', 'sbi_predictive', 'landscape_tracks'):
        os.remove(os.path.join(b, 'tables', 'models', f + '.csv'))


def other(name, b, out):
    if name == 'r':
        r = subprocess.run(['Rscript', os.path.join(HERE, 'r', 'run_invariants.R'), b, out], capture_output=True, text=True, encoding='utf-8', errors='replace')
    else:
        r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_invariants.jl'), b, out],
                           capture_output=True, text=True, encoding='utf-8', errors='replace')
    if r.returncode:
        raise RuntimeError(r.stderr[-800:])
    return pd.read_csv(out, keep_default_na=False, na_values=['', 'NA', 'NaN', 'nan'], dtype={'unit': str, 'reason': str, 'status': str})


def agree(a, b):
    m = a.merge(b, on=KEY, how='outer', suffixes=('_a', '_b'), indicator=True)
    bad = [] if (m['_merge'] == 'both').all() else ['rows differ: %d' % int((m['_merge'] != 'both').sum())]
    for c in ('lhs', 'rhs', 'margin'):
        x, y = m[c + '_a'].astype(float), m[c + '_b'].astype(float)
        ok = (x == y) | (x.isna() & y.isna()) | ((x - y).abs() <= TOL * np.maximum(1.0, y.abs()))
        if not ok.all():
            bad.append('%s at %s' % (c, m.loc[~ok, KEY].head(2).to_dict('records')))
    for c in ('status', 'reason', 'unit'):
        if not (m[c + '_a'].fillna('') == m[c + '_b'].fillna('')).all():
            bad.append(c)
    return bad


def main():
    src = sys.argv[sys.argv.index('--bundle') + 1] if '--bundle' in sys.argv else os.path.join(HERE, 'examples', 'demo_bundle')
    impls = ['python']
    if '--only' not in sys.argv:
        impls += [n for n, exe in (('r', 'Rscript'), ('julia', 'julia')) if shutil.which(exe)]
    print('invariants: the eight cross-level checks')
    tmp = tempfile.mkdtemp(prefix='nav_inv_')
    try:
        base = copy_bundle(src, os.path.join(tmp, 'base')); R0 = invariants.run(base)
        check('every invariant has rows (%d rows)' % len(R0), set(R0['invariant']) == set(invariants.ORDER))
        P = yaml.safe_load(open(os.path.join(HERE, 'spec', 'physics.yaml'), encoding='utf-8'))['model_constants']
        check('model constants agree with the models (rung 7 rates, rung 5 rho and r_base)',
              P['rung7']['kon_per_min'] == filaments.FIXED['kon'] and P['rung7']['koff_per_min'] == filaments.FIXED['koff']
              and P['rung5']['rho'] == sbi.RUNGS[5]['base']['rho'] and P['rung5']['r_base_um'] == sbi.RUNGS[5]['base']['r_base'])
        check('the baseline geometry holds to the numerical zero', st(R0, 'geometry_consistency') == {'holds'}, str(st(R0, 'geometry_consistency')))
        check('the sensing limit is not computable until the cue is declared, and says so', st(R0, 'sensing_within_physics') == {'not_computable'}
              and R0.loc[R0['invariant'] == 'sensing_within_physics', 'reason'].str.contains('are not declared').all())
        check('post-epoch uncertainty bounds are outside validity, never a verdict',
              st(R0, 'energy_covers_dissipation', epoch='post') <= {'outside_validity', 'not_computable'})
        cases = [('a moved range breaks the reverse triangle', ch_geometry, 'geometry_consistency', 'reverse_triangle', dict(epoch='baseline', reference='soma'), 'violated'),
                 ('a pool smaller than the committed polymer is a violation', ch_pool, 'polymer_conservation', 'shared_pool', {}, 'violated'),
                 ('a load above the stall force of N filaments is a violation', ch_load, 'load_within_mechanics', 'stall', {}, 'violated'),
                 ('a negligible ATP free energy cannot cover the dissipation', ch_energy, 'energy_covers_dissipation', 'tur_bound', dict(epoch='baseline'), 'violated'),
                 ('the same override leaves no cost for the information carried', ch_energy, 'information_within_cost', 'heading_target', dict(epoch='baseline'), 'violated'),
                 ('skewed range increments contradict a reversible tether', ch_activity, 'activity_consistency', 'time_reversal', dict(epoch='baseline', reference='soma'), 'violated'),
                 ('an onset far outside its predictive interval is a violation', ch_control, 'control_matches_response', 'm.onset_median', {}, 'violated'),
                 ('an angular error below the physical limit is a violation', ch_sensing, 'sensing_within_physics', 'sensing_limit', {}, 'violated'),
                 ('absent model tables make their checks not computable', ch_absent, 'load_within_mechanics', None, {}, 'not_computable')]
        allc = copy_bundle(src, os.path.join(tmp, 'all'))
        for i, (name, fn, inv, chk, kw, want) in enumerate(cases):
            b = copy_bundle(src, os.path.join(tmp, 'c%d' % i)); fn(b); R = invariants.run(b); got = st(R, inv, chk, **kw)
            check(name, want in got and (want != 'not_computable' or got == {want}), 'got %s' % sorted(got))
            if fn is not ch_absent and fn is not ch_energy:
                fn(allc)
        R = invariants.run(os.path.join(tmp, 'c3'))
        check('an override is named in the reason of every check', R['reason'].str.contains('constants overridden by the data set: atp_free_energy_kT').all())
        Rall = invariants.run(allc)
        # tips without any reference point: the checks that need a range have no rows, in every language
        free = os.path.join(tmp, 'free'); shutil.copytree(os.path.join(HERE, 'fixtures', 'analytic', 'alone'), free); p = os.path.join(free, 'acquisition.json'); A = json.load(open(p, encoding='utf-8'))
        json.dump(dict(A, frame_interval_source='set by hand', generator='tools/make_fixtures.py', seed=0), open(p, 'w', encoding='utf-8')); fb = os.path.join(tmp, 'free_bundle')
        bundle.build(free, fb, with_twin=False); Rf = invariants.run(fb)
        check('tips without a reference: nothing is violated and nothing stops (%d rows)' % len(Rf), len(Rf) > 0 and 'violated' not in set(Rf['status']))
        for name in impls[1:]:
            for lab, b, ref in (('demonstration', base, R0), ('every change at once', allc, Rall), ('tips without a reference', fb, Rf)):
                try:
                    bad = agree(ref, other(name, b, os.path.join(tmp, '%s_%s.csv' % (name, lab[:4]))))
                except Exception as e:
                    bad = [str(e)]
                check('%s gives the same rows as Python (%s, %d rows)' % (name, lab, len(ref)), not bad, '; '.join(bad))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('invariants: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail)))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
