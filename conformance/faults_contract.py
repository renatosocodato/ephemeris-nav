#!/usr/bin/env python3
"""A data set that would give a wrong number is stopped by the engine of every language, with the same message.

Usage: python3 conformance/faults_contract.py [--only python]
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import core  # noqa: E402

BASE = os.path.join(HERE, 'fixtures', 'analytic', 'event')


def cell(table, column, value, row=0):
    def f(T, A):
        T[table].loc[T[table].index[row], column] = value
    return f


def meta(**kw):
    def f(T, A):
        A.update(kw)
    return f


def drop(table, column):
    def f(T, A):
        T[table].drop(columns=column, inplace=True)
    return f


def again(table):
    def f(T, A):
        T[table] = pd.concat([T[table], T[table].iloc[:1]])
    return f


def without(key):
    def f(T, A):
        del A[key]
    return f


def empty(T, A):
    T['observations'] = T['observations'].iloc[:0]


CASES = {'no_interval': (without('frame_interval'), 'acquisition.json lacks frame_interval: nothing is guessed'),
         'interval_as_text': (meta(frame_interval='1.0'), 'acquisition.json: frame_interval must be a positive number'),
         'interval_zero': (meta(frame_interval=0), 'acquisition.json: frame_interval must be a positive number'),
         'seconds': (meta(time_unit='s'), 'acquisition.json: time_unit must be min'),
         'pixels': (meta(length_unit='px'), 'acquisition.json: length_unit must be um'),
         'no_unit_column': (drop('observations', 'unit_id'), 'observations.csv lacks the column unit_id'),
         'no_scope_column': (drop('tracks', 'scope'), 'tracks.csv lacks the column scope'),
         'no_rows': (empty, 'observations.csv has no rows'),
         'half_frame': (cell('observations', 'frame', '1.5'), 'observations.csv: a frame is not an integer'),
         'event_frame': (cell('events', 'frame', 'six'), 'events.csv: a frame is not an integer'),
         'blank_x': (cell('observations', 'x', ''), 'observations.csv: a value of x is not a finite number'),
         'infinite_y': (cell('observations', 'y', 'inf'), 'observations.csv: a value of y is not a finite number'),
         'same_mark_twice': (again('observations'), 'duplicate key (track_id, frame) in observations'),
         'track_twice': (again('tracks'), 'duplicate track_id in tracks'),
         'subject_twice': (again('subjects'), 'duplicate subject_id in subjects'),
         'unknown_track': (cell('observations', 'track_id', 'nobody'), 'a track_id of observations is absent from tracks'),
         'unknown_subject': (cell('observations', 'subject_id', 'nobody'), 'a subject_id is absent from subjects')}


def write(name, change, tmp):
    T = {t: pd.read_csv(os.path.join(BASE, t + '.csv'), dtype=str, keep_default_na=False) for t in ('observations', 'tracks', 'subjects', 'events')}
    A = json.load(open(os.path.join(BASE, 'acquisition.json'), encoding='utf-8')); change(T, A); d = os.path.join(tmp, name); os.makedirs(d)
    for t, v in T.items():
        v.to_csv(os.path.join(d, t + '.csv'), index=False, lineterminator='\n')
    json.dump(A, open(os.path.join(d, 'acquisition.json'), 'w', encoding='utf-8', newline='\n')); return d


def main():
    tmp = tempfile.mkdtemp(prefix='nav_faults_'); bad = []; engines = ['python']
    try:
        D = {n: write(n, c, tmp) for n, (c, _) in CASES.items()}; cmds = {}
        if shutil.which('Rscript') and '--only' not in sys.argv:        # `--only python`: a machine may hold R or Julia without their packages
            cmds['r'] = ['Rscript', os.path.join(HERE, 'r', 'run_navigator.R')]
        if shutil.which('julia') and '--only' not in sys.argv:
            cmds['julia'] = ['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_navigator.jl')]
        for lang in cmds:
            for n in D:
                os.makedirs(os.path.join(tmp, lang, n))
        def go(lang):
            return subprocess.run(cmds[lang] + [x for n in D for x in (D[n], os.path.join(tmp, lang, n))], capture_output=True, text=True, encoding='utf-8', errors='replace')
        with ThreadPoolExecutor(2) as pool:
            ran = dict(zip(cmds, pool.map(go, cmds)))
        for n, (_, want) in CASES.items():
            got = {}
            try:
                core.read_dataset(D[n]); got['python'] = 'accepted'
            except ValueError as e:
                got['python'] = str(e)
            for lang in cmds:
                p = os.path.join(tmp, lang, n, 'error.txt'); got[lang] = open(p, encoding='utf-8').read().strip() if os.path.exists(p) else 'accepted' if not ran[lang].returncode else 'no message; ' + ran[lang].stderr.strip()[-160:]
            bad += ['%s in %s: %s' % (n, k, v[:200]) for k, v in got.items() if want not in v]
        for lang, r in ran.items():
            engines.append(lang)
            if not r.returncode:
                bad.append('%s ended without an error status' % lang)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    for b in bad:
        print('  FAIL ' + b)
    print('faults stopped by the engines (%s): %s' % (', '.join(engines), 'passed, %d faults' % len(CASES) if not bad else '%d differ' % len(bad))); return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
