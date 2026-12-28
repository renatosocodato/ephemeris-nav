#!/usr/bin/env python3
"""Ordinary mistakes of a person who brings data: each one stops with a sentence that says what is wrong, never with a traceback, and never writes
a data set. The correct forms beside them (names that are numbers, accents, the CSV of Excel with a decimal comma, a file from an open workbook) are read.

Usage: python3 conformance/mistakes_contract.py          (exit code 1 on any failure)
"""
import copy, os, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import yaml
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import bundle, core, imagej, ingest, twin  # noqa: E402

fail = []
META = dict(acquisition=dict(dataset_id='t', frame_interval=1, time_unit='min', frame_interval_source='test', length_unit='um', n_dim=2, axis_orientation='y_down',
                             tracking_method='synthetic', causal_use='test', data_kind='empirical'),
            subjects={'S1': dict(group='wt'), 'S2': dict(group='ko')}, event=None)


def check(name, ok, detail=''):
    print('  %-86s %s%s' % (name, 'ok' if ok else 'FAIL', ('  ' + str(detail)[-400:]) if (detail and not ok) else ''))
    if not ok:
        fail.append(name)


def marks(soma=True):
    R = []
    for s in ('S1', 'S2'):
        for c in ('C1', 'C2'):
            if soma:
                R += [dict(subject=s, unit=c, label='cell center', frame=f, x=0.0, y=0.0) for f in range(1, 13)]
            R += [dict(subject=s, unit=c, label='protrusion %d' % k, frame=f, x=10.25 * k + 0.4 * f * k, y=3.5 + 0.3 * f * (-1) ** (k * f)) for k in (1, 2) for f in range(1, 13)]
    return pd.DataFrame(R)


def meta(**kw):
    M = copy.deepcopy(META); A = kw.pop('acquisition', {}); M['acquisition'].update(A); M.update(kw); return M


def main():
    tmp = tempfile.mkdtemp(prefix='nav_mistakes_'); n = [0]
    env = dict(os.environ, PYTHONPATH=os.path.join(HERE, 'python'), PYTHONIOENCODING='utf-8'); env.pop('EPHEMERIS_NAV_DEBUG', None)

    def new(name):
        n[0] += 1; d = os.path.join(tmp, '%02d' % n[0]); os.makedirs(d); return os.path.join(d, name)

    def table(D=None, name='marks.csv', **kw):
        p = new(name); (marks() if D is None else D).to_csv(p, index=False, lineterminator='\n', **kw); return p

    def raw(data, name='marks.csv'):
        p = new(name); open(p, 'wb').write(data); return p

    def cli(*a):
        return subprocess.run([sys.executable, '-m', 'ephemeris_nav', *map(str, a)], capture_output=True, text=True, env=env, encoding='utf-8', errors='replace')

    def edit(f):
        D = marks().astype({'x': object, 'y': object, 'frame': object}); f(D); return D

    def cell(i, c, v):
        return lambda D: D.__setitem__(c, [v if j == i else w for j, w in enumerate(D[c])])
    good = table(); csv = marks().to_csv(index=False)
    try:
        print('ordinary mistakes: what must stop, and what it says')
        stops = [  # name, metadata (dictionary or bytes), source, words of the message, extra arguments
            ('a subject of the data absent from the metadata', meta(subjects={'S1': dict(group='wt')}), good, 'S2 in the data without an entry'),
            ('subjects left blank', meta(subjects=None), good, 'without an entry'),
            ('a group written without its name', meta(subjects={'S1': 'wt', 'S2': 'ko'}), good, 'group: wt'),
            ('a subject with an empty group', meta(subjects={'S1': dict(group=''), 'S2': dict(group='ko')}), good, 'needs a group'),
            ('a contrast that names no group', meta(acquisition=dict(contrasts=[dict(first='wt', second='KO')])), good, 'no group KO'),
            ('contrasts of the wrong form', meta(acquisition=dict(contrasts='ko - wt')), good, 'contrasts must be a list'),
            ('a marking error that is not a number', meta(acquisition=dict(localization_error='small')), good, 'localization_error must be a number'),
            ('a frame interval written as text', meta(acquisition=dict(frame_interval='1 min')), good, 'frame_interval must be a positive number'),
            ('an event without its fields', meta(event=dict(name='lesion')), good, 'event needs name'),
            ('labels without a role', meta(labels=dict(nucleus=None)), good, 'labels: nucleus needs'),
            ('an empty metadata file', b'', good, 'no section `acquisition`'),
            ('a metadata file that is a list', b'- a\n- b\n', good, 'no section `acquisition`'),
            ('a metadata file that is not YAML', b'acquisition: {a: [1\n', good, 'not a metadata file in YAML'),
            ('a metadata file in another encoding', 'acquisition: {a: \u00e9}\n'.encode('latin-1'), good, 'UTF-8'),
            ('an empty table', META, raw(b''), 'cannot be read as a table'),
            ('a table in Latin-1', META, raw(csv.replace('C1', 'c\u00e9l1').encode('latin-1')), 'not in UTF-8'),
            ('a table in UTF-16', META, raw(csv.encode('utf-16')), 'not in UTF-8'),
            ('columns separated by semicolons', META, table(sep=';', decimal=','), 'separator: ";"'),
            ('a decimal comma', META, table(edit(cell(20, 'x', '12,5'))), 'decimal comma'),
            ('an infinite coordinate', META, table(edit(cell(20, 'x', 'inf'))), 'not a coordinate'),
            ('a mark without its subject', META, table(edit(cell(20, 'subject', None))), 'row 21: subject is empty'),
            ('a mark without its cell', META, table(edit(cell(20, 'unit', None))), 'row 21: unit is empty'),
            ('a missing column', META, table(marks().drop(columns=['y'])), 'y'),
            ('the same mark in two files', META, (good, table(marks().iloc[:3], 'again.csv')), 'is marked 2 times'),
            ('no tip at all', META, table(marks()[lambda D: D['label'] == 'cell center']), 'nothing to measure'),
            ('no tip marked in two frames in a row', META, table(marks()[lambda D: (D['label'] == 'cell center') | (D['frame'] % 2 == 0)]), 'no step to measure'),
            ('--subjects with a name that is not there', META, good, 'no mark of the subjects asked for: S9', '--subjects', 'S1, S9')]

        def stop(c):
            name, M, src, words, *more = c; m = raw(M, 'meta.yaml') if isinstance(M, bytes) else new('meta.yaml')
            if not isinstance(M, bytes):
                yaml.safe_dump(M, open(m, 'w', encoding='utf-8'), allow_unicode=True)
            out = os.path.join(os.path.dirname(m), 'out'); r = cli('ingest', 'long_table', '--meta', m, '--out', out, *more, *(src if isinstance(src, tuple) else [src])); t = r.stdout + r.stderr
            return name, r.returncode == 1 and words in t and 'Traceback' not in t and not os.path.exists(os.path.join(out, 'observations.csv')), t
        d = tmp; notbook = raw(b'not a workbook', 'S1.xlsx'); mf = new('meta.yaml'); yaml.safe_dump(META, open(mf, 'w', encoding='utf-8'))
        commands = [('a CSV given to the workbook reader', ('ingest', 'workbook_single', '--meta', mf, '--out', d + '/o1', good), 'is not a workbook'),
                    ('a file that only has the name of a workbook', ('ingest', 'workbook_single', '--meta', mf, '--out', d + '/o2', notbook), 'cannot be opened as an Excel workbook'),
                    ('a directory given as metadata', ('ingest', 'long_table', '--meta', d, '--out', d + '/o3', good), 'nothing was written'),
                    ('run on a path that does not exist', ('run', d + '/none', '--out', d + '/o4'), 'none'),
                    ('finish on a path that is no bundle', ('finish', d + '/none'), 'none'), ('summary on a path that is no bundle', ('summary', d + '/none'), 'none'),
                    ('export of a path that is no data set', ('export', d + '/none', '--out', d + '/o5'), 'none'), ('compare with a path that does not exist', ('compare', d + '/none', d + '/none2'), 'none'),
                    ('a warehouse that does not exist', ('warehouse', 'list', d + '/none'), 'none'), ('a rung that does not exist', ('sbi', '9'), 'invalid choice')]

        def command(c):
            r = cli(*c[1]); t = r.stdout + r.stderr; return c[0], r.returncode != 0 and c[2] in t and 'Traceback' not in t, t
        with ThreadPoolExecutor(6) as pool:
            for r in list(pool.map(stop, stops)) + list(pool.map(command, commands)):
                check(*r)

        print('ordinary data: what must be read')

        def read(name, src, M, f=lambda d: True, **kw):
            out = os.path.join(os.path.dirname(new('x')), 'out')
            try:
                r = ingest.read_long_table(src, M, out, **kw); check(name, r['status'] == 'pass' and f(out), ingest.summary(r)); return out, r
            except Exception as e:                                                   # any exception is the failure under test
                check(name, False, repr(e)); return None, None
        ref, _ = read('the table of reference, one file given as a path', good, META)
        same = lambda o: open(os.path.join(o, 'observations.csv')).read() == open(os.path.join(ref, 'observations.csv')).read()
        read('semicolons and decimal commas, declared', [table(sep=';', decimal=',')], meta(long_table=dict(separator=';', decimal=',')), same)
        read('a byte-order mark and Windows line ends', [raw(b'\xef\xbb\xbf' + csv.replace('\n', '\r\n').encode())], META, same)
        N = marks(); N['subject'] = N['subject'].str[1:].astype(int); N['unit'] = N['unit'].str[1:].astype(int)
        read('subjects and cells named by numbers, in the table and in the YAML', [table(N)], meta(subjects={1: dict(group='wt'), 2: dict(group='ko')}),
             lambda o: pd.read_csv(os.path.join(o, 'subjects.csv'), dtype=str)['group'].tolist() == ['wt', 'ko'])
        read('the factor called group is the group, wherever it is written', [good], meta(subjects={'S1': dict(sex='f', group='wt'), 'S2': dict(sex='m', group='ko')}), lambda o: list(pd.read_csv(os.path.join(o, 'subjects.csv')).columns)[2] == 'group')
        _, r = read('a subject of the metadata without marks is a warning', [good], meta(subjects=dict(META['subjects'], S3=dict(group='ko'))))
        check('  and it is named', r is not None and any(i['rule'] == 'W11' for i in r['issues']), r and r['issues'])
        # cells whose names have letters outside ASCII, or differ only by a sign, keep one file each
        U = marks(); U['unit'] = U['unit'].map({'C1': '\u7ec6\u80de', 'C2': '\u7d30\u80de'}); u, _ = read('cells named outside ASCII', [table(U)], META); V = marks(); V['unit'] = V['unit'].map({'C1': 'a/b', 'C2': 'a:b'}); v, _ = read('cells whose names differ by a sign', [table(V)], META)
        for nm, src in (('outside ASCII', u), ('with signs', v)):
            for form in imagej.FORMS:
                o = os.path.dirname(new('x')); files, _ = imagej.write_imagej(src, o, form, 0.5); back = os.path.join(o, 'back')
                r = imagej.read_imagej(files, os.path.join(o, 'imagej_metadata.yaml'), back)
                check('export %s, cells %s: one file per cell, all read back' % (form, nm), len({f.lower() for f in files}) == 4 and r['status'] == 'pass' and len(pd.read_csv(os.path.join(back, 'observations.csv'))) == 144, r)
        try:
            twin.observe(core.read_dataset(ref), dict(sigmaa=1)); check('an unknown parameter of the twin stops', False)
        except ValueError as e:
            check('an unknown parameter of the twin stops', 'sigmaa' in str(e), e)
        # subjects and groups whose names are numbers with zeros in front: every mark keeps its epoch
        Z = marks(); Z['subject'] = Z['subject'].map({'S1': '009', 'S2': '010'}); L = Z[Z['label'] == 'cell center'].iloc[[6, 7, 8, 30, 31, 32]].assign(label='Laser Injury center'); Z = pd.concat([Z, L]); lt = table(Z, 'marks.csv')
        try:
            z = os.path.join(os.path.dirname(lt), 'out')
            ingest.read_long_table([lt], meta(subjects={'009': dict(group='01'), '010': dict(group='02')}, event=dict(name='lesion', reference_role='reference:lesion', boundary_policy='exclude_crossing_step')), z)
            res = core.compute(core.read_dataset(z)); ep = set(res['track_metrics_long']['epoch']); gr = set(res['summaries']['group']); check('subjects 009 and 010 keep their event, and groups 01 and 02 their names', ep == {'baseline', 'post'} and gr == {'01', '02'}, (ep, gr))
        except Exception as e:
            check('subjects 009 and 010 keep their event, and groups 01 and 02 their names', False, repr(e))
        # tips alone: no soma, no other reference
        tips, _ = read('tips without any point of reference', [table(marks(soma=False))], META); out = os.path.join(tmp, 'bundle')
        try:
            bundle.build(tips, out, with_twin=False); ok = os.path.exists(os.path.join(out, 'tables', 'metrics', 'track_metrics_long.csv')); e = ''
        except Exception as x:
            ok, e = False, repr(x)
        check('  and they give a complete bundle', ok, e)
    finally:
        shutil.rmtree(tmp)
    print('ordinary mistakes: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail)))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
