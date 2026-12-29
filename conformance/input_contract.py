#!/usr/bin/env python3
"""Tests of the input contract (N0): every rule of spec/data_contract.yaml is caught by a table made to break it; the readers
stop on every layout fault; canonical tables written back to the single-workbook layout and read again are the same, and so
are they when written as a long table (CSV or Parquet) and read by the long-table reader, whole or in parts joined by combine;
the same input gives the same fingerprint.

Usage: python3 conformance/input_contract.py          (exit code 1 on any failure)
"""
import json, os, shutil, sys, tempfile
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import ingest  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402

DEMO = os.path.join(HERE, 'examples', 'demo_dataset')
fail = []


def check(name, ok, detail=''):
    print('  %-62s %s%s' % (name, 'ok' if ok else 'FAIL', ('  ' + detail) if (detail and not ok) else ''))
    if not ok:
        fail.append(name)


def copy(tmp, name):
    d = os.path.join(tmp, name); shutil.copytree(DEMO, d); return d


def rd(d, t):
    return pd.read_csv(os.path.join(d, t + '.csv'), dtype=str, keep_default_na=False)


def wr(d, t, df):
    df.to_csv(os.path.join(d, t + '.csv'), index=False, lineterminator='\n')


def acq(d, f):
    p = os.path.join(d, 'acquisition.json'); A = json.load(open(p, encoding='utf-8')); f(A); json.dump(A, open(p, 'w', encoding='utf-8', newline='\n'), indent=1)


def rules(d):
    r = ingest.validate(d); return r, {i['rule'] for i in r['issues']}


# ---- one broken table per rule -------------------------------------------------------------------------------------------
def m_E01(d): os.remove(os.path.join(d, 'tracks.csv'))
def m_E01c(d): wr(d, 'observations', rd(d, 'observations').drop(columns=['x']))
def m_E02(d): O = rd(d, 'observations'); O.loc[5, 'role'] = 'tipp'; wr(d, 'observations', O)
def m_E03(d): O = rd(d, 'observations'); wr(d, 'observations', pd.concat([O, O.iloc[[100]]]))
def m_E04(d): O = rd(d, 'observations'); O.loc[200, 'y'] = ''; wr(d, 'observations', O)
def m_E05(d): O = rd(d, 'observations'); O.loc[300, 'track_id'] = 'nobody'; wr(d, 'observations', O)
def m_E05s(d): O = rd(d, 'observations'); O.loc[300, 'subject_id'] = 'S99'; wr(d, 'observations', O)
def m_E06(d): E = rd(d, 'events'); E.loc[0, 'reference_track_id'] = 'no_lesion'; wr(d, 'events', E)
def m_E06s(d): E = rd(d, 'events'); E.loc[0, 'scope_id'] = 'S99'; wr(d, 'events', E)
def m_E07(d): O = rd(d, 'observations'); O.loc[400, 'frame'] = '7.5'; wr(d, 'observations', O)
def m_E07o(d):
    O = rd(d, 'observations'); i = O.index[O['role'] == 'tip'][10]; O.iloc[[i, i + 1]] = O.iloc[[i + 1, i]].to_numpy(); wr(d, 'observations', O)
def m_E08(d): acq(d, lambda A: A.pop('frame_interval'))
def m_E08a(d): acq(d, lambda A: A.update(axis_orientation=''))
def m_E09(d):
    O = rd(d, 'observations'); K = rd(d, 'tracks')
    L = O[O['track_id'] == 'S1_lesion'].copy(); L['track_id'] = 'S1_lesion_b'; L['x'] = (L['x'].astype(float) + 0.5).astype(str)
    k = K[K['track_id'] == 'S1_lesion'].copy(); k['track_id'] = 'S1_lesion_b'
    wr(d, 'observations', pd.concat([O, L])); wr(d, 'tracks', pd.concat([K, k]))
def m_E10(d): O = rd(d, 'observations'); i = O.index[O['role'] == 'tip'][0]; O.loc[i, 'unit_id'] = 'S1_C9'; wr(d, 'observations', O)
def m_E11(d): O = rd(d, 'observations'); O['data_kind'] = 'empirical'; wr(d, 'observations', O)
def m_E11b(d): acq(d, lambda A: (A.pop('seed'), A.pop('frame_interval_source', None), A.update(frame_interval_source='x')))
def m_E12(d):
    pd.DataFrame([dict(dataset_id='demo', exclusion_id='X1', level='track', target_id='nobody', frame_first='', frame_last='', rule='r', decided_by='test', applies_to='')]).to_csv(os.path.join(d, 'exclusions.csv'), index=False, lineterminator='\n')
def m_W02(d):
    O = rd(d, 'observations'); t = O[(O['role'] == 'tip') & (O['frame'].astype(int) >= 61)]['track_id'].iloc[0]
    keep = ~((O['track_id'] == t) & (O['frame'].astype(int) >= 61)) | (O.index == O.index[(O['track_id'] == t) & (O['frame'].astype(int) >= 61)][0])
    wr(d, 'observations', O[keep])
def m_W04(d): acq(d, lambda A: A.update(reference_jitter=1e-9))
def m_W05(d): acq(d, lambda A: A.update(header_rate_tokens=['0p25hz'], frame_interval=1 / 0.25 / 60))
def m_W06(d): acq(d, lambda A: A.update(header_rate_tokens=['0p25hz']))


def m_E01g(d): wr(d, 'subjects', rd(d, 'subjects').drop(columns=['group']))
def m_E02g(d): S = rd(d, 'subjects'); S.loc[0, 'group'] = ''; wr(d, 'subjects', S)
def m_E02c(d): acq(d, lambda A: A.update(contrasts=[dict(first='Group A', second='Group X')]))
def m_E02n(d): acq(d, lambda A: A.update(localization_error='small'))
def m_E02i(d): O = rd(d, 'observations'); O.loc[5, 'x'] = 'inf'; wr(d, 'observations', O)
def m_W11(d): acq(d, lambda A: A.update(subjects_without_marks=['S7']))
def m_W10(d): acq(d, lambda A: A.pop('localization_error'))


def m_W09(d): E = rd(d, 'events'); wr(d, 'events', E.iloc[1:])


def m_W08(d):
    O = rd(d, 'observations'); k = (O['subject_id'] == 'S1') & (O['role'] != 'reference:lesion') & (O['frame'].astype(int) >= 30)
    O.loc[k, 'x'] = (O.loc[k, 'x'].astype(float) + 20.0).astype(str); wr(d, 'observations', O)


def m_W07(d):
    O = rd(d, 'observations'); i = O.index[O['role'] == 'tip'][100]; O.loc[i, 'x'] = str(float(O.loc[i, 'x']) + 60.0); wr(d, 'observations', O)

CASES = [('E01', m_E01g, 'subjects without a factor'), ('E02', m_E02g, 'a subject without a group'), ('E02', m_E02c, 'a contrast that names no group'), ('E02', m_E02n, 'a marking error that is not a number'),
         ('E02', m_E02i, 'an infinite coordinate'), ('W11', m_W11, 'a subject of the metadata without marks'),
         ('E01', m_E01, 'tracks table absent'), ('E01', m_E01c, 'column x absent'), ('E02', m_E02, 'role outside the enumeration'),
         ('E03', m_E03, 'duplicated observation'), ('E04', m_E04, 'x without y'), ('E05', m_E05, 'unknown track'), ('E05', m_E05s, 'unknown subject'),
         ('E06', m_E06, 'event reference absent'), ('E06', m_E06s, 'event scope absent'), ('E07', m_E07, 'frame not an integer'),
         ('E07', m_E07o, 'frames out of order within a track'), ('E08', m_E08, 'frame interval absent'), ('E08', m_E08a, 'axis orientation empty'),
         ('E09', m_E09, 'subject reference differs between units'), ('E10', m_E10, 'observation and track disagree on the unit'),
         ('E11', m_E11, 'empirical rows without source'), ('E11', m_E11b, 'generated data without seed or generator'), ('E12', m_E12, 'exclusion of an absent track'),
         ('W02', m_W02, 'a tip with one observation in an epoch'), ('W04', m_W04, 'a reference moves beyond the jitter'),
         ('W05', m_W05, 'interval equals the header token'), ('W06', m_W06, 'header rate token recorded'),
         ('W07', m_W07, 'a mark moved 60 um for one frame'), ('W08', m_W08, 'every soma of a subject shifted by 20 um from frame 30'),
         ('W09', m_W09, 'one subject without the event of the others'), ('W10', m_W10, 'no declared error, and references whose marks are mostly copied')]


# ---- workbooks -------------------------------------------------------------------------------------------------------------
META = dict(subjects={'S%d' % i: dict(group='Group A' if i < 4 else 'Group B') for i in range(1, 7)}, acquisition=dict(dataset_id='rt', frame_interval=1, time_unit='min', frame_interval_source='generator', length_unit='um', n_dim=2,
                             axis_orientation='y_down', tracking_method='synthetic', causal_use='test', data_kind='empirical'),
            event=dict(name='lesion', reference_role='reference:lesion', boundary_policy='exclude_crossing_step'))


def norm_demo():
    O = rd(DEMO, 'observations'); K = rd(DEMO, 'tracks'); O = O.merge(K[['track_id', 'label_original']], on='track_id')
    L = O[O['role'] == 'reference:lesion']
    return O, L


def roundtrip(tmp):
    W = os.path.join(tmp, 'wb'); files = ingest.write_workbook_single(DEMO, W)
    rep = ingest.read_workbook_single(files, META, os.path.join(tmp, 'rt'))
    check('round trip: the read-back tables pass the contract', rep['status'] == 'pass', ingest.summary(rep))
    A = rd(os.path.join(tmp, 'rt'), 'observations'); KA = rd(os.path.join(tmp, 'rt'), 'tracks')
    A = A.merge(KA[['track_id', 'label_original']], on='track_id'); A['unit'] = A['unit_id'].str.split('|').str[-1]
    B, _ = norm_demo(); B['unit'] = B['unit_id']
    key = ['subject_id', 'unit', 'role', 'label_original', 'frame']
    a = A[key + ['x', 'y']].assign(x=lambda z: z.x.astype(float), y=lambda z: z.y.astype(float)).sort_values(key).reset_index(drop=True)
    b = B[key + ['x', 'y']].assign(x=lambda z: z.x.astype(float), y=lambda z: z.y.astype(float)).sort_values(key).reset_index(drop=True)
    b.loc[b['role'] == 'reference:lesion', 'unit'] = ''; a.loc[a['role'] == 'reference:lesion', 'unit'] = ''
    a = a.sort_values(key).reset_index(drop=True); b = b.sort_values(key).reset_index(drop=True)
    r15 = lambda v: np.array([float('%.15g' % z) for z in v])        # a workbook keeps 15 significant digits
    same = len(a) == len(b) and a[key].astype(object).equals(b[key].astype(object)) and np.array_equal(r15(a['x']), r15(b['x'])) and np.array_equal(r15(a['y']), r15(b['y']))
    check('round trip: every observation back, identical to 15 digits (%d rows)' % len(b), same, '%d v %d rows' % (len(a), len(b)))
    E0 = rd(DEMO, 'events'); E1 = rd(os.path.join(tmp, 'rt'), 'events')
    check('round trip: the lesion event at the same frames', sorted(E0['frame']) == sorted(E1['frame']))
    r2 = ingest.read_workbook_single(files, META, os.path.join(tmp, 'rt2'))
    check('determinism: the same workbooks give the same fingerprint', r2['canonical_sha256'] == rep['canonical_sha256'])
    keep = ingest.__version__; ingest.__version__ = 'another'
    try:
        r3 = ingest.read_workbook_single(files, META, os.path.join(tmp, 'rt3'))
    finally:
        ingest.__version__ = keep
    check('determinism: another version of the reader gives the same fingerprint', r3['canonical_sha256'] == rep['canonical_sha256'] and r3['navigator'] == 'another')
    return files


def bad_workbooks(tmp, files):
    import openpyxl
    src = files[0]; S = os.path.basename(src)

    def variant(name, edit):
        d = os.path.join(tmp, 'bad_' + name); os.makedirs(d, exist_ok=True); p = os.path.join(d, S); shutil.copy(src, p)
        wb = openpyxl.load_workbook(p); edit(wb[wb.sheetnames[0]], wb); wb.save(p)
        try:
            ingest.read_workbook_single([p], META, os.path.join(d, 'out')); return None
        except (ingest.ReadError, ValueError) as e:
            return str(e)

    def first_tip_col(ws):
        h = [c.value for c in ws[2]]
        return next(i for i, v in enumerate(h) if v and str(v).startswith('protrusion')) + 1

    def half(ws, wb):
        c = first_tip_col(ws)
        for r in range(4, ws.max_row + 1):
            if ws.cell(r, c).value is not None:
                ws.cell(r, c + 1).value = None; return
    e = variant('half', half); check('reader stops on x without y, and names the cell', bool(e) and 'not both present' in e, e)
    e = variant('label', lambda ws, wb: setattr(ws.cell(2, first_tip_col(ws)), 'value', 'filopodium 1'))
    check('reader stops on a label without a role', bool(e) and 'has no role' in e, e)
    e = variant('dup', lambda ws, wb: setattr(ws.cell(10, 1), 'value', ws.cell(9, 1).value))
    check('reader stops on a repeated frame, and names the rows', bool(e) and 'rows 9, 10' in e, e)
    e = variant('frame', lambda ws, wb: setattr(ws.cell(12, 1), 'value', 'eleven'))
    check('reader stops on a frame that is not an integer', bool(e) and 'not an integer' in e, e)

    def lesion(ws, wb):
        ws2 = wb[wb.sheetnames[1]]; h = [c.value for c in ws2[2]]; c = h.index('Laser Injury center') + 1
        for r in range(4, ws2.max_row + 1):
            if ws2.cell(r, c).value is not None:
                ws2.cell(r, c).value = ws2.cell(r, c).value + 0.5; return
    e = variant('lesion', lesion); check('reader stops when the lesion differs between the sheets of an animal', bool(e) and 'differs between units' in e, e)

    def fix(ws, wb):
        ws.cell(10, 1).value = ws.cell(9, 1).value
    d = os.path.join(tmp, 'corr'); os.makedirs(d); p = os.path.join(d, S); shutil.copy(src, p)
    wb = openpyxl.load_workbook(p); ws = wb[wb.sheetnames[0]]; row10 = [c.value for c in ws[10]]; fix(ws, wb); wb.save(p)
    M = dict(META, source_corrections=[dict(file=S, sheet=wb.sheetnames[0], row=10, action=dict(set_frame=row10[0]), rule='numbering slip', decided_by='test')])
    rep = ingest.read_workbook_single([p], M, os.path.join(d, 'out'))
    A = json.load(open(os.path.join(d, 'out', 'acquisition.json'), encoding='utf-8'))
    check('a declared source correction is applied and recorded', rep['status'] == 'pass' and len(A['source_corrections']) == 1)
    d = os.path.join(tmp, 'slip'); os.makedirs(d); p = os.path.join(d, S); shutil.copy(src, p)
    wb = openpyxl.load_workbook(p); last = {}
    for ws in wb.worksheets:
        last[ws.title] = max(r for r in range(4, ws.max_row + 1) if ws.cell(r, 1).value is not None) - 3
        for r in range(10, last[ws.title] + 1):
            ws.cell(r, 1).value = ws.cell(r, 1).value - 1
    wb.save(p)
    e = None
    try:
        ingest.read_workbook_single([p], META, os.path.join(d, 'raw'))
    except ingest.ReadError as x:
        e = str(x)
    check('reader names a possible numbering slip', bool(e) and 'numbering slip is possible' in e, e)
    M = dict(META, source_corrections=[dict(file=S, sheet=t, row=10, to_row=n, action=dict(shift_frames=1), rule='numbering slip', decided_by='test')
                                       for t, n in last.items()])
    rep = ingest.read_workbook_single([p], M, os.path.join(d, 'out')); ingest.read_workbook_single([src], META, os.path.join(d, 'ref'))
    same = all(open(os.path.join(d, 'out', t), encoding='utf-8').read() == open(os.path.join(d, 'ref', t), encoding='utf-8').read() for t in ('observations.csv', 'tracks.csv'))
    A = json.load(open(os.path.join(d, 'out', 'acquisition.json'), encoding='utf-8'))
    check('a declared numbering slip restores the original frames and is recorded row by row', rep['status'] == 'pass' and same
          and len(A['source_corrections']) == sum(n - 9 for n in last.values()))
    d = os.path.join(tmp, 'onemark'); os.makedirs(d)
    wb = openpyxl.load_workbook(src); ws = wb[wb.sheetnames[0]]; h = [c.value for c in ws[2]]
    soma = next(v for v in h if v and str(v).strip().lower() == 'cell center'); tip = h[first_tip_col(ws) - 1]
    rt = next(r for r in range(20, ws.max_row + 1) if ws.cell(r, first_tip_col(ws)).value is not None
              and ws.cell(r - 1, first_tip_col(ws)).value is not None)
    M = dict(META, source_corrections=[dict(file=S, sheet=ws.title, row=4, column=soma, action='drop', rule='first mark misplaced', decided_by='test'),
                                       dict(file=S, sheet=ws.title, row=rt, column=tip, action='split', rule='two objects', decided_by='test')])
    rep = ingest.read_workbook_single([src], M, os.path.join(d, 'out')); ingest.read_workbook_single([src], META, os.path.join(d, 'ref'))
    O1, O0 = (pd.read_csv(os.path.join(d, k, 'observations.csv')) for k in ('out', 'ref'))
    K1, K0 = (pd.read_csv(os.path.join(d, k, 'tracks.csv')) for k in ('out', 'ref'))
    A = json.load(open(os.path.join(d, 'out', 'acquisition.json'), encoding='utf-8'))
    f0 = int(ws.cell(rt, 1).value); new = O1[O1['track_id'].str.endswith('%s (from frame %d)' % (tip, f0))]
    check('a correction of one column drops one mark and splits one track, each recorded', rep['status'] == 'pass' and len(O1) == len(O0) - 1
          and len(K1) == len(K0) + 1 and len(new) > 0 and int(new['frame'].min()) == f0 and len(A['source_corrections']) == 2
          and all('column' in c for c in A['source_corrections']), '%d v %d rows, %d v %d tracks' % (len(O1), len(O0), len(K1), len(K0)))
    e = None
    try:
        ingest.read_workbook_single([src], dict(META, source_corrections=[dict(file=S, sheet=ws.title, row=4, column='protrusion 99', action='drop',
                                                                               rule='x', decided_by='test')]), os.path.join(d, 'bad'))
    except ingest.ReadError as x:
        e = str(x)
    check('reader stops when a correction of one column names no mark', bool(e) and 'names no mark' in e, e)
    M2 = dict(META); M2['acquisition'] = dict(META['acquisition'], frame_interval=None)
    try:
        ingest.read_workbook_single(files, M2, os.path.join(tmp, 'nometa')); ok = False
    except ValueError as e:
        ok = 'nothing is guessed' in str(e)
    check('reader stops when the metadata lacks the frame interval', ok)



def long_tables(tmp):
    """Workbook-read tables -> a long table (lesion repeated in every unit, absent marks as empty rows) -> the long-table reader."""
    rt = os.path.join(tmp, 'rt'); O = rd(rt, 'observations'); K = rd(rt, 'tracks')
    O = O.merge(K[['track_id', 'label_original']], on='track_id')
    units = O[O['unit_id'] != ''].groupby('subject_id')['unit_id'].unique()
    rows = []
    for t in O.itertuples(index=False):
        us = units[t.subject_id] if t.unit_id == '' else [t.unit_id]
        for u in us:
            rows.append(dict(animal=t.subject_id, cell=u.split('|')[-1], entity=t.label_original, frame=int(t.frame), x=float(t.x), y=float(t.y)))
    LT = pd.DataFrame(rows)
    pad = LT.iloc[::7].assign(frame=lambda z: z.frame + 100000, x=np.nan, y=np.nan)      # absent marks, as a padded grid keeps them
    LT = pd.concat([LT, pad]).sample(frac=1, random_state=1).reset_index(drop=True)
    meta = dict(META, long_table=dict(columns=dict(subject='animal', unit='cell', label='entity')))
    same = lambda a, b, t: rd(a, t).drop(columns=[c for c in ('source_file', 'source_locator') if c in rd(a, t)]).equals(
        rd(b, t).drop(columns=[c for c in ('source_file', 'source_locator') if c in rd(b, t)]))
    for ext in ('csv', 'parquet'):
        p = os.path.join(tmp, 'long.' + ext); (LT.to_csv(p, index=False, lineterminator='\n') if ext == 'csv' else LT.to_parquet(p, index=False))
        rep = ingest.read_long_table([p], meta, os.path.join(tmp, 'lt_' + ext))
        ok = rep['status'] == 'pass' and all(same(os.path.join(tmp, 'lt_' + ext), rt, t) for t in ('observations', 'tracks', 'subjects', 'events'))
        check('long table (%s): the same canonical tables as the workbooks (%d rows, %d absent)' % (ext, len(LT), len(pad)), ok, ingest.summary(rep))
    subs = sorted(LT['animal'].unique()); half = subs[:len(subs) // 2]
    for i, ks in enumerate((half, subs[len(subs) // 2:])):
        ingest.read_long_table([p], dict(meta, long_table=dict(meta['long_table'], include_subjects=ks)), os.path.join(tmp, 'part%d' % i))
    rep = ingest.combine([os.path.join(tmp, 'part0'), os.path.join(tmp, 'part1')], os.path.join(tmp, 'comb'))
    A = json.load(open(os.path.join(tmp, 'comb', 'acquisition.json'), encoding='utf-8'))
    ok = rep['status'] == 'pass' and all(same(os.path.join(tmp, 'comb'), rt, t) for t in ('tracks', 'subjects', 'events')) and \
        rd(os.path.join(tmp, 'comb'), 'observations')[['track_id', 'frame', 'x', 'y']].sort_values(['track_id', 'frame']).reset_index(drop=True).equals(
            rd(rt, 'observations')[['track_id', 'frame', 'x', 'y']].sort_values(['track_id', 'frame']).reset_index(drop=True)) and len(A['combined_from']) == 2
    check('combine: two parts by subject give the whole, each part recorded', ok, ingest.summary(rep))
    try:
        ingest.combine([os.path.join(tmp, 'part0'), os.path.join(tmp, 'part0')], os.path.join(tmp, 'comb2')); e = ''
    except ValueError as x:
        e = str(x)
    check('combine stops on a subject present twice', 'already in an earlier' in e, e)
    B = LT.copy(); B.loc[3, 'y'] = np.nan; B = pd.concat([B, B.iloc[[10]]]); p2 = os.path.join(tmp, 'bad.csv'); B.to_csv(p2, index=False, lineterminator='\n')
    try:
        ingest.read_long_table([p2], meta, os.path.join(tmp, 'ltbad')); e = ''
    except ingest.ReadError as x:
        e = str(x)
    check('long-table reader stops on x without y and on a repeated mark, and names the rows', 'row 4: x and y not both present' in e
          and 'appears 2 times' in e, e)
    # a data set without soma and without lesion: every table is written and nothing stops
    from ephemeris_nav import bundle
    src = os.path.join(tmp, 'direction_in'); shutil.copytree(os.path.join(HERE, 'fixtures', 'analytic', 'direction'), src)
    acq(src, lambda A: A.update(frame_interval_source='set by hand', generator='tools/make_fixtures.py', seed=0))
    out = os.path.join(tmp, 'direction'); bundle.build(src, out, os.path.join(HERE, 'spec'), with_twin=False)
    ok = os.path.exists(os.path.join(out, 'dictionary.csv')) and os.path.exists(os.path.join(out, 'tables', 'metrics', 'track_metrics_long.csv'))
    check('a data set with a distant reference only (no soma, no lesion) gives its bundle', ok)
    from ephemeris_nav import core, noise, twin
    ds = core.read_dataset(os.path.join(HERE, 'fixtures', 'analytic', 'direction')); res = core.compute(ds, summaries=False); par = noise.parameters(ds, res['metrology'])
    Q = noise.quality(ds, res, par)
    check('a reference that never moves says nothing of the marking error: every value is unknown, none is recoverable', par['sigma_source'] == twin.NOT_KNOWN and set(Q['recoverable']) == {'unknown'}, str(par))
    # persistent walks marked with an error as large as their steps: their speed is inflated, one more dose inflates it again, and no value is recoverable
    rng = np.random.default_rng(3); a = np.cumsum(0.4 * rng.standard_normal((12, 40)), axis=1); z = np.cumsum(np.stack([np.cos(a), np.sin(a)], 2), axis=1) + 0.8 * rng.standard_normal((12, 40, 2)); d2 = os.path.join(tmp, 'inflated'); shutil.copytree(src, d2); acq(d2, lambda A: A.update(localization_error=0.8))
    ds = core.read_dataset(d2); o = ds['obs'][ds['obs']['role'] == 'tip'].iloc[:1]; ds['obs'] = pd.concat([o.assign(track_id='w%02d' % i, frame=k + 1, x=z[i, k, 0], y=z[i, k, 1]) for i in range(12) for k in range(40)], ignore_index=True)
    ds['tracks'] = pd.concat([ds['tracks'][ds['tracks']['role'] == 'tip'].iloc[:1].assign(track_id='w%02d' % i) for i in range(12)], ignore_index=True)
    res = core.compute(ds, summaries=False); Q = noise.quality(ds, res, noise.parameters(ds, res['metrology'])); q = Q[Q['metric'] == 'n3.mean_speed']; r = Q[Q['metric'] == 'n2.net_displacement']
    check('a speed that the marking error inflates drifts and is not recoverable, while net displacement is', len(q) == 12 and set(q['recoverable']) == {'no'} and not q['undrifted'].any() and (r['recoverable'] == 'yes').sum() >= 6, '%s %s' % (q['recoverable'].tolist(), r['recoverable'].tolist()))
    q = Q[Q['metric'] == 'n2.straightness']
    check('a straightness whose path length is inflated is not recoverable, however little one more dose changes it', len(q) == 12 and set(q['recoverable']) == {'no'} and not any(v is True for v in q['path_recoverable']), str(q['recoverable'].tolist()))
    ds = core.read_dataset(os.path.join(HERE, 'fixtures', 'analytic', 'lattices')); res = core.compute(ds, summaries=False); par = noise.parameters(ds, res['metrology']); seen = twin.observe(ds, dict(sigma=0.3, quantum=noise.quantum(par)))['obs']
    on = {s: core.on_lattice(np.concatenate([g['x'], g['y']]), q_) for q_, s in ((0.2, 'S1'), (0.5, 'S2')) for g in [seen[seen['subject_id'] == s]]}
    check('recordings with different lattices keep each its own in the twin', {k: round(v, 9) for k, v in par.get('quantum_by_subject', {}).items()} == {'S1': 0.2, 'S2': 0.5, 'S3': 0.0, 'S4': 0.2} and all(on.values()) and not core.on_lattice(seen[seen['subject_id'] == 'S3']['x'].to_numpy(), 0.2), str(par))
    from ephemeris_nav import cards
    check('mean squared displacements equal but for rounding give no persistence time', np.isnan(cards.persistence(0.009551368421044433, 0.009551368421044436, 0.0083, 1.0)[0]))
    # generic checks: compare, and the command line of the readers
    from ephemeris_nav import checks
    lt = os.path.join(tmp, 'lt_csv'); res = checks.compare(lt, rt)
    check('compare: the long-table and workbook reads are identical subject by subject (%d)' % res['subjects'], res['identical'] == res['subjects'] > 0, str(res['per_subject'][:1]))
    pert = os.path.join(tmp, 'pert'); shutil.copytree(lt, pert); Op = pd.read_csv(os.path.join(pert, 'observations.csv'), keep_default_na=False, **EXACT); Op.loc[0, 'x'] += 0.5; Op = Op.drop(index=5)
    Op.to_csv(os.path.join(pert, 'observations.csv'), index=False, lineterminator='\n')
    res = checks.compare(pert, rt); bad = [r for r in res['per_subject'] if not r['identical']]
    mn = dict(json.loads(json.dumps(meta)), event=dict(name='wash', reference_role='reference:wash', boundary_policy='exclude_crossing_step'))
    try:
        ingest.read_long_table([p], mn, os.path.join(tmp, 'no_event')); msg = ''
    except (ingest.ReadError, ValueError) as e:
        msg = str(e)
    check('reader stops when no mark has the role of the declared event', 'event: null' in msg, msg)
    check('compare: a moved mark and a missing mark are found and counted', sum(r['only_b'] for r in bad) == 1 and max(r['largest_difference'] for r in bad) >= 0.5, str(bad[:1]))
    import subprocess, yaml
    mf = os.path.join(tmp, 'meta_long.yaml'); yaml.safe_dump(json.loads(json.dumps(meta)), open(mf, 'w', encoding='utf-8', newline='\n'))
    env = dict(os.environ, PYTHONPATH=os.path.join(HERE, 'python'))
    fj = os.path.join(tmp, 'faults.json')
    r = subprocess.run([sys.executable, '-m', 'ephemeris_nav', 'ingest', 'long_table', '--meta', mf, '--out', os.path.join(tmp, 'cli_bad'), '--faults-json', fj, p2], capture_output=True, text=True, env=env, encoding='utf-8', errors='replace')
    F = json.load(open(fj, encoding='utf-8'))['faults'] if os.path.exists(fj) else []
    check('command line: a stopped read writes its faults to --faults-json', r.returncode == 1 and any('not both present' in f for f in F), r.stdout[-300:])
    r = subprocess.run([sys.executable, '-m', 'ephemeris_nav', 'ingest', 'long_table', '--meta', mf, '--out', os.path.join(tmp, 'cli_one'), '--subjects', subs[0], '--faults-json', fj, p],
                       capture_output=True, text=True, env=env, encoding='utf-8', errors='replace')
    one = rd(os.path.join(tmp, 'cli_one'), 'subjects') if r.returncode == 0 else pd.DataFrame()
    check('command line: --subjects reads one subject; an empty fault list is written', len(one) == 1 and json.load(open(fj, encoding='utf-8'))['faults'] == [], r.stdout[-300:])

def main():
    tmp = tempfile.mkdtemp(prefix='nav_input_')
    try:
        print('input contract: canonical tables')
        r, got = rules(DEMO)
        check('the demonstration data set passes', r['status'] == 'pass', ingest.summary(r))
        check('the same tables give the same fingerprint', ingest.validate(DEMO)['canonical_sha256'] == r['canonical_sha256'])
        for i, (rule, f, what) in enumerate(CASES):
            d = copy(tmp, 'c%02d' % i); f(d); rr, g = rules(d)
            ok = rule in g and (rr['status'] == 'fail') == rule.startswith('E')
            check('%s caught: %s' % (rule, what), ok, 'found %s' % sorted(g))
        d = copy(tmp, 'dim3'); f = os.path.join(d, 'acquisition.json'); A = json.load(open(f, encoding='utf-8')); json.dump(dict(A, n_dim=3), open(f, 'w', encoding='utf-8', newline='\n')); rr, g = rules(d)
        check('E01 caught: n_dim 3 and no column z', 'E01' in g and rr['status'] == 'fail', 'found %s' % sorted(g))
        O = rd(d, 'observations'); O['z'] = '0'; wr(d, 'observations', O); rr, g = rules(d)
        check('W12 and W13: neither the direction of z nor its marking error is known', {'W12', 'W13'} <= g and rr['status'] == 'pass', 'found %s' % sorted(g))
        O.loc[7, 'z'] = ''; wr(d, 'observations', O); check('E04 caught: a mark without its z', 'E04' in rules(d)[1])
        acq(d, lambda A: A.update(n_dim=4)); check('E02 caught: four dimensions', 'E02' in rules(d)[1])
        for key, val, say in (('time_unit', 's', '0.0166667'), ('length_unit', 'px', 'pixel size')):
            d = copy(tmp, 'unit_' + key); f = os.path.join(d, 'acquisition.json'); A = json.load(open(f, encoding='utf-8')); json.dump(dict(A, **{key: val}), open(f, 'w', encoding='utf-8', newline='\n')); rr, g = rules(d)
            check('E02 caught: %s %s, with the way to correct it' % (key, val), rr['status'] == 'fail' and any(say in i['detail'] for i in rr['issues'] if i['rule'] == 'E02'), str(rr['issues'][:1]))
        for c in 'tz':
            d = copy(tmp, 'col_' + c); O = rd(d, 'observations'); O[c] = '1.5'; wr(d, 'observations', O); rr, g = rules(d)
            check('E02 caught: a filled column %s that the data set does not declare' % c, 'E02' in g and rr['status'] == 'fail', 'found %s' % sorted(g))
        from ephemeris_nav import core, sbi, twin
        X = pd.DataFrame({'speed|baseline': [1.0, 1.0], 'speed|post': [2.0, np.nan]}, index=['both', 'before only']); Y = pd.DataFrame({'speed|all': [1.0]}, index=['no event'])
        check('inference by simulation: a model with an event needs both epochs', list(sbi._both_epochs(X).index) == ['both'] and not len(sbi._both_epochs(Y)))
        ds = core.read_dataset(DEMO); Q = core.compute(ds, summaries=False)['metrology']; ds['acq']['localization_error'] = 0.2
        check('the declared marking error is used', twin.marking_error(ds, Q)[0] == 0.2)
        ds['acq'].pop('localization_error'); check('a reference whose marks are mostly copied from frame to frame says nothing of the marking error', twin.marking_error(ds, Q) == (0.0, twin.NOT_KNOWN), str(core.reference_marks(Q)))
        rng = np.random.default_rng(11)                                                  # still points and drifting points, marked anew in every frame, wholly or in part
        def marked(sigma, q, anew, drift=0.0):
            c = rng.uniform(0, 50, (60, 1, 2)); z = c + drift * np.arange(80)[None, :, None] + rng.normal(0, sigma, (60, 80, 2)); keep = rng.random((60, 80)) < anew
            for k in range(1, 80):
                z[:, k] = np.where(keep[:, k, None], z[:, k], z[:, k - 1])
            z = np.round(z / q) * q if q else z
            O = pd.DataFrame(dict(track_id=np.repeat(['s%02d' % i for i in range(60)], 80), role='reference:soma', frame=np.tile(np.arange(80), 60), x=z[:, :, 0].ravel(), y=z[:, :, 1].ravel()))
            return pd.DataFrame(core.marks_metrology(O.assign(subject_id='S1'), 'um'))
        bad = []
        for sigma, q, drift in ((0.05, 0.0, 0), (0.3, 0.1, 0), (0.3, 0.3, 0), (0.1, 0.3, 0), (0.05, 0.3, 0), (0.1, 0.3, 0.01), (0.2, 0.142, 0.02)):
            Q = marked(sigma, q, 1.0, drift); e, s = twin.marking_error(dict(acq={}), Q); true = float(np.sqrt(sigma ** 2 + q ** 2 / 12))
            if s == twin.NOT_KNOWN or (q <= sigma and abs(e / true - 1) > 0.1):
                bad.append((sigma, q, drift, e, true))
        check('marks made anew in every frame give their error back, on a lattice, without one, and with drift', not bad, str(bad))
        check('a reference marked anew in half of the frames is left out, on a lattice and without one', all(twin.marking_error(dict(acq={}), marked(s, q, 0.5))[1] == twin.NOT_KNOWN for s, q in ((0.3, 0.1), (0.3, 0.0), (0.2, 0.142))))
        print('input contract: readers')
        files = roundtrip(tmp)
        bad_workbooks(tmp, files)
        long_tables(tmp)
        covered = {c[0] for c in CASES}
        missing = sorted(k for k in ingest.RULES if k not in covered and k not in ('W01', 'W03', 'W12', 'W13'))                 # W12 and W13 above, with z
        check('every rule has a test (W01 and W03 by the demonstration)', not missing, str(missing))
        g = rules(DEMO)[1]; check('W01 and W03 found on the demonstration (gaps, lattice)', {'W01', 'W03'} <= g, str(sorted(g)))
    finally:
        shutil.rmtree(tmp)
    print('input contract: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail)))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
