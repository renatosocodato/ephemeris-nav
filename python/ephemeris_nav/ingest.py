"""Input layer (N0): the validator of the canonical tables and the readers that write them.

The validator applies spec/data_contract.yaml as data: the columns, types, enumerations and keys of every table come from the
contract, and every rule of its `validation` block has an identifier here (RULES). An error stops a run; a warning is reported.
The same input gives the same canonical tables and the same fingerprint (`canonical_sha256`), or an error with a name.

Readers (one per source format) write the canonical tables, the acquisition sidecar with the SHA-256 of every source, and the
provenance of every observation (source file, and sheet and cell). Nothing is guessed: the frame interval, units, dimension and
axis orientation come from a metadata file filled by the person who acquired the data (spec/acquisition_template.yaml), never
from a file name or a header string.

  validate(path)                                   -> report (dict); report['status'] is 'pass' or 'fail'
  read_workbook_single(files, meta, out)           -> report; one workbook per subject, one sheet per unit
  read_workbook_pair(pairs, meta, out)             -> report; a baseline and an injury workbook per subject
  write_workbook_single(dataset, out)              -> files; the inverse of the reader, for the round-trip test
"""
import hashlib, json, math, os, re
import numpy as np
import pandas as pd
import yaml
from . import __version__

from .paths import ROOT as HERE, EXACT, TEXT
CONTRACT = os.path.join(HERE, 'spec', 'data_contract.yaml')
TABLES = ('observations', 'tracks', 'subjects', 'events', 'exclusions')
ROLE = re.compile(r'^(tip|reference:[A-Za-z0-9_]+)$')
PROVENANCE_KINDS = ('empirical', 'hybrid')       # rows of these kinds carry source_file and source_locator; in_silico and
                                                 # re_estimated data sets carry their generator and seed in the sidecar instead
COORD_MAX = 1e8                # um
ACQ_REQUIRED = ('dataset_id', 'frame_interval', 'time_unit', 'frame_interval_source', 'length_unit', 'n_dim', 'axis_orientation',
                'tracking_method', 'causal_use')
ACQ_PROVENANCE = ('source_checksums', 'ingest_version')
MINUTE, MICROMETRE = ('min',), ('um', '\u00b5m', '\u03bcm', 'micrometre', 'micrometer')
LESION_TOL = 1e-6                                # default tolerance for a subject-scope reference read from several units

ORIENTATION = ('into_sample', 'out_of_sample')   # where z grows
PROJECT = 'the source holds a depth (z) and n_dim is 2: declare n_dim: 3 to measure in space, or z: project under acquisition to measure the projection on the plane'

# identifier of every rule; the text is the contract's (spec/data_contract.yaml, validation)
JUMP_RSD = 10.0      # W07: a step beyond median + JUMP_RSD robust SD of all tip steps of the data set
RULES = {
    'E01': 'a required table or column is absent',
    'E02': 'a value does not have the type or one of the values the contract states',
    'E03': 'duplicate key in any table',
    'E04': 'a mark with some of its coordinates and not all of them (x and y; x, y and z with n_dim 3)',
    'E05': 'a track_id in observations absent from tracks, or a subject_id absent from subjects',
    'E06': 'a reference used by an event that is absent from tracks, or an event scope absent from the data',
    'E07': 'frame not an integer, or frames not increasing within a track',
    'E08': 'missing frame_interval, time_unit, length_unit, n_dim or axis_orientation, or another required metadata field',
    'E09': 'a reference of scope subject whose positions differ between units of that subject beyond a stated tolerance',
    'E10': 'an observation disagrees with its track on role, unit or subject',
    'E11': 'an empirical or hybrid row without its source file and locator, or a data set without source checksums',
    'E12': 'an exclusion whose target is absent from the data',
    'W01': 'gaps inside a track (reported as a spectrum, never filled silently)',
    'W02': 'a track with fewer than two observations in an epoch',
    'W03': 'coordinates on a lattice (quantisation step detected)',
    'W04': 'a reference that moves more than a stated jitter',
    'W05': 'frame interval taken from a file name or header rather than from declared metadata',
    'W06': 'a header carries a rate or interval token; it is recorded and never used',
    'W08': 'a field shift: at one frame step the somas of a subject move together, beyond the tip limit of W07, in one direction (the whole field moved; tips move with it)',
    'W07': 'a step of a tip or soma between consecutive frames far beyond the steps of the data set (median + %g robust SD), a possible mis-placed mark' % 10,
    'W09': 'a subject without the event that others have: its whole tracks form the epoch `all`, apart from `baseline` and `post`',
    'W11': 'a subject of the metadata file that no mark names: a label may be misspelled',
    'W10': 'the marking error is neither declared nor told by a reference marked anew in every frame: no value will be called recoverable; declare localization_error',
    'W12': 'n_dim is 3 and z_orientation is not declared: the sign of every handedness assumes right-handed axes',
    'W13': 'n_dim is 3 and the marking error along z is neither declared nor told by a reference that moves along z: that of the plane stands in; declare localization_error_z',
}


def contract():
    return yaml.safe_load(open(CONTRACT, encoding='utf-8'))


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


class Report:
    def __init__(self):
        self.issues = []

    def add(self, rule, table, n, examples=(), detail=''):
        if n:
            self.issues.append(dict(rule=rule, level='error' if rule.startswith('E') else 'warning', text=RULES[rule], table=table,
                                    n=int(n), examples=[str(e) for e in list(examples)[:200 if rule in ('W07', 'W08') else 5]], detail=detail))   # W07 lists every step to review

    def errors(self):
        return [i for i in self.issues if i['level'] == 'error']


# ---- validator -------------------------------------------------------------------------------------------------------------
def _read_tables(path, R):
    T = {}
    for t in TABLES:
        p = os.path.join(path, t + '.csv')
        if os.path.exists(p):
            T[t] = pd.read_csv(p, dtype=str, keep_default_na=False)
        elif t in ('observations', 'tracks', 'subjects'):
            R.add('E01', t, 1, [t + '.csv'], 'required table')
    p = os.path.join(path, 'acquisition.json')
    if os.path.exists(p):
        T['acquisition'] = json.load(open(p, encoding='utf-8'))
    else:
        R.add('E01', 'acquisition', 1, ['acquisition.json'], 'required sidecar'); T['acquisition'] = {}
    return T


def _is_int(s):
    return s.str.fullmatch(r'-?\d+')


def _is_float(s):
    return pd.Series(np.isfinite(pd.to_numeric(s, errors='coerce').to_numpy(float)), index=s.index)


def _columns(T, C, R):
    """Required columns, types and enumerations, from the contract."""
    for t in TABLES:
        if t not in T:
            continue
        d = T[t]; spec = C['tables'][t]['columns']
        kinds = d['data_kind'] if 'data_kind' in d else pd.Series('', index=d.index)
        for c in spec:
            name = c['name']
            if c.get('repeated'):
                continue
            if name not in d.columns:
                if name in ('source_file', 'source_locator'):
                    if kinds.isin(PROVENANCE_KINDS).any():
                        R.add('E11', t, int(kinds.isin(PROVENANCE_KINDS).sum()), [name], 'column absent')
                elif c['required']:
                    R.add('E01', t, 1, [name], 'required column')
                continue
            v = d[name]; filled = v != ''
            if c['required'] and name not in ('source_file', 'source_locator', 'unit_id'):
                R.add('E02', t, int((~filled).sum()), d.index[~filled][:5] + 2, '%s empty' % name)
            if name in ('source_file', 'source_locator'):
                need = kinds.isin(PROVENANCE_KINDS) & ~filled
                R.add('E11', t, int(need.sum()), d.index[need][:5] + 2, '%s empty on an empirical or hybrid row' % name)
            ty = c['type']
            if ty == 'int':
                bad = filled & ~_is_int(v)
                R.add('E07' if name in ('frame', 'frame0', 'frame1') else 'E02', t, int(bad.sum()), v[bad][:5], '%s not an integer' % name)
            elif ty == 'float':
                bad = filled & ~_is_float(v)
                R.add('E02', t, int(bad.sum()), v[bad][:5], '%s not a finite number' % name)
            elif ty == 'enum':
                vals = c['values']
                ok = v.str.match(ROLE) if name == 'role' else v.isin(vals)
                bad = filled & ~ok
                R.add('E02', t, int(bad.sum()), v[bad].unique()[:5], '%s not one of %s' % (name, vals))
        key = [k for k in C['tables'][t]['key'] if k in d.columns]
        if key:
            dup = d.duplicated(key, keep=False)
            if dup.any():
                R.add('E03', t, int(dup.sum()), ['|'.join(map(str, k)) for k in d.loc[dup, key].drop_duplicates().itertuples(index=False)][:5], 'key %s' % key)


def _units(A, R):
    """The engine's constants (grid, bins, windows, priors, reference tables) are stated in um and min: other units would be compared with them silently."""
    t, l = str(A.get('time_unit') or ''), str(A.get('length_unit') or '')
    if t and t not in MINUTE:
        f = {'s': 1 / 60, 'sec': 1 / 60, 'ms': 1 / 60000, 'h': 60.0}.get(t)
        try:
            to = 'frame_interval: %.6g with time_unit: min' % (float(A['frame_interval']) * f)
        except (TypeError, ValueError, KeyError):
            to = 'the frame interval in minutes, with time_unit: min'
        R.add('E02', 'acquisition', 1, [t], 'time_unit must be min; write %s' % to)
    if l and l not in MICROMETRE:
        f = {'nm': '0.001', 'mm': '1000', 'cm': '10000', 'm': '1000000'}.get(l, 'the micrometres in one unit (for pixels, the pixel size)')
        R.add('E02', 'acquisition', 1, [l], 'length_unit must be um; multiply the coordinates by %s and write length_unit: um' % f)


def _acquisition(A, kinds, R):
    miss = [k for k in ACQ_REQUIRED if k not in A or A[k] in ('', None)]
    R.add('E08', 'acquisition', len(miss), miss)
    if any(k in PROVENANCE_KINDS for k in kinds):
        m2 = [k for k in ACQ_PROVENANCE if not A.get(k)]
        R.add('E11', 'acquisition', len(m2), m2, 'an empirical or hybrid data set records the checksum of every source and the reader')
    elif kinds and not (A.get('seed') is not None or A.get('generator')):
        R.add('E11', 'acquisition', 1, ['seed or generator'], 'a generated data set records its generator or seed')
    try:
        if 'frame_interval' in A and not (float(A['frame_interval']) > 0):
            R.add('E08', 'acquisition', 1, [A['frame_interval']], 'frame_interval must be positive')
        elif isinstance(A.get('frame_interval'), str) and A['frame_interval'].strip():
            R.add('E02', 'acquisition', 1, [A['frame_interval']], 'frame_interval is written as text; write the number without quotes')
    except (TypeError, ValueError):
        R.add('E08', 'acquisition', 1, [A['frame_interval']], 'frame_interval not a number')
    if A.get('n_dim') not in (2, '2', 3, None):
        R.add('E02', 'acquisition', 1, [A.get('n_dim')], 'n_dim must be 2 or 3')
    if A.get('z_orientation') not in ORIENTATION + (None, ''):
        R.add('E02', 'acquisition', 1, [A.get('z_orientation')], 'z_orientation must be into_sample or out_of_sample')
    R.add('W12', 'acquisition', int(A.get('n_dim') == 3 and A.get('z_orientation') in (None, '')))
    _units(A, R)
    if A.get('axis_orientation') not in ('y_down', 'y_up', None):
        R.add('E02', 'acquisition', 1, [A.get('axis_orientation')], 'axis_orientation must be y_down or y_up')
    # W05: the declared interval equals the one a header token implies (the value was taken from the header)
    try:
        fi = float(A.get('frame_interval')); unit = {'s': 1.0, 'sec': 1.0, 'min': 60.0, 'h': 3600.0}.get(str(A.get('time_unit', '')).lower())
    except (TypeError, ValueError):
        fi, unit = None, None
    for tok in A.get('header_rate_tokens') or []:
        m = re.match(r'(\d+)p?(\d*)\s*hz', tok.lower())
        if m and fi and unit:
            hz = float(m.group(1) + ('.' + m.group(2) if m.group(2) else ''))
            implied = (1.0 / hz) / unit
            if abs(fi - implied) <= 0.02 * implied:
                R.add('W05', 'acquisition', 1, ['%s implies %.4g %s' % (tok, implied, A.get('time_unit'))])


def _axes(T):
    """The coordinate columns of a data set: with z only when n_dim is 3."""
    return ['x', 'y', 'z'] if T['acquisition'].get('n_dim') == 3 and 'z' in T['observations'] else ['x', 'y']


def _length(D):
    """Length of the vectors in the rows of a table of two or three columns."""
    n = np.hypot(D.iloc[:, 0], D.iloc[:, 1])
    return n if D.shape[1] == 2 else np.hypot(n, D.iloc[:, 2])


def _relations(T, R, tol):
    O = T['observations']; K = T['tracks']; S = T['subjects']
    if not {'track_id', 'subject_id', 'x', 'y', 'frame'} <= set(O.columns):
        return None
    AX = _axes(T); has = np.column_stack([O[c].astype(str).str.strip() != '' for c in AX]); part = has.any(axis=1) & ~has.all(axis=1)
    R.add('E04', 'observations', int(part.sum()), O.loc[part, 'track_id'].unique())
    if 'track_id' in K:
        miss = ~O['track_id'].isin(K['track_id'])
        R.add('E05', 'observations', int(miss.sum()), O.loc[miss, 'track_id'].unique(), 'track_id absent from tracks')
    if 'subject_id' in S:
        miss = ~O['subject_id'].isin(S['subject_id'])
        R.add('E05', 'observations', int(miss.sum()), O.loc[miss, 'subject_id'].unique(), 'subject_id absent from subjects')
        if 'subject_id' in K:
            miss = ~K['subject_id'].isin(S['subject_id'])
            R.add('E05', 'tracks', int(miss.sum()), K.loc[miss, 'subject_id'].unique(), 'subject_id absent from subjects')
    if {'track_id', 'role', 'unit_id', 'subject_id'} <= set(K.columns) and {'role', 'unit_id'} <= set(O.columns):
        m = O[['track_id', 'role', 'unit_id', 'subject_id']].merge(K[['track_id', 'role', 'unit_id', 'subject_id']].drop_duplicates('track_id'), on='track_id', suffixes=('', '_t'))
        bad = (m['role'] != m['role_t']) | (m['unit_id'] != m['unit_id_t']) | (m['subject_id'] != m['subject_id_t'])
        R.add('E10', 'observations', int(bad.sum()), m.loc[bad, 'track_id'].unique())
        t = K[K['role'] == 'tip']; n = t.groupby('unit_id')['subject_id'].nunique(); n = n[n > 1]
        R.add('E02', 'tracks', len(n), [u or '(blank)' for u in n.index], 'a unit_id with tips of more than one subject: a unit (a cell) belongs to one subject, so its name must differ between subjects')
    O = O[_is_int(O['frame']) & np.logical_and.reduce([_is_float(O[c]) for c in AX])].copy()
    O['frame'] = O['frame'].astype(int)
    for c in AX:
        O[c] = O[c].astype(float)
    far = (O[AX].abs() > COORD_MAX).any(axis=1)
    R.add('E02', 'observations', int(far.sum()), O.loc[far, 'track_id'].unique(), 'a coordinate beyond %g um (100 metres): check the pixel size and the unit' % COORD_MAX)
    inc = O.groupby('track_id', sort=False)['frame'].apply(lambda f: bool(np.all(np.diff(f.to_numpy()) > 0)))
    R.add('E07', 'observations', int((~inc).sum()), inc.index[~inc], 'frames not increasing in file order within a track')
    if 'events' in T and len(T['events']):
        E = T['events']
        if 'reference_track_id' in E:
            ref = E['reference_track_id']; miss = (ref != '') & ~ref.isin(K.get('track_id', pd.Series(dtype=str)))
            R.add('E06', 'events', int(miss.sum()), ref[miss])
        if {'scope', 'scope_id'} <= set(E.columns):
            known = dict(subject=set(S.get('subject_id', [])), unit=set(K.get('unit_id', [])), dataset={T['acquisition'].get('dataset_id', '')})
            miss = E.apply(lambda r: r['scope'] in known and r['scope_id'] not in known[r['scope']], axis=1)
            R.add('E06', 'events', int(miss.sum()), E.loc[miss, 'scope_id'], 'event scope absent from the data')
    if 'exclusions' in T and len(T['exclusions']):
        X = T['exclusions']
        pool = dict(subject=set(S.get('subject_id', [])), unit=set(K.get('unit_id', [])), track=set(K.get('track_id', [])), frame_range=set(K.get('track_id', [])))
        miss = X.apply(lambda r: r.get('target_id', '') not in pool.get(r.get('level', ''), set()), axis=1)
        R.add('E12', 'exclusions', int(miss.sum()), X.loc[miss, 'target_id'] if 'target_id' in X else [])
    # a subject-scope reference held by several tracks of one subject must agree frame by frame
    if {'scope', 'role'} <= set(K.columns):
        sr = K[(K['scope'] == 'subject') & K['role'].str.startswith('reference:')]
        for (sub, role), g in sr.groupby(['subject_id', 'role']):
            if len(g) < 2:
                continue
            P = O[O['track_id'].isin(g['track_id'])].groupby('frame')[AX].agg(lambda v: v.max() - v.min())
            d = _length(P[AX]); bad = d > tol
            R.add('E09', 'observations', int(bad.sum()), ['%s %s frame %d' % (sub, role, f) for f in P.index[bad][:5]], 'largest spread %.6g' % float(d.max()))
    return O


def _epochs(O, T):
    """Epoch of each observation: before and from the first frame of the subject's (or unit's) event."""
    ep = pd.Series('all', index=O.index)
    if 'events' in T and len(T['events']) and {'scope', 'scope_id', 'frame'} <= set(T['events'].columns):
        E = T['events'][_is_int(T['events']['frame'])]
        for _, e in E.iterrows():
            col = 'subject_id' if e['scope'] == 'subject' else ('unit_id' if e['scope'] == 'unit' else None)
            sel = O[col] == e['scope_id'] if col else pd.Series(True, index=O.index)
            ep[sel] = np.where(O.loc[sel, 'frame'] >= int(e['frame']), 'post', 'baseline')
    return ep


def _warnings(O, T, R):
    A = T['acquisition']; tips = O[O['role'] == 'tip']; AX = _axes(T)
    if 'events' in T and len(T['events']):
        sc = set(T['events']['scope_id']); own = O.groupby('subject_id')['unit_id'].agg(set); lone = [s for s, u in own.items() if s not in sc and not (u & sc)]
        R.add('W09', 'subjects', len(lone), lone)
    span = tips.groupby('track_id')['frame'].agg(['min', 'max', 'size']); gaps = (span['max'] - span['min'] + 1) - span['size']
    spec = {}
    for tid, g in tips.groupby('track_id'):
        for d in np.diff(g['frame'].to_numpy()):
            if d > 1:
                spec[int(d - 1)] = spec.get(int(d - 1), 0) + 1
    R.add('W01', 'observations', int((gaps > 0).sum()), gaps.index[gaps > 0], 'gap spectrum (missing frames: count) %s' % json.dumps(dict(sorted(spec.items()))))
    ep = _epochs(tips, T); c = tips.assign(epoch=ep).groupby(['track_id', 'epoch']).size(); short = c[c < 2]
    R.add('W02', 'observations', len(short), ['%s %s' % k for k in short.index])
    from . import core
    Q = pd.DataFrame(core.marks_metrology(O, A.get('length_unit', ''))); lat = core.recording_lattices(Q); several = len(set(lat.values())) > 1
    if several:                                       # recordings at different magnifications: each is judged on its own lattice
        R.add('W03', 'observations', sum(v > 0 for v in lat.values()), ['%s: %s' % (s, 'step %.6g %s' % (v, A.get('length_unit', '')) if v > 0 else 'no lattice') for s, v in sorted(lat.items())], 'the recordings have different lattices; each is treated with its own')
    v = np.concatenate([O['x'].to_numpy(), O['y'].to_numpy()]); u = np.unique(np.round(v, 9)); q = np.nan
    if len(u) > 10:
        d = np.diff(u); d = d[d > 1e-9]
        if len(d):
            q = float(np.median(np.sort(d)[:max(1, len(d) // 20)]))
            share = float(np.mean(np.abs(v / q - np.round(v / q)) < 1e-3)) if q > 0 else 0.0
            if share > 0.95 and q > 1e-6 and not several:
                R.add('W03', 'observations', 1, ['step %.6g %s' % (q, A.get('length_unit', ''))], 'share on the lattice %.3f' % share)
    jit = A.get('reference_jitter')
    if jit not in (None, ''):
        refs = O[O['role'].str.startswith('reference:')]
        mv = refs.groupby('track_id')[AX].apply(lambda g: float(_length(g - g.iloc[0]).max()))
        bad = mv[mv > float(jit)]
        R.add('W04', 'observations', len(bad), ['%s %.4g' % kv for kv in bad.items()])
    if A.get('localization_error') is None and A.get('marking_error') is None:             # W10: marks copied from frame to frame say nothing of the error
        M = core.reference_marks(Q)
        if not any(m['usable'] for m in M.values()):
            R.add('W10', 'observations', 1, ['%s: %.0f%% of steps are zero, %s' % (r, 100 * m['unmoved'], 'it never moves' if not m['rms'] > 0 else '%.0f%% expected of independent marks' % (100 * m['chance'])) for r, m in sorted(M.items())] or ['no reference'])
    if len(AX) == 3 and A.get('localization_error_z') in (None, ''):                       # W13
        zs = Q[Q['quantity'] == 'n0.reference_jitter.rms_step_z']; use = {r for r, m in core.reference_marks(Q).items() if m['usable']}
        R.add('W13', 'observations', int(not any(r in use and v > 0 for r, v in zip(zs['reference'], zs['value']))))
    tok = A.get('header_rate_tokens') or []
    R.add('W06', 'acquisition', len(tok), tok)
    jumps, notes, tip_lim = [], [], None              # W07: steps between consecutive frames, judged within each role (tip, soma)
    for role in ('tip', 'reference:soma'):
        st = []
        for tid, g in O[O['role'] == role].sort_values('frame', kind='stable').groupby('track_id', sort=False):
            f = g['frame'].to_numpy(); ok = np.diff(f) == 1
            L = _length(g[AX].diff().iloc[1:]).to_numpy()[ok]
            loc = g['source_locator'].to_numpy()[1:][ok] if 'source_locator' in g else [''] * int(ok.sum())
            st += [(tid, int(a), float(b), str(c)) for a, b, c in zip(f[:-1][ok], L, loc)]
        if len(st) < 20:
            continue
        L = np.array([s[2] for s in st]); med = float(np.median(L)); rsd = 1.4826 * float(np.median(np.abs(L - med)))
        if rsd > 0:
            lim = med + JUMP_RSD * rsd
            notes.append('%s limit %.4g %s (median %.4g + %g robust SD %.4g)' % (role.split(':')[-1], lim, A.get('length_unit', ''), med, JUMP_RSD, rsd))
        elif tip_lim is not None:        # a reference that mostly stays put has no spread of its own: judged by the tip limit
            lim = tip_lim; notes.append('%s judged by the tip limit (its steps are mostly zero)' % role.split(':')[-1])
        else:
            continue
        if role == 'tip':
            tip_lim = lim
        jumps += [s for s in st if s[2] > lim]
    shifts = []                                       # W08: somas of a subject that jump together, in one direction
    if tip_lim is not None:
        so = O[O['role'] == 'reference:soma'][['subject_id', 'unit_id', 'frame'] + AX]
        nx = so.assign(frame=so['frame'] - 1)
        dd = so.merge(nx, on=['subject_id', 'unit_id', 'frame'], suffixes=('', '_1'))
        dA = ['d' + c for c in AX]
        for c in AX:
            dd['d' + c] = dd[c + '_1'] - dd[c]
        dd['L'] = _length(dd[dA])
        ev = {}
        if 'events' in T and len(T['events']):
            ev = dict(zip(T['events']['scope_id'], pd.to_numeric(T['events']['frame'], errors='coerce')))
        for (s, f), g in dd.groupby(['subject_id', 'frame']):
            big = g[g['L'] > tip_lim]
            if len(big) >= 2 and len(big) >= len(g) / 2:
                u = big[dA].to_numpy() / big['L'].to_numpy()[:, None]
                if math.hypot(*u.mean(axis=0)) >= 0.9:
                    shifts.append('%s frame %d to %d: %d of %d somas, median shift (%s) %s%s' % (
                        s, f, f + 1, len(big), len(g), ', '.join('%.3g' % big[c].median() for c in dA), A.get('length_unit', ''),
                        ' (the step crossing the event, outside both epochs)' if ev.get(s) == f + 1 else ''))
        R.add('W08', 'observations', len(shifts), shifts)
    if notes:
        R.add('W07', 'observations', len(jumps), ['%s frame %d to %d: %.4g %s%s' % (t, f, f + 1, l, A.get('length_unit', ''), (' (%s)' % c) if c else '')
                                                   for t, f, l, c in sorted(jumps, key=lambda s: -s[2])], '; '.join(notes))
    return dict(gap_spectrum=dict(sorted(spec.items())), lattice_step=q, jumps=len(jumps))


def fingerprint(path):
    """SHA-256 of the canonical tables, read as text in a fixed order: the same tables give the same value on any machine and with any
    version of the reader (`ingest_version` stays in acquisition.json and out of the fingerprint)."""
    bare = lambda v: {k: bare(x) for k, x in v.items() if k != 'ingest_version'} if isinstance(v, dict) else [bare(x) for x in v] if isinstance(v, list) else v
    h = hashlib.sha256()
    for t in TABLES:
        p = os.path.join(path, t + '.csv')
        if os.path.exists(p):
            h.update(t.encode()); h.update(open(p, 'rb').read().replace(b'\r\n', b'\n'))
    p = os.path.join(path, 'acquisition.json')
    if os.path.exists(p):
        h.update(json.dumps(bare(json.load(open(p, encoding='utf-8'))), sort_keys=True).encode())
    return h.hexdigest()


def validate(path, tol=None):
    """Check a directory of canonical tables against the contract. Returns a report (dict): status is pass or fail, issues lists each
    rule broken with its table, count and first rows, canonical_sha256 is the fingerprint of the tables. tol is the largest allowed movement of a fixed reference."""
    R = Report(); C = contract(); T = _read_tables(path, R)
    if 'observations' in T and 'tracks' in T and 'subjects' in T:
        _columns(T, C, R)
        kinds = sorted(set(T['observations'].get('data_kind', pd.Series(dtype=str))) - {''})
        _acquisition(T['acquisition'], kinds, R)
        three = T['acquisition'].get('n_dim') == 3
        if three:
            R.add('E01', 'observations', int('z' not in T['observations'].columns), ['z'], 'n_dim is 3: every mark needs its z')
        for c, what in (('t', 'irregular time stamps are not read: the frame interval must be constant'), ('z', 'z is filled and n_dim is 2: declare n_dim 3, or leave z out')):
            if not (c == 'z' and three) and c in T['observations'].columns:
                full = T['observations'][c].astype(str).str.strip() != ''
                R.add('E02', 'observations', int(full.sum()), T['observations'].index[full][:5] + 2, 'column %s: %s' % (c, what))
        groups = _factor(T['subjects'], R)
        for m in _numbers(T['acquisition']) + _contrast_faults(T['acquisition'].get('contrasts'), groups):
            R.add('E02', 'acquisition', 1, [], m)
        if {'role', 'track_id', 'frame'} <= set(T['observations'].columns):
            R.add('E02', 'observations', int(bool(_nothing(T['observations']))), [], _nothing(T['observations']))
        lone = T['acquisition'].get('subjects_without_marks') or []; R.add('W11', 'subjects', len(lone), lone)
        rt = T['acquisition'].get('reference_tolerance'); tol = (float(rt) if _number(rt) else LESION_TOL) if tol is None else tol
        O = _relations(T, R, tol)
        extra = _warnings(O, T, R) if O is not None and not R.errors() else {}
        counts = dict(observations=len(T['observations']), tracks=len(T['tracks']), subjects=len(T['subjects']),
                      events=len(T.get('events', [])), exclusions=len(T.get('exclusions', [])), data_kind=kinds)
    else:
        extra, counts = {}, {}
    rep = dict(status='fail' if R.errors() else 'pass', dataset=os.path.basename(os.path.abspath(path)), contract_version=C['version'], navigator=__version__,
               n_errors=len(R.errors()), n_warnings=len(R.issues) - len(R.errors()), issues=R.issues, counts=counts,
               canonical_sha256=fingerprint(path), **extra)
    return rep


def summary(rep):
    """The report of validate as text."""
    lines = ['validation: %s  (%d errors, %d warnings)  canonical sha256 %s' % (rep['status'].upper(), rep['n_errors'], rep['n_warnings'], rep['canonical_sha256'][:16])]
    for i in rep['issues']:
        lines.append('  %s %s [%s] n=%d  %s%s' % (i['rule'], i['level'], i['table'], i['n'], i['text'], ('; ' + i['detail']) if i['detail'] else ''))
        if i['examples']:
            lines.append('      e.g. ' + ', '.join(i['examples'][:5]) + (' (%d listed in the report)' % len(i['examples']) if len(i['examples']) > 5 else ''))
    return '\n'.join(lines)


def _number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def _numbers(A):
    """Optional fields of the acquisition that must be a number of zero or more when they are given."""
    return ['%s must be a number of zero or more, not %r' % (k, A[k]) for k in ('localization_error', 'localization_error_z', 'marking_error', 'reference_jitter', 'reference_tolerance', 'response_min_rate', 'response_near_radius')
            if A.get(k) not in (None, '') and not (_number(A[k]) and A[k] >= 0)]


def _factor(S, R):
    """The groups, from the first factor of the subjects table; every subject must have one."""
    f = [c for c in S.columns if c not in ('dataset_id', 'subject_id')]
    if not f:
        R.add('E01', 'subjects', 1, ['group'], 'no factor: a column after subject_id gives the group of each subject'); return []
    S = S.assign(**{f[0]: S[f[0]].map(lambda v: '' if pd.isna(v) else str(v).strip())}); none = S[f[0]] == ''
    R.add('E02', 'subjects', int(none.sum()), S.loc[none, 'subject_id'] if 'subject_id' in S else [], '%s empty: every subject needs a group' % f[0])
    return list(dict.fromkeys(S[f[0]].astype(str)))


def _nothing(O):
    """Why these marks hold nothing to measure, or an empty text: a step needs a tip marked in two frames in a row."""
    t = O[O['role'] == 'tip']
    if not len(t):
        return 'no track has the role tip: there is nothing to measure'
    f = pd.to_numeric(t['frame'], errors='coerce'); k = pd.DataFrame(dict(t=t['track_id'].to_numpy(), f=f.to_numpy())).dropna().sort_values(['t', 'f'])
    return '' if ((k['f'].diff() == 1) & (k['t'] == k['t'].shift())).any() else 'no tip is marked in two frames in a row: there is no step to measure'


def _contrast_faults(C, groups):
    if C in (None, '') or not groups:
        return []
    if not isinstance(C, list) or not all(isinstance(c, dict) for c in C):
        return ['contrasts must be a list such as [{first: wt, second: ko}]']
    from . import core
    try:
        core.check_contrasts(C, groups)
    except ValueError as e:
        return [str(e)]
    return []


# ---- metadata --------------------------------------------------------------------------------------------------------------
def load_meta(path):
    """The acquisition metadata filled once per data set (spec/acquisition_template.yaml). Every required field is declared."""
    try:
        with open(path, encoding='utf-8-sig') as f:
            return check_meta(yaml.safe_load(f))
    except (yaml.YAMLError, UnicodeDecodeError) as e:
        raise ValueError('%s is not a metadata file in YAML and UTF-8: %s' % (path, e)) from None


def _meta(meta):
    return load_meta(meta) if isinstance(meta, (str, os.PathLike)) else check_meta(meta)


def _paths(files, end=()):
    """The source files in order, without the lock files that Excel leaves beside an open workbook."""
    files = [files] if isinstance(files, (str, os.PathLike)) else list(files); files = sorted(os.fspath(p) for p in files)
    files = [p for p in files if not os.path.basename(p).startswith('~$')]
    bad = [p for p in files if end and not p.lower().endswith(end)]
    if bad or not files:
        raise ReadError('\n'.join('%s is not a workbook (%s)' % (os.path.basename(p), ', '.join(end)) for p in bad) or 'no source file')
    return files


def _open_workbook(p):
    import openpyxl, zipfile
    from openpyxl.utils.exceptions import InvalidFileException
    try:
        return openpyxl.load_workbook(p, read_only=True, data_only=True)
    except (zipfile.BadZipFile, InvalidFileException, KeyError) as e:
        raise ReadError('%s cannot be opened as an Excel workbook: %s' % (os.path.basename(p), e)) from None


def check_meta(M):
    """The metadata with every name as text (YAML reads 1 as a number), or a ValueError that says what is missing or has the wrong form."""
    if not isinstance(M, dict) or not isinstance(M.get('acquisition'), dict):
        raise ValueError('the metadata file has no section `acquisition`; start from spec/acquisition_template.yaml')
    A = M['acquisition']; miss = [k for k in ACQ_REQUIRED if A.get(k) in (None, '')]
    if miss:
        raise ValueError('the metadata file lacks %s: nothing is guessed' % ', '.join(miss))
    M = dict(M); wrong = _numbers(A)
    if not (_number(A['frame_interval']) and A['frame_interval'] > 0):
        wrong.append('frame_interval must be a positive number, not %r' % (A['frame_interval'],))
    if A['n_dim'] not in (2, '2', 3):
        wrong.append('n_dim must be 2 or 3, not %r' % (A['n_dim'],))
    if A.get('z') not in (None, '') and (A['z'] != 'project' or A['n_dim'] == 3):
        wrong.append('z is absent, or project when the source holds z and n_dim is 2')
    if A.get('z_orientation') not in ORIENTATION + (None, ''):
        wrong.append('z_orientation must be into_sample or out_of_sample, not %r' % (A['z_orientation'],))
    for k in ('subjects', 'labels', 'long_table', 'event', 'imagej'):
        if M.get(k) in (None, '', []):
            M.pop(k, None)
        elif not isinstance(M[k], dict):
            wrong.append('`%s` must hold names and values, not %r' % (k, M[k])); M.pop(k)
    for k, need in (('subjects', ()), ('labels', ('role', 'scope'))):
        for n, v in (M.get(k) or {}).items():
            if not isinstance(v, dict) or not v or any(v.get(x) in (None, '') for x in need):
                wrong.append('%s: %s needs %s' % (k, n, ' and '.join(need) if need else 'its factors, for example {group: wt}'))
            elif need and not (ROLE.match(str(v['role'])) and v['scope'] in ('track', 'unit', 'subject')):
                wrong.append('labels: %s: the role is tip or reference:<name>, and the scope track, unit or subject' % n)
        if k in M:
            M[k] = {str(n).strip(): v for n, v in M[k].items()}
    if 'event' in M and any(M['event'].get(k) in (None, '') for k in ('name', 'reference_role', 'boundary_policy')):
        wrong.append('event needs name, reference_role and boundary_policy; when nothing happened, write `event: null`')
    if 'long_table' in M:
        T = M['long_table'] = dict(M['long_table'])
        for k in ('columns', 'subject_map'):
            if T.get(k) and not isinstance(T[k], dict):
                wrong.append('long_table: %s must hold names and values' % k); T.pop(k)
        if T.get('subject_map'):
            T['subject_map'] = {str(a).strip(): str(b).strip() for a, b in T['subject_map'].items()}
        if T.get('include_subjects') is not None:
            v = T['include_subjects']; T['include_subjects'] = [str(x).strip() for x in (v if isinstance(v, (list, tuple, set)) else [v])]
    if wrong:
        raise ValueError('the metadata file: ' + '; '.join(wrong))
    return M


RATE_TOKEN = re.compile(r'(\d+p?\d*\s*hz|\d+(\.\d+)?\s*(fps|s/frame|sec/frame|min/frame))', re.I)


def _labels(M):
    L = {'cell center': ('reference:soma', 'unit'), 'laser injury center': ('reference:lesion', 'subject')}
    for k, v in (M.get('labels') or {}).items():
        L[str(k).strip().lower()] = (v['role'], v['scope'])
    return L


def _role_of(label, L):
    k = label.strip().lower()
    if k in L:
        return L[k]
    if re.fullmatch(r'protrusion\s*\d+', k):
        return ('tip', 'track')
    return None


def _col(c):
    s = ''
    c += 1
    while c:
        c, r = divmod(c - 1, 26); s = chr(65 + r) + s
    return s


class ReadError(ValueError):
    pass


def _corrections(M, fname, sheet):
    """Source corrections declared in the metadata for this file and sheet: ({row: correction}, {(row, column label): correction}).

    `row` names one row; `row` with `to_row` names an inclusive range (used with `shift_frames`, a numbering slip).
    `column` (a label of row 2) restricts a correction to one mark: `drop` removes that mark only, `split` starts a new track
    for that label from this row on (two objects under one label)."""
    out, col = {}, {}
    for c in M.get('source_corrections') or []:
        if c.get('file') == fname and c.get('sheet', '*') in ('*', sheet):
            for k in ('row', 'action', 'rule', 'decided_by'):
                if c.get(k) in (None, ''):
                    raise ValueError('source correction %r lacks %s' % (c, k))
            r0 = int(c['row']); r1 = int(c.get('to_row', r0))
            if r1 < r0:
                raise ValueError('source correction %r: to_row precedes row' % (c,))
            if c.get('column') not in (None, ''):
                if c['action'] not in ('drop', 'split') or 'to_row' in c:
                    raise ValueError('source correction %r: a correction of one column is drop or split, on one row' % (c,))
                key = (r0, str(c['column']).strip())
                if key in col:
                    raise ValueError('source correction %r: row %d, column %r already corrected' % (c, r0, key[1]))
                col[key] = c; continue
            if c['action'] == 'split':
                raise ValueError('source correction %r: split needs a column' % (c,))
            for r in range(r0, r1 + 1):
                if r in out:
                    raise ValueError('source correction %r: row %d already corrected' % (c, r))
                out[r] = c
    return out, col


def _sheet(ws, fname, sheet, subject, L, problems, M=None, applied=None):
    """One sheet of the single-workbook layout -> rows (subject, unit, track, role, scope, label, frame, x, y, locator). With a column z after every y the marks
    come in threes; z is read with n_dim 3 and left out with n_dim 2 only when the metadata declares z: project.

    A declared source correction (metadata `source_corrections`) drops a row, sets its frame, or shifts the frames of a range of rows;
    one restricted to a column drops one mark or splits one track in two; each correction is recorded with the frame found and used."""
    rows = list(ws.iter_rows(values_only=True)); corr, ccorr = _corrections(M or {}, fname, sheet); split = {}; cseen = set()
    if len(rows) < 4:
        problems.append('%s!%s: fewer than four rows' % (fname, sheet)); return [], '', []
    h1, h2, h3 = rows[0], rows[1], rows[2]
    session = str(h1[0] or '').strip()
    if str(h3[0] or '').strip().lower() not in ('frames', 'frame'):
        problems.append('%s!%s A3: frame column not named (found %r)' % (fname, sheet, h3[0]))
    A = (M or {}).get('acquisition') or {}; three = A.get('n_dim') == 3; deep = any(str(v or '').strip().lower() == 'z' for v in h3); wide = 3 if three or deep else 2; need = ('x', 'y', 'z')[:wide]
    if deep and not three and A.get('z') != 'project':
        problems.append('%s!%s: %s' % (fname, sheet, PROJECT)); return [], session, []
    pairs = []
    for c in range(1, len(h2), wide):
        lab = h2[c]
        if lab is None or str(lab).strip() == '':
            if any(r[j] is not None for j in range(c, min(c + wide, max(len(h2), c + 1))) for r in rows[3:] if j < len(r)):
                problems.append('%s!%s %s2: values under an unnamed column' % (fname, sheet, _col(c)))
            continue
        lab = str(lab).strip(); rs = _role_of(lab, L)
        if rs is None:
            problems.append('%s!%s %s2: label %r has no role (add it to labels in the metadata file)' % (fname, sheet, _col(c), lab)); continue
        got = (str(h3[c] or '').strip().lower(),) + tuple(str(h3[j] if j < len(h3) else '').strip().lower() for j in range(c + 1, c + wide))
        if got != need:
            problems.append('%s!%s %s3: expected %s under %r (found %s)' % (fname, sheet, _col(c), ', '.join(need), lab, ', '.join(map(repr, got))))
        pairs.append((c, lab, rs))
    out = []; frames = []
    for i, r in enumerate(rows[3:], start=4):
        if all(v is None for v in r):
            continue
        f = r[0]
        if i in corr:
            c = corr[i]
            if applied is not None:
                applied.append(dict(file=fname, sheet=sheet, row=i, frame_found=f, action=c['action'], rule=c['rule'], decided_by=c['decided_by']))
            if c['action'] == 'drop':
                continue
            if isinstance(c['action'], dict) and 'set_frame' in c['action'] and 'to_row' not in c:
                f = int(c['action']['set_frame'])
            elif isinstance(c['action'], dict) and 'shift_frames' in c['action'] and isinstance(f, (int, float)) and float(f).is_integer():
                f = int(f) + int(c['action']['shift_frames'])
            else:
                raise ValueError('source correction action must be drop, {set_frame: <frame>} (one row) or {shift_frames: <n>}: %r' % c)
            if applied is not None:
                applied[-1]['frame_used'] = f
        if not (isinstance(f, (int, float)) and float(f).is_integer()):
            problems.append('%s!%s A%d: frame %r is not an integer' % (fname, sheet, i, f)); continue
        f = int(f); frames.append((f, i))
        for c, lab, (role, scope) in pairs:
            v = [r[j] if j < len(r) else None for j in range(c, c + (3 if three else 2))]
            cc = ccorr.get((i, lab))
            if cc is not None:
                cseen.add((i, lab))
                if applied is not None:
                    applied.append(dict(file=fname, sheet=sheet, row=i, column=lab, frame_found=r[0], frame_used=f, action=cc['action'],
                                        rule=cc['rule'], decided_by=cc['decided_by']))
                if cc['action'] == 'drop':
                    continue
                split[lab] = '%s (from frame %d)' % (lab, f)
            if all(k is None for k in v):
                continue
            if any(k is None for k in v):
                problems.append('%s!%s %s%d: %s for %r' % (fname, sheet, _col(c), i, 'x, y and z not all present' if three else 'x and y not both present', lab)); continue
            if not all(isinstance(k, (int, float)) for k in v):
                problems.append('%s!%s %s%d: non-numeric coordinate for %r' % (fname, sheet, _col(c), i, lab)); continue
            out.append(dict(subject=subject, sheet=sheet, label=split.get(lab, lab), role=role, scope=scope, frame=f, **dict(zip('xyz', map(float, v))),
                            source_file=fname, source_locator='%s!%s%d:%s%d' % (sheet, _col(c), i, _col(c + len(v) - 1), i)))
    for key in set(ccorr) - cseen:
        problems.append('%s!%s row %d: declared correction of column %r names no mark' % (fname, sheet, key[0], key[1]))
    seen = {}
    for f, i in frames:
        seen.setdefault(f, []).append(i)
    for f, ii in seen.items():
        if len(ii) > 1:
            same = len({tuple(rows[j - 1][1:]) for j in ii}) == 1
            problems.append('%s!%s rows %s: frame %d appears %d times (%s values)' % (fname, sheet, ', '.join(map(str, ii)), f, len(ii), 'identical' if same else 'different'))
    for (f0, i0), (f1, i1) in zip(frames, frames[1:]):
        if f1 < f0:
            problems.append('%s!%s row %d: frame %d follows frame %d' % (fname, sheet, i1, f1, f0))
    if frames:
        fs = sorted(seen); miss = sorted(set(range(fs[0], fs[-1] + 1)) - set(fs))
        if miss and any(len(v) > 1 for v in seen.values()):
            problems.append('%s!%s: frame numbers absent between the first and last frame %s (with a repeated frame, a numbering slip is possible)' % (fname, sheet, miss[:10]))
    return out, session, [m.group(0) for m in RATE_TOKEN.finditer(session)]


def _write(rows, M, sources, reader, out, problems, tol, events_rows=None):
    """Rows of every sheet -> canonical tables, sidecar and validation; raises ReadError (with every problem) on any problem."""
    A = dict(M['acquisition']); did = A['dataset_id']; kind = A.get('data_kind', 'empirical')
    D = pd.DataFrame(rows); AX = ['x', 'y', 'z'] if A['n_dim'] == 3 else ['x', 'y']
    if D.empty:
        problems.append('no observation was read')
    else:
        named = M.get('subjects') or {}; lost = [s for s in dict.fromkeys(D['subject']) if s not in named]
        if lost:                                   # a group without a name would enter every contrast
            problems.append('%s in the data without an entry under `subjects` in the metadata file: give each its group, for example  %s: {group: wt}' % (', '.join(lost[:10]) + (' and %d more' % (len(lost) - 10) if len(lost) > 10 else ''), lost[0]))
    if problems:
        raise ReadError('\n'.join(problems))
    D['unit_id'] = np.where(D['scope'] == 'subject', '', D['subject'] + '|' + D['sheet'])
    D['track_id'] = np.where(D['scope'] == 'subject', D['subject'] + '|' + D['role'].map(lambda r: str(r).split(':')[-1]),
                             np.where(D['role'] == 'tip', D['subject'] + '|' + D['sheet'] + '|' + D['label'], D['subject'] + '|' + D['sheet'] + '|' + D['role'].map(lambda r: str(r).split(':')[-1])))
    twice = D[(D['scope'] != 'subject') & D.duplicated(['track_id', 'frame'], keep=False)]
    if len(twice):
        raise ReadError('\n'.join('%s frame %d is marked %d times: %s' % (t, f, len(g), ', '.join('%s %s' % x for x in zip(g['source_file'].head(4), g['source_locator'].head(4)))) for (t, f), g in list(twice.groupby(['track_id', 'frame']))[:20]))
    # a subject-scope reference is read from every unit; the values must agree, and the first unit in workbook order is kept
    sub = D[D['scope'] == 'subject']
    if len(sub):
        spread = sub.groupby(['track_id', 'frame'])[AX].agg(lambda v: v.max() - v.min())
        d = _length(spread[AX]); bad = d[d > tol]
        for (tid, f), v in bad.head(20).items():
            problems.append('%s frame %d: the subject-scope reference differs between units by %.6g' % (tid, f, v))
        if len(bad):
            raise ReadError('\n'.join(problems))
        firsts = sub.groupby('track_id', sort=False)['sheet'].first()
        D = pd.concat([D[D['scope'] != 'subject'], sub[sub['sheet'] == sub['track_id'].map(firsts)]])
    sord = {s: i for i, s in enumerate(dict.fromkeys(D['subject']))}
    D = D.assign(_s=D['subject'].map(sord)).sort_values(['_s', 'track_id', 'frame'], kind='mergesort')
    O = pd.DataFrame(dict(dataset_id=did, subject_id=D['subject'], unit_id=D['unit_id'], track_id=D['track_id'], role=D['role'], frame=D['frame'],
                          **{c: D[c] for c in AX}, source_file=D['source_file'], source_locator=D['source_locator'], data_kind=kind))
    K = D.drop_duplicates('track_id')[['track_id', 'unit_id', 'subject', 'role', 'scope', 'label']].rename(columns={'subject': 'subject_id', 'label': 'label_original'})
    K.insert(0, 'dataset_id', did)
    mo = [s for s in (M.get('subjects') or {}) if s in sord]; so = mo + [s for s in sord if s not in mo]   # metadata order: it orders the groups
    S = pd.DataFrame([dict(dataset_id=did, subject_id=s, **{k: v for k, v in M['subjects'][s].items() if k not in ('dataset_id', 'subject_id')}) for s in so])
    if 'group' in S:                               # the first factor is the group: a factor called group is that one, wherever it was written
        S = S[['dataset_id', 'subject_id', 'group'] + [c for c in S if c not in ('dataset_id', 'subject_id', 'group')]]
    gone = [s for s in M['subjects'] if s not in sord and not M.get('_part')]
    early = Report(); groups = _factor(S, early); stop = [i['detail'] + (': %s' % ', '.join(i['examples']) if i['level'] == 'error' and i['examples'] != ['group'] else '') for i in early.issues] + _contrast_faults(M['acquisition'].get('contrasts'), groups) + ([_nothing(D)] if _nothing(D) else [])
    if stop:
        raise ReadError('\n'.join(stop))
    if events_rows is None:
        events_rows = []
        ev = M.get('event')
        if ev:
            ref = O[O['role'] == ev['reference_role']]
            if ref.empty:                          # silence here would pool the time before and after the event
                raise ReadError("the metadata file declares the event '%s' at the first mark of %s, and no mark has that role: correct the label, or write `event: null` when nothing happened" % (ev['name'], ev['reference_role']))
            for s, g in ref.groupby('subject_id', sort=False):
                events_rows.append(dict(dataset_id=did, event_id='%s|%s' % (s, ev['name']), name=ev['name'], scope='subject', scope_id=s,
                                        frame=int(g['frame'].min()), reference_track_id=g['track_id'].iloc[0], boundary_policy=ev['boundary_policy']))
    E = pd.DataFrame(events_rows, columns=['dataset_id', 'event_id', 'name', 'scope', 'scope_id', 'frame', 'reference_track_id', 'boundary_policy'])
    X = pd.DataFrame(M.get('exclusions') or [], columns=['exclusion_id', 'level', 'target_id', 'frame_first', 'frame_last', 'rule', 'decided_by', 'applies_to'])
    os.makedirs(out, exist_ok=True)
    O.to_csv(os.path.join(out, 'observations.csv'), index=False, float_format='%.17g', lineterminator='\n')
    K.to_csv(os.path.join(out, 'tracks.csv'), index=False, lineterminator='\n'); S.to_csv(os.path.join(out, 'subjects.csv'), index=False, lineterminator='\n')
    E.to_csv(os.path.join(out, 'events.csv'), index=False, lineterminator='\n')
    if len(X):
        X.insert(0, 'dataset_id', did); X.to_csv(os.path.join(out, 'exclusions.csv'), index=False, lineterminator='\n')
    elif os.path.exists(os.path.join(out, 'exclusions.csv')):
        os.remove(os.path.join(out, 'exclusions.csv'))
    A.update(data_kind=kind, source_checksums={os.path.basename(p): sha256(p) for p in sources}, ingest_version='navigator %s %s' % (__version__, reader),
             header_rate_tokens=sorted(set(M.get('_tokens', []))), sessions=M.get('_sessions', {}), source_corrections=M.get('_applied', []), **({'subjects_without_marks': gone} if gone else {}))
    json.dump(A, open(os.path.join(out, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1, sort_keys=True)
    rep = validate(out)
    json.dump(rep, open(os.path.join(out, 'validation_report.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    return rep


def read_workbook_single(files, meta, out):
    """One workbook per subject (`<subject>.xlsx`), one sheet per unit, three header rows; see spec/DATA_CONTRACT.md, section 4."""
    M = _meta(meta); L = _labels(M); files = _paths(files, ('.xlsx', '.xlsm'))
    tol = float(M['acquisition'].get('reference_tolerance', LESION_TOL)); rows, problems, tokens, sessions, applied = [], [], [], {}, []
    for p in files:
        subject = os.path.splitext(os.path.basename(p))[0]
        wb = _open_workbook(p)
        for sh in wb.sheetnames:
            r, session, tok = _sheet(wb[sh], os.path.basename(p), sh, subject, L, problems, M, applied)
            rows += r; tokens += tok; sessions.setdefault(subject, session)
        wb.close()
    M = dict(M, _tokens=tokens, _sessions=sessions, _applied=applied)
    return _write(rows, M, files, 'workbook_single', out, problems, tol)


def read_workbook_pair(pairs, meta, out):
    """A baseline and an injury workbook per subject ({subject: (baseline.xlsx, injury.xlsx)}); same sheets in both.

    The injury workbook's frames continue the baseline's or restart at one: the metadata states which (`injury_frames:
    continue` or `injury_frames: {restart_at: <first injury frame>}`), and the reader never infers it."""
    M = _meta(meta); L = _labels(M)
    mode = M.get('injury_frames')
    if mode is None:
        raise ValueError('the metadata file must state injury_frames (continue, or restart_at: <frame>): nothing is guessed')
    tol = float(M['acquisition'].get('reference_tolerance', LESION_TOL)); rows, problems, tokens, sessions, files, applied = [], [], [], {}, [], []
    for subject, (fb, fi) in sorted(pairs.items()):
        files += [fb, fi]
        wb, wi = _open_workbook(fb), _open_workbook(fi)
        if wb.sheetnames != wi.sheetnames:
            problems.append('%s: the two workbooks do not have the same sheets' % subject)
        for sh in wb.sheetnames:
            rb, session, tok = _sheet(wb[sh], os.path.basename(fb), sh, subject, L, problems, M, applied)
            ri, _, tok2 = _sheet(wi[sh], os.path.basename(fi), sh, subject, L, problems, M, applied) if sh in wi.sheetnames else ([], '', [])
            if isinstance(mode, dict) and 'restart_at' in mode:
                for r in ri:
                    r['frame'] += int(mode['restart_at']) - 1
            if rb and ri and max(r['frame'] for r in rb) >= min(r['frame'] for r in ri):
                problems.append('%s!%s: injury frames overlap the baseline frames' % (subject, sh))
            rows += rb + ri; tokens += tok + tok2; sessions.setdefault(subject, session)
        wb.close(); wi.close()
    M = dict(M, _tokens=tokens, _sessions=sessions, _applied=applied)
    return _write(rows, M, files, 'workbook_pair', out, problems, tol)


def write_workbook_single(dataset, out, video_id='round trip'):
    """Canonical tables -> one workbook per subject in the single-workbook layout (the inverse of read_workbook_single).

    Column order: frame, soma, then the subject-scope references, then the tips in track order; labels from label_original."""
    import openpyxl
    O = pd.read_csv(os.path.join(dataset, 'observations.csv'), dtype=TEXT, keep_default_na=False)
    K = pd.read_csv(os.path.join(dataset, 'tracks.csv'), dtype=str, keep_default_na=False)
    os.makedirs(out, exist_ok=True); files = []; AX = _axes(dict(observations=O, acquisition=json.load(open(os.path.join(dataset, 'acquisition.json'), encoding='utf-8'))))
    for s, gs in O.groupby('subject_id', sort=False):
        wb = openpyxl.Workbook(); wb.remove(wb.active)
        subj_refs = K[(K['subject_id'] == s) & (K['scope'] == 'subject')]
        for u, gu in gs[gs['unit_id'] != ''].groupby('unit_id', sort=False):
            ws = wb.create_sheet(u.split('|')[-1] if '|' in u else u)
            tr = K[K['unit_id'] == u]
            order = list(tr[tr['role'] != 'tip']['track_id']) + list(subj_refs['track_id']) + list(tr[tr['role'] == 'tip']['track_id'])
            labels = dict(zip(K['track_id'], K['label_original']))
            frames = sorted(set(gu['frame']) | set(O[O['track_id'].isin(subj_refs['track_id'])]['frame']))
            ws.append(['Video ID: ' + video_id] + [None] * (len(AX) * len(order)))
            h2 = [u]; h3 = ['Frames']
            for t in order:
                h2 += [labels[t]] + [None] * (len(AX) - 1); h3 += AX
            ws.append(h2); ws.append(h3)
            P = O[O['track_id'].isin(order)].set_index(['track_id', 'frame'])[AX]
            for f in frames:
                row = [f]
                for t in order:
                    if (t, f) in P.index:
                        row += [float(P.loc[(t, f), c]) for c in AX]
                    else:
                        row += [None] * len(AX)
                ws.append(row)
        p = os.path.join(out, '%s.xlsx' % s); wb.save(p); files.append(p)
    return files


def _long_frame(p, T):
    """One long table as it is in the file. `long_table.separator` and `long_table.decimal` are declared, for instance ';' and ',' for the CSV
    of Excel where the comma is the decimal sign."""
    if p.lower().endswith(('.parquet', '.pq')):
        return pd.read_parquet(p)
    f = os.path.basename(p); sep = str(T.get('separator') or ','); dec = str(T.get('decimal') or '.')
    if len(sep) != 1 or len(dec) != 1 or sep == dec:
        raise ReadError('long_table: separator and decimal are one character each, and differ')
    try:
        C = dict(zip(('subject', 'unit', 'label'), ('subject', 'unit', 'label')), **{k: v for k, v in (T.get('columns') or {}).items() if k in ('subject', 'unit', 'label')})
        D = pd.read_csv(p, keep_default_na=True, sep=sep, decimal=dec, encoding='utf-8-sig', dtype={v: str for v in C.values()})      # 009 is a name, not 9
    except UnicodeError:
        raise ReadError('%s is not in UTF-8: save it again as "CSV UTF-8"' % f) from None
    except (pd.errors.EmptyDataError, pd.errors.ParserError) as e:
        raise ReadError('%s cannot be read as a table: %s' % (f, e)) from None
    if len(D.columns) == 1 and sep == ',' and re.search('[;\t]', str(D.columns[0])):
        c = ';' if ';' in str(D.columns[0]) else '\\t'
        raise ReadError('%s: the columns are separated by %s; declare it in the metadata file, long_table: {separator: "%s"%s}' % (f, 'semicolons' if c == ';' else 'tabs', c, ', decimal: ","' if c == ';' else ''))
    return D


LONG_COLUMNS = ('subject', 'unit', 'label', 'frame', 'x', 'y')
DEPTH = re.compile(r'z|(pos(ition)?|coord(inate)?|cent(er|re|roid))[ _.-]?z|z[ _.-]?(um|µm|μm|micron|microns|px|pixel|pixels|pos|position|slice|plane|coord|coordinate)|slice|depth', re.I)       # a column of this name that varies is a depth


def _depth(D, given):
    """The column of a long table that holds a depth: the one declared, else one whose name says so and whose values vary."""
    for c in [given] if given in D.columns else [c for c in D.columns if DEPTH.fullmatch(str(c).strip())]:
        if pd.to_numeric(D[c], errors='coerce').nunique() > 1:
            return c
    return None


def read_long_table(files, meta, out):
    """A long table, one row per mark (CSV or Parquet): subject, unit, label, frame, x, y, with the column names given in the
    metadata (`long_table.columns`), and z with n_dim 3; a row with all its coordinates empty is an absent mark. Labels take their role as in the
    workbooks (`labels` in the metadata). `long_table.include_subjects` keeps some subjects only; `long_table.subject_map`
    renames them. Every fault is listed with its file and row (1 = first data row) and nothing is written."""
    M = _meta(meta); L = _labels(M)
    T = M.get('long_table') or {}; C = dict(zip(LONG_COLUMNS, LONG_COLUMNS)); C.update(T.get('columns') or {})
    three = M['acquisition']['n_dim'] == 3; AX = ['x', 'y', 'z'][:3 if three else 2]; C.setdefault('z', 'z'); need = LONG_COLUMNS + (('z',) if three else ())
    keep = T.get('include_subjects'); smap = T.get('subject_map') or {}
    tol = float(M['acquisition'].get('reference_tolerance', LESION_TOL)); rows, problems = [], []; files = _paths(files); found = set()
    for p in files:
        f = os.path.basename(p); D = _long_frame(p, T)
        miss = [C[k] for k in need if C[k] not in D.columns]
        if miss:
            problems.append('%s: columns %s absent (found %s)' % (f, ', '.join(miss), ', '.join(map(str, D.columns)))); continue
        if not three and M['acquisition'].get('z') != 'project' and _depth(D, C['z']) is not None:
            problems.append('%s, column %s: %s' % (f, _depth(D, C['z']), PROJECT)); continue
        D = D.assign(k_row=np.arange(1, len(D) + 1))
        D = D.rename(columns={C[k]: 'k_' + k for k in need})
        text = lambda c: D[c].map(lambda v: '' if pd.isna(v) else str(int(v)) if isinstance(v, float) and v.is_integer() else str(v).strip())
        blank = D[['k_' + c for c in AX]].isna().all(axis=1); D = D[~blank]
        for k in ('subject', 'unit', 'label'):
            D['k_' + k] = text('k_' + k)
        wide = {l for l, (_, sc) in L.items() if sc == 'subject'}
        for k in ('subject', 'label', 'unit'):
            no = (D['k_' + k] == '') & ~((k == 'unit') & D['k_label'].str.lower().isin(wide))
            for r in D.loc[no, 'k_row'].head(20):
                problems.append('%s row %d: %s is empty' % (f, r, C[k]))
            D = D[~no]
        found |= set(D['k_subject'])
        if keep is not None:
            D = D[D['k_subject'].isin(keep)]
        D['k_subject'] = D['k_subject'].map(lambda s: smap.get(s, s))
        part = D[['k_' + c for c in AX]].isna().any(axis=1)
        for r in D.loc[part, 'k_row'].head(20):
            problems.append('%s row %d: %s' % (f, r, 'x, y and z not all present' if three else 'x and y not both present'))
        D = D[~part]
        fr = pd.to_numeric(D['k_frame'], errors='coerce'); bad = fr.isna() | (fr % 1 != 0)
        for r, v in zip(D.loc[bad, 'k_row'].head(20), D.loc[bad, 'k_frame'].head(20)):
            problems.append('%s row %d: frame %r is not an integer' % (f, r, v))
        D = D[~bad].assign(k_frame=fr[~bad].astype(int))
        for c in ['k_' + a for a in AX]:
            nn = ~_is_float(D[c])
            for r, v in zip(D.loc[nn, 'k_row'].head(20), D.loc[nn, c].head(20)):
                problems.append('%s row %d: %r is not a coordinate%s' % (f, r, v, '; a decimal comma is declared with long_table: {decimal: ","}' if ',' in str(v) else ''))
            D = D[~nn]
        roles = {lab: _role_of(lab, L) for lab in D['k_label'].unique()}
        for lab, rs in roles.items():
            if rs is None:
                problems.append('%s: label %r has no role (add it to labels in the metadata file)' % (f, lab))
        dup = D[D.duplicated(['k_subject', 'k_unit', 'k_label', 'k_frame'], keep=False)]
        for (s, u, lab, fm), g in list(dup.groupby(['k_subject', 'k_unit', 'k_label', 'k_frame']))[:20]:
            problems.append('%s rows %s: %s %s %s frame %d appears %d times' % (f, ', '.join(map(str, g['k_row'])), s, u, lab, fm, len(g)))
        if len(dup) > 0 and dup.groupby(['k_subject', 'k_unit', 'k_label', 'k_frame']).ngroups > 20:
            problems.append('%s: %d repeated marks in all' % (f, dup.groupby(['k_subject', 'k_unit', 'k_label', 'k_frame']).ngroups))
        nat = lambda v: [int(z) if z.isdigit() else z for z in re.split(r'(\d+)', v)]   # Cell2 before Cell10
        D = D.iloc[sorted(range(len(D)), key=lambda i: (D['k_subject'].iat[i], nat(D['k_unit'].iat[i]), int(D['k_row'].iat[i])))]
        for t in D.itertuples(index=False):
            rs = roles.get(t.k_label)
            if rs is None:
                continue
            rows.append(dict(subject=t.k_subject, sheet=t.k_unit, label=t.k_label, role=rs[0], scope=rs[1], frame=int(t.k_frame), **{c: float(getattr(t, 'k_' + c)) for c in AX},
                             source_file=f, source_locator='row %d' % t.k_row))
    gone = [s for s in keep or [] if s not in found]
    if gone:
        problems.append('no mark of the subjects asked for: %s (found %s)' % (', '.join(gone), ', '.join(sorted(found)[:20])))
    M = dict(M, _tokens=[], _sessions={}, _applied=[], _part=keep is not None)
    return _write(rows, M, files, 'long_table', out, problems, tol)


def combine(datasets, out, dataset_id=None, causal_use=None, subject_order=None):
    """Canonical data sets with the same acquisition and distinct subjects -> one data set, validated; the acquisition records
    each part (its reader, sources and fingerprint). `subject_order` (a list of subject ids) orders the subjects table, which
    orders the groups and so the sign of every contrast (later minus earlier)."""
    keys = [k for k in ACQ_REQUIRED if k not in ('dataset_id', 'causal_use')] + ['data_kind', 'z_orientation']
    T = {t: [] for t in ('observations', 'tracks', 'subjects', 'events', 'exclusions')}; A0 = None; parts = []; seen = set()
    for d in datasets:
        A = json.load(open(os.path.join(d, 'acquisition.json'), encoding='utf-8'))
        if A0 is None:
            A0 = dict(A)
        diff = [k for k in keys if A.get(k) != A0.get(k)]
        if diff:
            raise ValueError('%s: acquisition differs from the first data set in %s' % (d, ', '.join(diff)))
        S = pd.read_csv(os.path.join(d, 'subjects.csv'), dtype=str, keep_default_na=False)
        both = seen & set(S['subject_id'])
        if both:
            raise ValueError('%s: subjects already in an earlier data set: %s' % (d, ', '.join(sorted(both))))
        seen |= set(S['subject_id'])
        rep = validate(d)
        parts.append(dict(dataset=os.path.basename(os.path.normpath(d)), dataset_id=A['dataset_id'], ingest_version=A.get('ingest_version'),
                          canonical_sha256=rep['canonical_sha256'], subjects=sorted(S['subject_id']), source_checksums=A.get('source_checksums', {}),
                          source_corrections=len(A.get('source_corrections', []))))
        for t in T:
            p = os.path.join(d, t + '.csv')
            if os.path.exists(p):
                T[t].append(pd.read_csv(p, dtype=TEXT, keep_default_na=False, **EXACT))
    did = dataset_id or A0['dataset_id']
    os.makedirs(out, exist_ok=True)
    for t, L in T.items():
        p = os.path.join(out, t + '.csv')
        if not L:
            if os.path.exists(p):
                os.remove(p)
            continue
        D = pd.concat(L, ignore_index=True)
        if t == 'subjects' and subject_order:
            pos = {s: i for i, s in enumerate(subject_order)}
            D = D.iloc[sorted(range(len(D)), key=lambda i: (pos.get(D['subject_id'].iat[i], len(pos)), i))]
        if 'dataset_id' in D:
            D['dataset_id'] = did
        D.to_csv(p, index=False, float_format='%.17g', lineterminator='\n')
    A = {k: v for k, v in A0.items() if k not in ('source_checksums', 'source_corrections', 'sessions', 'header_rate_tokens', 'ingest_version')}
    srcs = [json.load(open(os.path.join(d, 'acquisition.json'), encoding='utf-8')) for d in datasets]
    A.update(dataset_id=did, ingest_version='navigator %s combine' % __version__, combined_from=parts,
             source_checksums={k: v for a in srcs for k, v in a.get('source_checksums', {}).items()},
             source_corrections=[c for a in srcs for c in a.get('source_corrections', [])],
             sessions={k: v for a in srcs for k, v in a.get('sessions', {}).items()},
             header_rate_tokens=sorted({t for a in srcs for t in a.get('header_rate_tokens', [])}))
    A['causal_use'] = causal_use or '; '.join(dict.fromkeys(a.get('causal_use', '') for a in srcs))
    json.dump(A, open(os.path.join(out, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1, sort_keys=True)
    rep = validate(out)
    json.dump(rep, open(os.path.join(out, 'validation_report.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    return rep
