"""Data sets that are correct but awkward, made from the demonstration: what a laboratory really sends.

awkward   names that are numbers with zeros in front (001), groups with accents and spaces, a byte-order mark, Windows line ends,
          rows in random order, a missing frame in half of the tips
small     three cells per group, groups named 1 and 2
bare      tips alone, no reference and no event
short     two marks in a row per tip and epoch
"""
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEMO = os.path.join(HERE, 'examples', 'demo_dataset')
KINDS = ('awkward', 'small', 'bare', 'short')
GROUPS = {'awkward': ('Contrôle', 'Δ 5 %'), 'small': ('1', '2')}


def make(kind, out):
    """Writes the data set `kind` in the directory `out` and returns it."""
    T = {t: pd.read_csv(os.path.join(DEMO, t + '.csv'), dtype=str, keep_default_na=False) for t in ('observations', 'tracks', 'subjects', 'events')}
    A = json.load(open(os.path.join(DEMO, 'acquisition.json'), encoding='utf-8')); O, K, S, E = (T[t] for t in ('observations', 'tracks', 'subjects', 'events'))
    if kind in GROUPS:
        g = list(dict.fromkeys(S['group'])); S['group'] = S['group'].map(dict(zip(g, GROUPS[kind]))); A.pop('contrasts', None)
    if kind == 'awkward':                                                    # two subjects per group are enough here
        S = S[S.groupby('group').cumcount() < 2].copy(); O, K = (t[t['subject_id'].isin(S['subject_id'])].copy() for t in (O, K)); E = E[E['scope_id'].isin(S['subject_id'])].copy()
    if kind == 'small':
        tips = K[K['role'] == 'tip'].merge(S[['subject_id', 'group']], on='subject_id'); cells = tips.drop_duplicates('unit_id').groupby('group').head(3)
        keep = K[(K['unit_id'].isin(cells['unit_id'])) | ((K['scope'] == 'subject') & K['subject_id'].isin(cells['subject_id']))]
        O, K, S = O[O['track_id'].isin(keep['track_id'])], keep, S[S['subject_id'].isin(keep['subject_id'])]
        E = E[E['scope_id'].isin(S['subject_id']) | E['scope_id'].isin(K['track_id']) | E['scope_id'].isin(K['unit_id'])]
    if kind == 'bare':
        O, K, E = O[O['role'] == 'tip'], K[K['role'] == 'tip'], None
    f = O['frame'].astype(int)
    if kind == 'short':
        first = E['frame'].astype(int).min(); O = O[(O['role'] != 'tip') | f.isin([1, 2, first + 5, first + 6])]
    if kind == 'awkward':
        odd = {t for i, t in enumerate(sorted(K.loc[K['role'] == 'tip', 'track_id'])) if i % 2}
        O = O[~(O['track_id'].isin(odd) & (f % 23 == 11))].sample(frac=1, random_state=3)
        name = {}
        for c, w in (('subject_id', 'S'), ('unit_id', 'U'), ('track_id', 'T')):
            ids = [v for v in dict.fromkeys(K[c]) if v]; name.update({v: '%03d' % (i + 1) for i, v in enumerate(ids)}) if c == 'subject_id' else name.update({v: '0%d' % (100 * (w == 'T') + 10 + i) for i, v in enumerate(ids)})
        for t in (O, K, S, E):
            for c in ('subject_id', 'unit_id', 'track_id', 'reference_track_id', 'scope_id'):
                if c in t:
                    t[c] = t[c].map(lambda v: name.get(v, v))
        O = O.assign(k=O['frame'].astype(int)).sort_values(['k', 'track_id'], ascending=[True, False]).drop(columns='k')       # every track in order, tracks interleaved
    os.makedirs(out, exist_ok=True); how = dict(index=False, encoding='utf-8-sig' if kind == 'awkward' else 'utf-8', lineterminator='\r\n' if kind == 'awkward' else '\n')
    for t, d in (('observations', O), ('tracks', K), ('subjects', S), ('events', E)):
        if d is not None:
            d.to_csv(os.path.join(out, t + '.csv'), **how)
    A['dataset_id'] = A.get('dataset_id', 'demo')
    with open(os.path.join(out, 'acquisition.json'), 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(A, fh, indent=1, ensure_ascii=False)
    return out
