#!/usr/bin/env python3
"""How many cards of spec/metrics.yaml a bundle computes, and what the others wait for (spec/coverage.yaml).

A card counts as computed when a table of the bundle holds rows under its id (or its id and a suffix), or when its `elsewhere` entry
points to a column, and value, that exists there. Every other card must be listed under `waiting`, once.
Usage: python3 tools/check_cards.py [bundle]      (exit code 1 when the register and the bundle disagree)
"""
import glob, json, os, sys
import pandas as pd
import yaml
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
B = os.path.join(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'examples', 'demo_bundle'), 'tables')
cards = ['%s.%s' % (l['id'].lower(), m['id']) for l in yaml.safe_load(open(os.path.join(HERE, 'spec', 'metrics.yaml'), encoding='utf-8'))['levels'] for m in l['metrics']]
C = yaml.safe_load(open(os.path.join(HERE, 'spec', 'coverage.yaml'), encoding='utf-8')); bad = []
gone = set()
if json.load(open(os.path.join(B, 'ingest', 'acquisition.json'), encoding='utf-8')).get('n_dim') == 3:      # positions with z: the cards of space are computed, and those without a meaning there are not
    C['waiting'].pop('space'); C['elsewhere']['n1.two_centre_coordinates'] = ['primitives/steps_reference', 'range0']
    gone = set(yaml.safe_load(open(os.path.join(HERE, 'spec', 'three_dimensions.yaml'), encoding='utf-8'))['not_defined']); C['waiting']['not_defined_in_space'] = dict.fromkeys(gone)
rows = set()
for f in glob.glob(os.path.join(B, '*', '*.csv')):
    if os.path.basename(os.path.dirname(f)) in ('quality', 'ingest') or os.path.getsize(f) < 3:
        continue
    for c in set(pd.read_csv(f, nrows=0).columns) & {'metric', 'curve', 'distribution'}:
        rows |= {'.'.join(str(v).split('.')[:2]) for v in pd.read_csv(f, usecols=[c])[c].unique()}
rows -= gone
for card, (table, col, *val) in C['elsewhere'].items():
    p = os.path.join(B, table + '.csv')
    if card in rows:
        bad.append('%s has rows of its own: drop it from elsewhere' % card)
    if not os.path.exists(p) or col not in pd.read_csv(p, nrows=0).columns:
        bad.append('%s: no column %s in %s' % (card, col, table))
    else:
        v = pd.read_csv(p, usecols=[col])[col]
        if (val and val[0] not in set(v)) or not v.notna().any():
            bad.append('%s: %s of %s holds no %s' % (card, col, table, val[0] if val else 'value'))
wait = {k: list(v) for k, v in C['waiting'].items()}; listed = [c for v in wait.values() for c in v]
bad += ['%s listed twice' % c for c in set(listed) if listed.count(c) > 1] + ['%s is not a card' % c for c in list(C['elsewhere']) + listed if c not in cards]
done = {c for c in cards if c in rows} | set(C['elsewhere'])
bad += ['%s is computed: drop it from waiting' % c for c in listed if c in done] + ['%s is neither computed nor listed' % c for c in cards if c not in done and c not in listed]
print('cards: %d; computed %d (%d under their id, %d elsewhere); waiting %d: %s' % (
    len(cards), len(done), len([c for c in cards if c in rows]), len(C['elsewhere']), len(listed), ', '.join('%s %d' % (k, len(v)) for k, v in wait.items())))
print('\n'.join('ERROR ' + b for b in bad) if bad else 'the register agrees with the bundle')
sys.exit(1 if bad else 0)
