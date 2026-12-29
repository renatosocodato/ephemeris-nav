#!/usr/bin/env python3
"""Check the specification files and generate the readable catalogue.

Checks
  spec/metrics.yaml       every card complete after level defaults, ids unique, enums valid
  spec/architecture.yaml  components and rungs referenced exist; every level is both produced and
                          consumed; level/rung links agree in both files; the required cycles exist
  spec/data_contract.yaml keys are columns; required fields present
Writes
  docs/METRIC_CATALOGUE.md  one table per level (generated; do not edit)

Usage: python3 tools/check_spec.py        (exit code 1 on any error)
"""
import glob
import os
import sys

import yaml

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORIGINS = {'C', 'XY', 'PLUS', 'M'}
AGGS = {'step', 'track', 'unit', 'subject', 'field', 'ensemble', 'dataset'}
errors = []


def err(msg):
    errors.append(msg)


def load(name):
    with open(os.path.join(HERE, 'spec', name), encoding='utf-8') as fh:
        return yaml.safe_load(fh)


def main():
    m, a, c = load('metrics.yaml'), load('architecture.yaml'), load('data_contract.yaml')

    # ---- metrics
    families = set(m['families'])
    cards, seen = [], set()
    level_ids = [lv['id'] for lv in m['levels']]
    if len(set(level_ids)) != len(level_ids):
        err('duplicate level id')
    for lv in m['levels']:
        for k in ('id', 'name', 'family', 'question', 'origin', 'refs', 'agg', 'produced_by', 'consumed_by', 'metrics'):
            if k not in lv:
                err('%s: level field %s missing' % (lv.get('id'), k))
        if lv['family'] not in families:
            err('%s: unknown family %s' % (lv['id'], lv['family']))
        for card in lv['metrics']:
            full = dict(origin=lv['origin'], refs=lv['refs'], agg=lv['agg'], literature=False, model='', src='')
            full.update(card)
            full['level'] = lv['id']
            full['family'] = lv['family']
            full['full_id'] = '%s.%s' % (lv['id'].lower(), card['id'])
            for k in ('id', 'name', 'formula', 'unit'):
                if not full.get(k):
                    err('%s: field %s missing' % (full['full_id'], k))
            if full['origin'] not in ORIGINS:
                err('%s: origin %r' % (full['full_id'], full['origin']))
            if full['agg'] not in AGGS:
                err('%s: agg %r' % (full['full_id'], full['agg']))
            if full['refs'] not in (0, 1, 2):
                err('%s: refs %r' % (full['full_id'], full['refs']))
            if full['origin'] == 'M' and not full['model']:
                err('%s: model-conditional card without a model' % full['full_id'])
            if full['full_id'] in seen:
                err('duplicate metric id %s' % full['full_id'])
            seen.add(full['full_id'])
            cards.append(full)

    # ---- architecture
    comp = {x['id'] for x in a['components']}
    rungs = {r['id']: r for r in a['rungs']}
    nodes = comp | set(rungs)
    for e in a['edges']:
        for k in ('from', 'to'):
            if e[k] not in comp:
                err('edge endpoint %s is not a component' % e[k])
    adj = {}
    for e in a['edges']:
        adj.setdefault(e['from'], set()).add(e['to'])
    for cyc in a['required_cycles']:
        for x, y in zip(cyc[:-1], cyc[1:]):
            if y not in adj.get(x, ()):
                err('required cycle broken: no edge %s -> %s' % (x, y))
    levels = set(level_ids)
    for r in rungs.values():
        for k in ('calibrated_by', 'predicts'):
            for lv in r[k]:
                if lv not in levels:
                    err('%s: %s names unknown level %s' % (r['id'], k, lv))
        if not r.get('discriminator'):
            err('%s: no discriminator' % r['id'])
    for lv in m['levels']:
        if not lv['produced_by'] or not lv['consumed_by']:
            err('%s: not in the loop (needs a producer and a consumer)' % lv['id'])
        for k in ('produced_by', 'consumed_by'):
            for x in lv[k]:
                if x not in nodes:
                    err('%s: %s names unknown component %s' % (lv['id'], k, x))
        for x in lv['produced_by']:
            if x in rungs and lv['id'] not in rungs[x]['predicts']:
                err('%s lists %s as producer but the rung does not predict it' % (lv['id'], x))
        for x in lv['consumed_by']:
            if x in rungs and lv['id'] not in rungs[x]['calibrated_by']:
                err('%s lists %s as consumer but the rung is not calibrated by it' % (lv['id'], x))
    for r in rungs.values():
        for lv in r['predicts']:
            if r['id'] not in next(x for x in m['levels'] if x['id'] == lv)['produced_by']:
                err('%s predicts %s but the level does not list it as producer' % (r['id'], lv))
        for lv in r['calibrated_by']:
            if r['id'] not in next(x for x in m['levels'] if x['id'] == lv)['consumed_by']:
                err('%s is calibrated by %s but the level does not list it as consumer' % (r['id'], lv))
    for group in ('operators', 'invariants'):
        for o in a[group]:
            for lv in o.get('from', []) + o.get('to', []) + o.get('levels', []):
                if lv not in levels:
                    err('%s %s names unknown level %s' % (group, o['id'], lv))
    in_invariant = {lv for o in a['invariants'] for lv in o['levels']}
    for lv in m['levels']:
        if 'invariants' in lv['consumed_by'] and lv['id'] not in in_invariant:
            err('%s is consumed by invariants but no invariant names it' % lv['id'])
    for lv in in_invariant:
        if 'invariants' not in next(x for x in m['levels'] if x['id'] == lv)['consumed_by']:
            err('an invariant names %s but the level does not list invariants as consumer' % lv)

    # ---- data contract
    for name, t in c['tables'].items():
        cols = [x['name'] for x in t['columns']]
        if len(set(cols)) != len(cols):
            err('table %s: duplicate column' % name)
        for k in t['key']:
            if k not in cols:
                err('table %s: key %s is not a column' % (name, k))
        for x in t['columns']:
            for k in ('name', 'type', 'required', 'description'):
                if k not in x:
                    err('table %s column %s: %s missing' % (name, x.get('name'), k))

    # ---- outputs
    opath = os.path.join(HERE, 'spec', 'outputs.yaml')
    n_products = n_panels = 0
    if os.path.exists(opath):
        o = yaml.safe_load(open(opath, encoding='utf-8'))
        in_table, pid = set(), set()
        for pr in o['products']:
            for k in ('id', 'layer', 'one_row_per', 'levels', 'kind', 'produced_by', 'formats', 'consumers'):
                if k not in pr:
                    err('output product %s: %s missing' % (pr.get('id'), k))
            if pr['id'] in pid:
                err('duplicate output product %s' % pr['id'])
            pid.add(pr['id'])
            if pr['kind'] not in ('measured', 'modelled'):
                err('output product %s: kind %r' % (pr['id'], pr['kind']))
            if pr['produced_by'] not in comp:
                err('output product %s: unknown producer %s' % (pr['id'], pr['produced_by']))
            if 'bundle' not in adj.get(pr['produced_by'], ()):
                err('output product %s: no edge from %s to the bundle' % (pr['id'], pr['produced_by']))
            for lv in pr['levels']:
                if lv not in levels:
                    err('output product %s names unknown level %s' % (pr['id'], lv))
                in_table.add(lv)
        n_products = len(o['products'])
        for lv in level_ids:
            if lv not in in_table:
                err('%s reaches no output table' % lv)
            if not o['figures']['per_level'].get(lv):
                err('%s has no figure' % lv)
        n_panels = sum(len(v) for v in o['figures']['per_level'].values())
        demo = os.path.join(HERE, 'examples', 'demo_bundle', 'figures'); drawn = waiting = 0
        for lv, panels in o['figures']['per_level'].items():
            for q in panels:
                if q.get('space'):                   # drawn when the positions hold z; conformance/space_contract.py draws it
                    continue
                if q.get('needs'):
                    waiting += 1; continue
                fs = q.get('figure'); fs = [fs] if isinstance(fs, str) else (fs or []); lack = [f for f in fs if not (os.path.exists(os.path.join(demo, lv, f + '.svg')) and glob.glob(os.path.join(demo, lv, 'source', f + '_*.csv')))]
                if not fs:
                    err('figure gap: panel "%s" of %s names no figure and no missing data' % (q.get('panel'), lv))
                elif lack:
                    err('figure gap: panel "%s" of %s, %s absent from the demonstration bundle or without a source table' % (q['panel'], lv, ', '.join(lack)))
                else:
                    drawn += 1
        for lv in o['figures']['per_level']:
            if lv not in levels:
                err('figure for unknown level %s' % lv)
        for name, lv_list in o['profiles'].items():
            for lv in lv_list:
                if lv not in levels:
                    err('profile %s names unknown level %s' % (name, lv))
        measured = {x['id'] for x in m['levels'] if 'metric_engine' in x['produced_by']}
        for pr in o['products']:
            if pr['kind'] == 'measured' and pr['produced_by'] == 'metric_engine':
                for lv in pr['levels']:
                    if lv not in measured:
                        err('output product %s is measured but %s is not produced by the metric engine' % (pr['id'], lv))

    # ---- literature verification
    vpath = os.path.join(HERE, 'spec', 'verification.yaml')
    pending = []
    if os.path.exists(vpath):
        v = yaml.safe_load(open(vpath, encoding='utf-8'))
        covered = {}
        for e in v['entries']:
            if e['verdict'] not in ('confirmed', 'conditional', 'corrected', 'unresolved'):
                err('verification: verdict %r' % e['verdict'])
            for cid in e['cards']:
                if cid not in seen:
                    err('verification names unknown card %s' % cid)
                covered[cid] = e['verdict']
            for cit in e.get('citations', []):
                if not cit.get('ref') or not cit.get('doi'):
                    err('verification of %s: citation without reference or DOI' % e['cards'])
        pending = sorted(x['full_id'] for x in cards if x['literature'] and x['full_id'] not in covered)
        for card in cards:
            card['verdict'] = covered.get(card['full_id'], '')
        if pending:
            err('cards marked literature without a verification entry: %s' % ', '.join(pending))
        for e in v['entries']:
            if e['verdict'] == 'unresolved' or not e.get('citations'):
                err('verification of %s: unresolved, or without a citation' % ', '.join(e['cards']))

    # ---- report and catalogue
    by_origin, by_family = {}, {}
    for card in cards:
        by_origin[card['origin']] = by_origin.get(card['origin'], 0) + 1
        by_family[card['family']] = by_family.get(card['family'], 0) + 1
    n_verify = sum(1 for x in cards if x['literature'])
    out = ['# Metric catalogue', '',
           'Generated by `tools/check_spec.py` from `spec/metrics.yaml` (version %s). Do not edit: change the YAML and run the tool.' % m['version'], '',
           '%d metrics in %d levels. By origin: %s. By family: %s. %d cards carry a formula, law or constant from the literature; each has its verdict (marked V) and its sources in `spec/verification.yaml`.' % (
               len(cards), len(level_ids), ', '.join('%s %d' % kv for kv in sorted(by_origin.items())),
               ', '.join('%s %d' % kv for kv in sorted(by_family.items())), n_verify), '',
           'Origin: C first computed in the Mathematica notebooks that NOTICE describes; XY from the position table; PLUS needs additional data; M conditional on a model. '
           'Refs: number of reference points needed. The noise floor of a value is computed with it, for the design at hand.', '',
           '| level | name | family | metrics | produced by | consumed by |', '|---|---|---|---|---|---|']
    for lv in m['levels']:
        out.append('| %s | %s | %s | %d | %s | %s |' % (lv['id'], lv['name'], lv['family'], len(lv['metrics']),
                                                         ', '.join(lv['produced_by']), ', '.join(lv['consumed_by'])))
    for lv in m['levels']:
        out += ['', '## %s. %s' % (lv['id'], lv['name']), '', '%s Family: %s.' % (lv['question'], lv['family']), '',
                '| id | metric | definition | unit | origin | refs | scale | model or source |', '|---|---|---|---|---|---|---|---|']
        for card in (x for x in cards if x['level'] == lv['id']):
            note = card['model'] or card['src']
            out.append('| `%s` | %s%s | %s | %s | %s | %d | %s | %s |' % (
                card['full_id'], card['name'], (' (V: %s)' % card.get('verdict') if card.get('verdict') else ' (V)') if card['literature'] else '', card['formula'].replace('|', '\\|'),
                card['unit'], card['origin'], card['refs'], card['agg'], note))
    import json
    ph = yaml.safe_load(open(os.path.join(HERE, 'spec', 'physics.yaml'), encoding='utf-8'))      # the constants for R and Julia
    json.dump({k: v['value'] for k, v in ph['constants'].items()}, open(os.path.join(HERE, 'spec', 'physics.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    for k, v in ph['constants'].items():
        if not v.get('source') or ('range' in v and v['value'] is not None and not v['range'][0] <= v['value'] <= v['range'][1]):
            print('ERROR constant %s: no source, or a value outside its range' % k); sys.exit(1)
    with open(os.path.join(HERE, 'docs', 'METRIC_CATALOGUE.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\n'.join(out) + '\n')

    # the packages in R and Julia install by themselves, so each carries the constants, the emulator and a few fixtures: copies written here
    SETS = ('circle', 'classes', 'crowd', 'event', 'fits', 'groups', 'memory', 'response', 'straight', 'systems'); F = {'physics.json': ('spec', 'physics.json'), 'rung7_emulator.json': ('reference', 'recovery', 'rung7_emulator.json')}
    F.update({'fixtures/%s/%s' % (d, f): ('fixtures', 'analytic', d, f) for d in SETS for f in sorted(os.listdir(os.path.join(HERE, 'fixtures', 'analytic', d))) if f.endswith(('.csv', '.json'))})
    for pkg in (('r', 'ephemerisnav', 'inst', 'extdata'), ('julia', 'EphemerisNav', 'data')):
        for q, src in F.items():
            t = os.path.join(HERE, *pkg, *q.split('/')); os.makedirs(os.path.dirname(t), exist_ok=True); b = open(os.path.join(HERE, *src), 'rb').read()
            if not os.path.exists(t) or open(t, 'rb').read() != b:
                open(t, 'wb').write(b)

    print('metrics: %d in %d levels; origin %s; from the literature %d' % (len(cards), len(level_ids), by_origin, n_verify))
    print('architecture: %d components, %d edges, %d rungs, %d operators, %d invariants, %d required cycles' % (
        len(comp), len(a['edges']), len(rungs), len(a['operators']), len(a['invariants']), len(a['required_cycles'])))
    print('data contract: %d tables, %d columns' % (len(c['tables']), sum(len(t['columns']) for t in c['tables'].values())))
    print('outputs: %d table products, %d figure panels over %d levels: %d drawn in the demonstration bundle, %d waiting for data no table holds' % (n_products, n_panels, len(level_ids), drawn, waiting))
    print('literature: %d cards still without a verified source%s' % (len(pending), (': ' + ', '.join(pending)) if pending else ''))
    import set_version
    V = set_version.found(); print('version: %s' % V['python/ephemeris_nav/__init__.py'][0])
    for f, (v, w) in V.items():
        if v != w:
            err('version of %s: %s, expected %s' % (f, v, w))
    if errors:
        print('\n%d ERRORS' % len(errors))
        for e in errors:
            print(' -', e)
        sys.exit(1)
    print('all checks passed: every level is produced and consumed, reaches a table and a figure, and all required loops close')


if __name__ == '__main__':
    main()
