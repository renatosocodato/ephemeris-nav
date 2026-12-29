#!/usr/bin/env python3
"""Write the parts of docs/ that come from the software itself; --check exits 1 when one is stale or names what does not exist.

docs/MODELS.md and docs/THREE_DIMENSIONS.md: the tables between `<!-- table: name -->` and `<!-- end -->`, from reference/.   docs/API.md: the Python functions, from their
signatures and docstrings.   docs/OUTPUTS.md is only checked: every table and column it names is in the demonstration bundle."""
import glob, importlib, inspect, os, re, sys
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'python'))
doc = lambda n: os.path.join(HERE, 'docs', n); ref = lambda *p: pd.read_csv(os.path.join(HERE, 'reference', *p))
SPEC = os.path.join(HERE, 'spec', 'metrics.yaml')
PUBLIC = [('Reading and checking', ['ingest.read_long_table', 'ingest.read_workbook_single', 'ingest.read_workbook_pair', 'imagej.read_imagej', 'imagej.write_imagej', 'ingest.validate', 'ingest.summary', 'ingest.combine', 'core.read_dataset']),
          ('Computing', ['core.compute', 'bundle.build', 'bundle.finalize', 'invariants.run']), ('Simulated instruments', ['twin.observe', 'twin.freeze', 'twin.write']),
          ('Several bundles', ['warehouse.add', 'warehouse.catalog', 'warehouse.query', 'warehouse.reference', 'warehouse.collapse', 'warehouse.remove'])]


def md(head, rows):
    return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)] + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows])


def names():
    """Card names; a column such as n5.msd.lag1 takes the name of the card n5.msd."""
    import yaml
    N = {'%s.%s' % (lv['id'].lower(), c['id']): c['name'] for lv in yaml.safe_load(open(SPEC, encoding='utf-8'))['levels'] for c in lv['metrics']}
    return lambda k: N.get(k) or '%s, lag 1' % N[k.rsplit('.', 1)[0]]


pct = lambda v: '%.0f%%' % (100 * v); signed = lambda v: ('+' if v > 0.005 else '\u2212' if v < -0.005 else '') + pct(abs(v))
span = lambda x: ' to '.join(dict.fromkeys(map(pct, x)))


def recovery():
    d = ref('recovery', 'recovery_curves.csv').query('frame_interval == 1 and n_frames == 60'); S = sorted(d.sigma.unique()); n = names(); M = {'persistent': 'persistent walk', 'run_pause': 'run and pause', 'tether': 'tethered tip', 'biased': 'biased walk'}
    return md(['metric', 'model'] + ['σ %g µm' % s for s in S], [[n(k), M[m]] + [signed(g[g.sigma == s].rel_bias.iloc[0]) for s in S] for (m, k), g in d.groupby(['model', 'metric'], sort=False)])


def falsepos():
    d = ref('recovery', 'false_positive_at_zero.csv').query('n_per_group == 36'); n = names(); g = d.pivot(index='metric', columns='scenario', values='coverage_ci90').drop('n3.pause_fraction').sort_values('doubled_error', kind='stable')
    return md(['metric', 'same marking error', 'error doubled in one group'], [[n(k), pct(r.same_error), pct(r.doubled_error)] for k, r in g.iterrows()])


def sbc():
    d = ref('recovery', 'sbc_summary.csv').pivot(index='scenario', columns='parameter', values='coverage_90').loc[lambda x: ['no marking error', 'marking error known', 'marking error ignored', 'small design, error known']]
    L = {'no marking error': '5 tracks of 60 frames, no marking error', 'marking error known': 'the same, σ 0.2 µm, included in the inference', 'marking error ignored': 'the same, σ 0.2 µm, ignored by the inference', 'small design, error known': '1 track of 15 frames, σ 0.2 µm, included'}
    return md(['simulated data', 'truth inside the 90% interval, stiffness', 'diffusion'], [[L[k], pct(r.k), pct(r.D)] for k, r in d.iterrows()])


def sbi():
    W = {'k': 'stiffness of the tether', 'D': 'diffusion', 'f0': 'pull of the target', 'lambda': 'reach of the pull', 'v0': 'growth speed', 'v_s': 'shrinkage speed', 'c0': 'catastrophe rate', 'rescue': 'rescue rate', 'tauA': 'activation time', 'tauI': 'inhibition time',
         'gain': 'gain', 'K': 'half-saturation', 'pool': 'size of the pool', 'f_r': 'strength of the avoidance', 'nu': 'nucleation rate', 'kc': 'capping rate', 'F': 'load'}; rows = []
    for k in range(2, 8):
        for p, g in ref('sbi', 'rung%d_sbc_summary.csv' % k).groupby('parameter', sort=False):
            a, b = (g[g.sigma == s].iloc[0] for s in (0, 0.3)); rows.append([k, W[p], pct(a.coverage90), pct(b.coverage90), '%.2f' % a.mean_contraction, '%.2f' % b.mean_contraction])
    return md(['rung', 'parameter', 'coverage, σ 0', 'coverage, σ 0.3 µm', 'learned, σ 0', 'learned, σ 0.3 µm'], rows)


def rung3():
    d = ref('recovery', 'rung3_resolution.csv'); D = [(1, 0), (1, 0.1), (1, 0.2), (2, 0), (2, 0.2)]; V = {'polymerisation': 'polymerisation', 'supply': 'supply', 'load': 'load'}
    return md(['limit', 'protrusions'] + ['%d min, σ %g µm' % x for x in D], [[V[v], n] + [pct(d[(d.variant == v) & (d.n_tracks == n) & (d.frame_interval == f) & (d.sigma == s)].correct.iloc[0]) for f, s in D] for v in V for n in (10, 40)])


def rung5():
    d = ref('recovery', 'rung5_recovery.csv').groupby(['n_cells', 'module']).coupling_interval_below_zero.agg(['min', 'max']); f = lambda n, m: span(d.loc[(n, m)])
    return md(['cells', 'one shared pool', 'independent tips (false calls)'], [[n, f(n, 'shared pool'), f(n, 'independent tips')] for n in sorted(d.index.levels[0])])


def rung6():
    d = ref('recovery', 'rung6_recovery.csv').groupby('n_cells')[['tiling_called', 'false_call']].agg(['min', 'max'])
    return md(['cells', 'tiling cells called', 'false calls'], [[n, span(r.iloc[:2]), span(r.iloc[2:])] for n, r in d.iterrows()])


def space_designs():
    """The same studies in the plane and in space, one line per question."""
    two = lambda f, *k: (ref('recovery', f), ref('space', 'recovery', f)); L = []; n = names(); lo = lambda x: '%s to %s' % (pct(min(x)), pct(max(x))) if pct(min(x)) != pct(max(x)) else pct(min(x))
    def row(q, F, *T): L.append([q] + [F(t) for t in T])
    c = two('recovery_curves.csv'); at = lambda m, s: lambda d: signed(d.query('frame_interval == 1 and n_frames == 60 and model == "persistent"').query('metric == "%s" and sigma == %s' % (m, s)).rel_bias.iloc[0])
    for m in ('n3.mean_speed', 'n5.msd.lag1'): row('bias of %s, σ 0.1 µm' % n(m).lower(), at(m, 0.1), *c)
    row('90% interval holds the truth, stiffness and diffusion of the tether, marking error known', lambda d: lo(d[d.scenario == 'marking error known'].coverage_90), *two('sbc_summary.csv'))
    row('one of two equal groups marked with twice the error: 90% interval of their difference holds zero, 36 tracks a group', lambda d: lo(d.query('n_per_group == 36 and scenario == "doubled_error"').coverage_ci90), *two('false_positive_at_zero.csv'))
    for v in ('supply', 'load'): row('rung 3: %s named as the limit, 40 protrusions, 1 min, σ 0.1 µm' % v, lambda d: pct(d[d.variant == v].query('n_tracks == 40 and frame_interval == 1 and sigma == 0.1').correct.iloc[0]), *two('rung3_resolution.csv'))
    row('rung 4: diffusivity of the cue read over the true one, tip that adapts', lambda d: '%.1f' % (d[(d.module == 'adapting') & d.pool].D_cue_median.median() / 20), *two('rung4_recovery.csv'))
    row('rung 5: one shared pool called, 20 cells', lambda d: lo(d[(d.n_cells == 20) & (d.module == 'shared pool')].coupling_interval_below_zero), *two('rung5_recovery.csv'))
    row('rung 6: tiling called, 4 fields, 3 tips a cell', lambda d: lo(d[d.n_fields == 4].tiling_called), *two('rung6_recovery.csv'))
    t = ref('space', 'recovery', 'rung6_tips.csv')
    for k in sorted(t.tips_per_cell.unique()): g = t[t.tips_per_cell == k]; L.append(['the same, %d tips a cell (1 to 4 fields); false calls' % k, 'not run', '%s; %s' % (lo(g.tiling_called), lo(g.false_call))])
    s = [pd.concat([ref(*p, 'rung%d_sbc_summary.csv' % k) for k in range(2, 8)]) for p in (('sbi',), ('space', 'sbi'))]
    row('models fitted by simulation, rungs 2 to 7: 90% interval holds the truth', lambda d: lo(d.coverage90), *s)
    return md(['question', 'in the plane', 'in space'], L)


def models(s):
    return re.sub(r'<!-- table: (\w+) -->\n.*?<!-- end -->', lambda m: '<!-- table: %s -->\n%s\n<!-- end -->' % (m.group(1), globals()[m.group(1)]()), s, flags=re.S)


def api(s):
    out = []
    for title, L in PUBLIC:
        out.append('### %s\n' % title)
        for q in L:
            mod, f = q.split('.'); fn = getattr(importlib.import_module('ephemeris_nav.' + mod), f); d = inspect.getdoc(fn)
            if not d:
                sys.exit('%s has no docstring' % q)
            out.append('**`%s%s`**\n\n%s\n' % (q, inspect.signature(fn), re.sub(r'\s*\n\s*', ' ', d)))
    return re.sub(r'<!-- functions -->\n.*?<!-- end -->', lambda m: '<!-- functions -->\n%s\n<!-- end -->' % '\n'.join(out), s, flags=re.S)


def outputs():
    """Names in docs/OUTPUTS.md that the demonstration bundle lacks."""
    B = os.path.join(HERE, 'examples', 'demo_bundle', 'tables'); s = open(doc('OUTPUTS.md'), encoding='utf-8').read(); T = {os.path.basename(f).rsplit('.', 1)[0] for f in glob.glob(os.path.join(B, '*', '*'))} | {os.path.basename(f) for f in glob.glob(os.path.join(B, '*', '*'))}; bad = []
    sec = lambda a, b: s.split(a)[1].split(b)[0]; ticks = lambda x: re.findall(r'`([^`]+)`', x)
    for row in (sec('## Tables\n', '### Columns') + sec('### Model tables\n', '\nA table is absent')).splitlines():
        for t in ticks(row.split('|')[2 if row.count('|') == 4 else 1] if row.count('|') >= 3 else ''):
            if not t.endswith('/') and not any(re.fullmatch(t.replace('*', '.*'), x) for x in T):
                bad.append('table ' + t)
    C = set().union(*(pd.read_csv(os.path.join(B, *f), nrows=1).columns for f in (('metrics', 'track_metrics_long.csv'), ('summaries', 'contrasts.csv'), ('models', 'tissue_cells.csv'), ('models', 'invariants.csv'))))
    return bad + ['column ' + c for row in sec('### Columns to know\n', '### Model').splitlines() if row.count('|') == 3 for c in ticks(row.split('|')[1]) if c not in C]


if __name__ == '__main__':
    bad = outputs()
    for f, make in (('MODELS.md', models), ('THREE_DIMENSIONS.md', models), ('API.md', api)):
        old = open(doc(f), encoding='utf-8').read(); new = make(old)
        if '--check' in sys.argv:
            bad += [] if old == new else ['%s is stale, run tools/make_docs.py' % f]
        else:
            open(doc(f), 'w', encoding='utf-8', newline='\n').write(new)
    print('docs: %s' % ('; '.join(bad) or 'agree with the software')); sys.exit(1 if bad else 0)
