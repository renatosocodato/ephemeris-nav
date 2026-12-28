#!/usr/bin/env python3
"""Write docs/COMMANDS.md from the parser of the command line; --check exits 1 when the file is not what the parser says."""
import argparse, os, sys
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'python')); OUT = os.path.join(HERE, 'docs', 'COMMANDS.md')
from ephemeris_nav.__main__ import parser
GROUPS = [('Every day', ['doctor', 'ingest', 'validate', 'run', 'figures', 'finish', 'summary', 'example']), ('Between data sets and formats', ['export', 'combine', 'compare', 'warehouse']),
          ('Reference tables of the software (only after a change of the code; most take minutes to hours)', None)]


def subs(p):
    a = [x for x in p._actions if isinstance(x, argparse._SubParsersAction)]
    return ({}, {}) if not a else (a[0].choices, {c.dest: c.help or '' for c in a[0]._choices_actions})


def block(name, p, text):
    usage = [name]; rows = []
    for x in p._actions:
        if x.dest == 'help' or isinstance(x, argparse._SubParsersAction):
            continue
        flag = '' if not x.option_strings else x.option_strings[-1]; val = '' if x.nargs == 0 else ('{%s}' % ','.join(map(str, x.choices)) if x.choices else '<%s>' % x.dest.replace('_', '-')) + (' ...' if x.nargs == '+' else '')
        u = ' '.join(z for z in (flag, val) if z); usage.append(u if x.required or not flag else '[%s]' % u)
        if x.help:
            rows.append('- `%s`: %s%s' % (flag or x.dest, x.help, '' if x.default in (None, False) or not flag else ' (default %s)' % x.default))
    return '### `ephemeris-nav %s`\n\n%s\n\n```\nephemeris-nav %s\n```\n%s\n' % (name, (text[:1].upper() + text[1:]).rstrip('.') + '.', ' '.join(usage), '\n' + '\n'.join(rows) + '\n' if rows else '')


def text():
    P, H = subs(parser()); seen = set(); out = ['# Commands\n\nWritten by `tools/make_command_reference.py` from the command line itself; do not edit. In a clone without installation, use\n`python3 -m ephemeris_nav` from `python/`. Every command prints what it wrote and exits with 1 when it stops.\n']
    for title, names in GROUPS:
        names = names or [n for n in P if n not in seen]; out.append('## %s\n' % title)
        for n in names:
            seen.add(n); Q, G = subs(P[n])
            out += [block('%s %s' % (n, k), Q[k], G[k]) for k in Q] if Q else [block(n, P[n], H[n])]
    assert not set(P) - seen; return '\n'.join(out).rstrip() + '\n'


if __name__ == '__main__':
    t = text()
    if '--check' in sys.argv:
        ok = os.path.exists(OUT) and open(OUT, encoding='utf-8').read() == t; print('docs/COMMANDS.md: %s' % ('agrees with the command line' if ok else 'STALE, run tools/make_command_reference.py')); sys.exit(0 if ok else 1)
    open(OUT, 'w', encoding='utf-8', newline='\n').write(t); print('docs/COMMANDS.md')
