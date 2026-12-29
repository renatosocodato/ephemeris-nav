#!/usr/bin/env python3
"""Every figure of a bundle is drawn for data that are correct but small or awkward (conformance/awkward.py); needs R.

Usage: python3 conformance/figures_contract.py [kind ...]
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'conformance'))
import awkward  # noqa: E402

ATLAS = {'awkward': True, 'small': True, 'bare': False, 'short': False, 'space': True}               # data that must also give the page of six panels


def one(kind, tmp):
    """The faults of one data set: figures that failed, are empty, or lack one of their three formats."""
    out = os.path.join(tmp, kind + '_bundle'); env = dict(os.environ, PYTHONPATH=os.path.join(HERE, 'python'), PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1'); t = time.time()
    r = subprocess.run([sys.executable, '-m', 'ephemeris_nav', 'run', awkward.make(kind, os.path.join(tmp, kind)), '--out', out, '--no-twin'], capture_output=True, text=True, encoding='utf-8', errors='replace', env=env)
    bad = [] if r.returncode == 0 else ['exit %d: %s' % (r.returncode, (r.stderr or r.stdout).strip()[-600:])]
    bad += re.findall(r'^.*(?:Error|RuntimeWarning).*$', r.stdout + r.stderr, re.M)[:5]
    F = [os.path.join(d, f) for d, _, fs in os.walk(os.path.join(out, 'figures')) for f in fs]; stems = {os.path.splitext(f)[0] for f in F if f.endswith(('.pdf', '.svg', '.png'))}
    bad += ['%s lacks %s' % (os.path.relpath(s, out), e) for s in sorted(stems) for e in ('.pdf', '.svg', '.png') if not os.path.exists(s + e) or os.path.getsize(s + e) < 500]
    if len(stems) < 10:
        bad.append('only %d figures' % len(stems))
    if ATLAS[kind] != any(os.path.basename(s) == 'atlas' for s in stems):
        bad.append('the page of six panels is %s' % ('missing' if ATLAS[kind] else 'drawn without its data'))
    return kind, len(stems), time.time() - t, bad


def main():
    if not shutil.which('Rscript'):
        print('figures of awkward data: skipped, R is not installed'); return 0
    kinds = sys.argv[1:] or list(ATLAS); tmp = tempfile.mkdtemp(prefix='nav_figs_'); n = 0
    try:
        with ThreadPoolExecutor(2) as pool:
            for kind, k, s, bad in pool.map(lambda q: one(q, tmp), kinds):
                print('  %-8s %3d figures, %2.0f s   %s' % (kind, k, s, 'ok' if not bad else 'FAIL')); n += len(bad)
                for b in bad:
                    print('      ' + b)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('figures of awkward data: %s' % ('passed' if not n else '%d faults' % n)); return 1 if n else 0


if __name__ == '__main__':
    sys.exit(main())
