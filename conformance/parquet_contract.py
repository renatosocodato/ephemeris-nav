#!/usr/bin/env python3
"""Parquet in R, both ways: what R writes Python reads with the same types, values and missing values as R's CSV; what Python wrote
in the demonstration bundle R reads and writes back unchanged.

Usage: python3 conformance/parquet_contract.py      (needs the R package nanoparquet)
"""
import glob, os, shutil, subprocess, sys, tempfile
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav.paths import EXACT  # noqa: E402
fail = []


def check(name, ok, detail=''):
    print('  %-74s %s%s' % (name, 'ok' if ok else 'FAIL', ('  ' + detail) if (detail and not ok) else ''))
    if not ok:
        fail.append(name)


def differ(a, b):
    """Why two tables differ (exact values; missing equals missing), or ''."""
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return 'shape %s %s' % (a.shape, b.shape)
    for c in a.columns:
        x, y = a[c], b[c]
        if pd.api.types.is_numeric_dtype(x) != pd.api.types.is_numeric_dtype(y):
            return '%s: %s against %s' % (c, x.dtype, y.dtype)
        same = (x == y) | (x.isna() & y.isna())
        if not same.all():
            return '%s: %d cells' % (c, int((~same).sum()))
    return ''


def main():
    print('parquet in R')
    tmp = tempfile.mkdtemp(prefix='nav_pq_')
    try:
        names = ['cell', 'event', 'landscape']; a = []
        for n in names:
            a += [os.path.join(HERE, 'fixtures', 'analytic', n), os.path.join(tmp, n)]
        r = subprocess.run(['Rscript', os.path.join(HERE, 'r', 'run_navigator.R')] + a + ['--parquet'], capture_output=True, text=True, encoding='utf-8', errors='replace')
        n = nulls = 0; bad = [] if r.returncode == 0 else [r.stderr[-400:]]
        for p in sorted(glob.glob(os.path.join(tmp, '*', '*.parquet'))):
            q = pd.read_parquet(p); num = [k for k in q.columns if pd.api.types.is_numeric_dtype(q[k])]     # booleans count as numbers here
            c = pd.read_csv(p[:-8] + '.csv', keep_default_na=False, na_values={k: ['', 'NA'] for k in num}, **EXACT,
                            dtype={k: str for k in q.columns if k not in num})
            d = differ(q, c); n += 1; nulls += int(q.isna().sum().sum())
            if d:
                bad.append('%s: %s' % (os.path.relpath(p, tmp), d))
        check('Python reads the %d tables R wrote, equal to their CSV (%d missing values)' % (n, nulls), n > 0 and nulls > 0 and not bad, '; '.join(bad[:3]))
        src = sorted(glob.glob(os.path.join(HERE, 'examples', 'demo_bundle', 'tables', '*', '*.parquet')))
        lst = os.path.join(tmp, 'pairs.csv'); pd.DataFrame(dict(a=src, b=[os.path.join(tmp, 'back%03d.parquet' % i) for i in range(len(src))])).to_csv(lst, index=False, lineterminator='\n')
        code = 'source("%s"); p <- read.csv("%s"); for (i in seq_len(nrow(p))) nav_write_parquet(nav_read_table(sub("[.]parquet$", "", p$a[i])), p$b[i])' % (
            os.path.join(HERE, 'r', 'ephemerisnav', 'R', 'parquet.R').replace(os.sep, '/'), lst.replace(os.sep, '/'))
        rs = os.path.join(tmp, 'back.R'); open(rs, 'w', encoding='utf-8', newline='\n').write(code)
        r = subprocess.run(['Rscript', rs], capture_output=True, text=True, encoding='utf-8', errors='replace'); bad = [] if r.returncode == 0 else [r.stderr[-400:]]
        if not bad:
            for i, p in enumerate(src):
                d = differ(pd.read_parquet(p), pd.read_parquet(os.path.join(tmp, 'back%03d.parquet' % i)))
                if d:
                    bad.append('%s: %s' % (os.path.basename(p), d))
        check('R reads the %d tables of the demonstration bundle and writes them back unchanged' % len(src), len(src) > 0 and not bad, '; '.join(bad[:3]))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('parquet in R: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail)))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
