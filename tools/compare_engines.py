#!/usr/bin/env python3
"""Quick comparison of some tables across Python, R and Julia on some data sets, listing the first differences (the full check is
conformance/run.py). Usage: python3 tools/compare_engines.py <table,table,...> <dataset> [<dataset> ...] [--only=r|julia]"""
import os, shutil, subprocess, sys, tempfile
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path[:0] = [os.path.join(HERE, 'python'), os.path.join(HERE, 'conformance')]
import run as C  # noqa: E402


def main():
    tables, data = sys.argv[1].split(','), [a for a in sys.argv[2:] if not a.startswith('--')]; work = tempfile.mkdtemp(prefix='nav_cmp_'); total = 0
    out = {n: [os.path.join(work, n, str(i)) for i in range(len(data))] for n in C.ENGINE}
    for v in out.values():
        for d in v:
            os.makedirs(d)
    only = [a[7:] for a in sys.argv if a.startswith('--only=')]; use = ['python'] + [n for n in ('r', 'julia') if not only or n in only]
    jobs = [(n, subprocess.Popen(C.ENGINE[n] + [x for p in zip(data, out[n]) for x in p], stderr=subprocess.PIPE, text=True)) for n in use]
    for n, p in jobs:
        e = p.communicate()[1]
        if p.returncode:
            print(n, e[-1500:]); total += 1
    for i, d in enumerate(data):
        for t in tables:
            a = C.load(out['python'][i], t); k = C.LKEYS[t]
            for n in use[1:]:
                b = C.load(out[n][i], t); bad = 0
                if len(a) != len(b):
                    print(os.path.basename(d), t, n, 'rows', len(a), len(b)); total += 1
                if not len(a) or not len(b):
                    continue
                x, y = a.copy(), b.copy()
                for z in (x, y):
                    for c in k:
                        z[c] = z[c].fillna('').astype(str)
                m = x.merge(y, on=k, how='outer', suffixes=('', '_o'), indicator=True)
                for _, r in m[m['_merge'] != 'both'].head(4).iterrows():
                    print('   only', r['_merge'], [r[c] for c in k])
                m = m[m['_merge'] == 'both']
                for c in [c for c in x.columns if c not in k]:
                    if c not in y:
                        print(n, 'lacks', c); bad += 1; continue
                    for _, r in m.iterrows():
                        u, v = r[c], r[c + '_o']; num = isinstance(u, (int, float)) and isinstance(v, (int, float))
                        if not (C.same(u, v) if num else str(u) == str(v) or (pd.isna(u) and pd.isna(v))):
                            bad += 1
                            if bad < 6:
                                print('  ', os.path.basename(d), n, t, [r[q] for q in k], c, u, v)
                print(os.path.basename(d), t, n, len(m), 'rows, differences', bad); total += bad
    shutil.rmtree(work, ignore_errors=True)
    return 1 if total else 0


if __name__ == '__main__':
    sys.exit(main())
