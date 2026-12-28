#!/usr/bin/env python3
"""The package works away from the repository. The wheel is built, installed in an environment of its own, made read-only, and used from another
directory: the tutorial files come out of it, the demonstration data give the tables of examples/demo_bundle cell by cell, the figures are drawn, and
nothing inside the package changes. The paths have a space. Nothing is downloaded: the dependencies are those of this Python; with --clean the environment
starts empty and pip fetches them, as on the machine of a new user.

Usage: python3 conformance/package_contract.py [--no-figures] [--clean]          (exit code 1 on any failure)"""
import glob, hashlib, os, shutil, stat, subprocess, sys, tempfile, venv
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); fail = []


def check(what, ok, detail=''):
    print('  %-104s %s' % (what, 'ok' if ok else 'FAIL  ' + str(detail)[-600:])); fail.extend([] if ok else [what])


def hashes(d):
    return {os.path.relpath(f, d): hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in glob.glob(os.path.join(d, '**', '*'), recursive=True) if os.path.isfile(f) and '__pycache__' not in f}


def read_only(d, yes):
    for r, _, fs in os.walk(d):
        for p in [r] + [os.path.join(r, f) for f in fs]:
            m = os.stat(p).st_mode; os.chmod(p, m & ~0o222 if yes else m | stat.S_IWUSR)


def tables_equal(a, b, tol=1e-9):
    A, B = ({os.path.relpath(f, d) for f in glob.glob(os.path.join(d, '*', '*.csv'))} for d in (a, b)); bad = sorted(A ^ B); n = 0
    for f in sorted(A & B):
        if open(os.path.join(a, f), encoding='utf-8').read() == open(os.path.join(b, f), encoding='utf-8').read():
            n += 1; continue
        x, y = (pd.read_csv(os.path.join(d, f), keep_default_na=False, dtype=str) for d in (a, b))
        if list(x) != list(y) or len(x) != len(y):
            bad.append(f + ': shape'); continue
        for c in x:
            d = x[c] != y[c]
            if d.any():
                u, v = pd.to_numeric(x.loc[d, c], errors='coerce'), pd.to_numeric(y.loc[d, c], errors='coerce')
                if not ((u - v).abs() <= tol * v.abs().clip(lower=1)).all():
                    bad.append('%s: %s' % (f, c))
        n += 1
    return n, bad


def main():
    clean = '--clean' in sys.argv; print('package'); tmp = tempfile.mkdtemp(prefix='nav pkg '); env = {k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'EPHEMERIS_NAV_REFERENCE')}; env['PYTHONDONTWRITEBYTECODE'] = '1'; site = None
    sh = lambda *c, cwd=tmp, **k: subprocess.run(c, cwd=cwd, env=dict(env, **k), capture_output=True, text=True, encoding='utf-8', errors='replace')
    try:
        src = os.path.join(tmp, 'src'); os.mkdir(src)
        for n in ('pyproject.toml', 'MANIFEST.in', 'README.md', 'LICENSE', 'NOTICE', 'python/ephemeris_nav', 'spec', 'reference', 'r', 'julia', 'examples/tutorial'):
            p, q = os.path.join(HERE, n), os.path.join(src, n); os.makedirs(os.path.dirname(q), exist_ok=True)
            shutil.copytree(p, q, ignore=shutil.ignore_patterns('__pycache__')) if os.path.isdir(p) else shutil.copyfile(p, q)
        r = sh(sys.executable, '-m', 'pip', 'wheel', src, '--no-deps', '-w', tmp, *([] if clean else ['--no-build-isolation', '--no-index'])); W = glob.glob(os.path.join(tmp, '*.whl'))
        check('the wheel is built', r.returncode == 0 and len(W) == 1, r.stdout + r.stderr)
        if not W:
            return 1
        shutil.rmtree(src); V = os.path.join(tmp, 'env'); venv.create(V, with_pip=True, system_site_packages=not clean); bin_ = os.path.join(V, 'Scripts' if os.name == 'nt' else 'bin'); py = os.path.join(bin_, 'python'); nav = os.path.join(bin_, 'ephemeris-nav')
        r = sh(py, '-m', 'pip', 'install', *([] if clean else ['--no-deps', '--no-index', '--force-reinstall']), W[0])
        q = sh(py, '-c', 'import ephemeris_nav, os; print(os.path.dirname(ephemeris_nav.__file__))'); site = q.stdout.strip()
        check('it is installed, and Python finds it there', r.returncode == 0 and os.path.realpath(site).startswith(os.path.realpath(V)), r.stderr + site)
        r = sh(nav, 'doctor', '--no-julia'); print('    ' + r.stdout.strip().replace('\n', '\n    ')); check('doctor finds the core ready', r.returncode == 0, r.stdout + r.stderr)
        read_only(site, True); before = hashes(site)
        r = sh(nav, 'example', '.'); r2 = sh(nav, 'example', '.')
        check('example writes the files of the tutorials once, and never over another', r.returncode == 0 and os.path.exists(os.path.join(tmp, 'spec', 'acquisition_template.yaml')) and r2.returncode == 1, r.stdout + r.stderr + r2.stdout)
        r = sh(nav, 'ingest', 'long_table', '--meta', 'examples/tutorial/metadata.yaml', '--out', 'tut', 'examples/tutorial/marks.csv')
        check('the tutorial marks are read', r.returncode == 0 and 'validation: PASS' in r.stdout, r.stdout + r.stderr)
        demo = shutil.copytree(os.path.join(HERE, 'examples', 'demo_dataset'), os.path.join(tmp, 'demo'))
        stored = os.path.join(HERE, 'examples', 'demo_bundle'); shutil.copytree(os.path.join(stored, 'tables'), os.path.join(tmp, 'drawn', 'tables')); fig = '--no-figures' not in sys.argv
        with ThreadPoolExecutor(2) as pool:                    # the tables from the data, and the figures from the stored tables, at the same time
            a = pool.submit(sh, nav, 'run', demo, '--out', 'bundle', '--no-figures'); b = pool.submit(sh, nav, 'figures', 'drawn') if fig else None
        r = a.result(); check('the demonstration data give a bundle', r.returncode == 0, r.stdout + r.stderr)
        n, bad = tables_equal(os.path.join(tmp, 'bundle', 'tables'), os.path.join(stored, 'tables')); check('its %d tables are those of examples/demo_bundle' % n, n > 50 and not bad, bad)
        if fig:
            r = b.result(); F, G = ({os.path.relpath(f, d) for f in glob.glob(os.path.join(d, '**', '*.svg'), recursive=True)} for d in (os.path.join(tmp, 'drawn', 'figures'), os.path.join(stored, 'figures')))
            check('the %d figures are drawn by the scripts of the package' % len(F), r.returncode == 0 and F == G and len(F) > 50, r.stderr + str(sorted(F ^ G)))
        r = sh(nav, 'recovery'); check('a command that rewrites the reference tables stops without a directory of the user', r.returncode == 1 and 'EPHEMERIS_NAV_REFERENCE' in r.stderr, r.stdout + r.stderr)
        r = sh(py, '-c', 'from ephemeris_nav import paths; print(paths.writable_reference())', EPHEMERIS_NAV_REFERENCE=os.path.join(tmp, 'mine')); check('and starts from a copy of the shipped tables in that directory', r.returncode == 0 and os.path.exists(os.path.join(tmp, 'mine', 'recovery', 'recovery_curves.csv')), r.stderr)
        check('nothing inside the package changed', hashes(site) == before)
    finally:
        if site and site.startswith(tmp) or site and os.path.realpath(site).startswith(os.path.realpath(tmp)):
            read_only(site, False)
        shutil.rmtree(tmp, ignore_errors=True)
    print('package: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail))); return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
