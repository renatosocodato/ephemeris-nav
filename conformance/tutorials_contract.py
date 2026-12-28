#!/usr/bin/env python3
"""The tutorials do what they say: every command of docs/tutorials, and every example of docs/API.md, is run, in order, in an empty directory that holds only links to the repository.

A block marked bash, python, r or julia is run and must succeed (or fail, when the text block after it is introduced by `<!-- stops -->`); the
text block that follows, if any, is what the reader is told to expect: each of its lines must appear in the output, in that order, with `...`
standing for anything. Tutorial 1 runs first, the others side by side. Usage: python3 conformance/tutorials_contract.py [--show] [--jobs 3]"""
import os, re, shutil, stat, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); T = os.path.join(HERE, 'docs', 'tutorials')
BLOCK = re.compile(r'(<!-- (?:stops|not run) -->\n)?```(bash|python|r|julia|text)\n(.*?)```', re.S)
RUN = {'bash': ['bash', '-euo', 'pipefail', '-c'], 'python': [sys.executable, '-c'], 'r': ['Rscript', '-e'], 'julia': ['julia', '--startup-file=no', '--project=julia/EphemerisNav', '-e']}
LINKS = ['examples', 'spec', 'r', 'julia', 'python', 'reference', 'docs']


def missing(want, got):
    """The first expected line that the output lacks, reading both downwards; None when all are there."""
    sq = lambda s: re.sub(r'\s+', ' ', s).strip(); G = [sq(g) for g in got.splitlines()]; i = 0
    for w in filter(None, map(sq, want.splitlines())):
        if w == '...':
            continue
        p = re.compile('.*'.join(map(re.escape, w.split('...'))) + '$')
        while i < len(G) and not p.match(G[i]):
            i += 1
        if i == len(G):
            return w
        i += 1
    return None


def tutorial(name, root, env, show):
    txt = open(os.path.join(T, name), encoding='utf-8').read(); B = [m.groups() for m in BLOCK.finditer(txt)]; bad = []; n = 0; t0 = time.time(); log = []
    for k, (mark, lang, body) in enumerate(B):
        if lang == 'text' or 'not run' in (mark or ''):
            continue
        r = subprocess.run(RUN[lang] + [body], cwd=root, env=dict({k: v for k, v in env.items() if k != 'LC_ALL'}, LC_COLLATE='C') if lang == 'bash' else env, capture_output=True, text=True, encoding='utf-8', errors='replace'); out = r.stdout + r.stderr; n += 1; log.append('$ %s\n%s' % (body.strip(), out)); stops = 'stops' in (mark or '')
        if (r.returncode != 0) != stops:
            bad.append('%s\n    exit %d: %s' % (body.strip()[:300], r.returncode, out.strip()[-600:])); break
        if k + 1 < len(B) and B[k + 1][1] == 'text':
            w = missing(B[k + 1][2], out)
            if w:
                bad.append('%s\n    the output lacks: %s\n    it was: %s' % (body.strip()[:200], w, out.strip()[-900:]))
    if show:
        print('===== %s\n%s' % (name, '\n'.join(log)))
    print('  %-34s %2d blocks run, %3.0f s  %s' % (os.path.basename(name), n, time.time() - t0, 'ok' if not bad else 'FAIL\n  ' + '\n  '.join(bad)), flush=True); return not bad


def main():
    jobs = int(sys.argv[sys.argv.index('--jobs') + 1]) if '--jobs' in sys.argv else 3; show = '--show' in sys.argv; root = tempfile.mkdtemp(prefix='navigator_tutorials_')
    try:
        print('tutorials')
        c = subprocess.run([sys.executable, os.path.join(HERE, 'tools', 'make_command_reference.py'), '--check'], capture_output=True, text=True, encoding='utf-8', errors='replace'); print('  ' + (c.stdout + c.stderr).strip())
        k = subprocess.run([sys.executable, os.path.join(HERE, 'tools', 'make_docs.py'), '--check'], capture_output=True, text=True, encoding='utf-8', errors='replace'); print('  ' + (k.stdout + k.stderr).strip()[-600:])
        for d in LINKS:
            os.symlink(os.path.join(HERE, d), os.path.join(root, d))
        os.mkdir(os.path.join(root, 'bin')); sh = os.path.join(root, 'bin', 'ephemeris-nav'); open(sh, 'w', encoding='utf-8', newline='\n').write('#!/bin/sh\nPYTHONPATH="%s" exec "%s" -m ephemeris_nav "$@"\n' % (os.path.join(HERE, 'python'), sys.executable)); os.chmod(sh, os.stat(sh).st_mode | stat.S_IXUSR)
        env = dict(os.environ, PATH=os.path.join(root, 'bin') + os.pathsep + os.environ['PATH'], COLUMNS='200', PYTHONPATH=os.path.join(HERE, 'python')); N = sorted(f for f in os.listdir(T) if re.match(r'\d', f)) + [os.path.join('..', 'API.md')]; first = tutorial(N[0], root, env, show); ok = [first]
        if first:
            with ThreadPoolExecutor(jobs) as pool:
                ok += list(pool.map(lambda f: tutorial(f, root, env, show), N[1:]))
    finally:
        shutil.rmtree(root, ignore_errors=True)
    good = all(ok) and c.returncode == 0 and k.returncode == 0; print('tutorials: %s' % ('passed, %d of %d' % (sum(ok), len(N)) if good else 'FAILED')); return 0 if good else 1


if __name__ == '__main__':
    sys.exit(main())
