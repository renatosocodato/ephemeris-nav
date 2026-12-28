#!/usr/bin/env python3
"""The version of the software in one act: python3 tools/set_version.py 0.1.0rc3   (or 0.1.0). Without an argument it prints where each place stands.

Each language writes a release candidate its own way: 0.1.0rc3 in Python, 0.1.0-rc3 in Julia, the specification and the citation, and in R, which has no
candidates, the release before it with .9003 at the end, so that the release itself is always later. tools/check_spec.py compares all the places."""
import datetime, os, re, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SPEC = ('metrics', 'data_contract', 'architecture', 'outputs', 'theme', 'verification')
FORM = r'(\d+)\.(\d+)\.(\d+)(?:-?rc(\d+))?'


def forms(v):
    """The version as Python, as Julia and the rest, and as R write it."""
    m = re.fullmatch(FORM, v)
    if not m:
        sys.exit('a version is 1.2.3 or 1.2.3rc4, not %s' % v)
    a, b, c, rc = (int(x) if x else None for x in m.groups()); base = '%d.%d.%d' % (a, b, c)
    if rc is None:
        return base, base, base
    before = '%d.%d.%d' % (a, b, c - 1) if c else '%d.%d.0' % (a, b - 1) if b else '%d.9999.0' % (a - 1) if a else sys.exit('0.0.0 has no candidates')
    return '%src%d' % (base, rc), '%s-rc%d' % (base, rc), '%s.%d' % (before, 9000 + rc)


PLACES = {'python/ephemeris_nav/__init__.py': (r"(?m)^(__version__ = ')([^']+)", 0), 'julia/EphemerisNav/Project.toml': (r'(?m)^(version = ")([^"]+)', 1),
          'CITATION.cff': (r'(?m)^(version: )(\S+)', 1), 'r/ephemerisnav/DESCRIPTION': (r'(?m)^(Version: )(\S+)', 2), **{'spec/%s.yaml' % s: (r'(?m)^(version: )(\S+)', 1) for s in SPEC}}


def found():
    """{file: (the version it holds, the version it should hold to agree with Python)}"""
    rd = {f: re.search(p, open(os.path.join(HERE, f), encoding='utf-8').read()).group(2) for f, (p, _) in PLACES.items()}
    want = forms(rd['python/ephemeris_nav/__init__.py']); return {f: (v, want[PLACES[f][1]]) for f, v in rd.items()}


def main():
    if len(sys.argv) == 2 and not sys.argv[1].startswith('-'):
        new = forms(sys.argv[1])
        for f, (p, k) in PLACES.items():
            q = os.path.join(HERE, f); s = open(q, encoding='utf-8').read(); s = re.sub(p, lambda m: m.group(1) + new[k], s, count=1)
            if f == 'CITATION.cff':
                s = re.sub(r'(?m)^date-released: .*$', "date-released: '%s'" % datetime.date.today().isoformat(), s)
            open(q, 'w', encoding='utf-8', newline='\n').write(s)
    elif len(sys.argv) > 1:
        sys.exit(__doc__)
    for f, (v, w) in found().items():
        print('%-40s %-14s %s' % (f, v, 'ok' if v == w else 'expected ' + w))


if __name__ == '__main__':
    main()
