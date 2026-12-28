#!/usr/bin/env python3
"""Resolve every DOI of spec/verification.yaml at Crossref and print what it points to.
Sends only the DOI. Usage: python3 tools/check_dois.py [--json docs/checks/doi_check.json]"""
import json, os, sys, time, urllib.request, urllib.parse
import yaml
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
v = yaml.safe_load(open(os.path.join(HERE, 'spec', 'verification.yaml'), encoding='utf-8'))
seen, out = {}, []
for e in v['entries']:
    for c in e.get('citations', []):
        seen.setdefault(c['doi'], c['ref'])
for doi, ref in seen.items():
    url = 'https://api.crossref.org/works/' + urllib.parse.quote(doi)
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'doi-check/0.1'})
        m = json.load(urllib.request.urlopen(req, timeout=30))['message']
        au = m.get('author', [{}])[0].get('family', '') if m.get('author') else ''
        yr = (m.get('issued', {}).get('date-parts') or [[None]])[0][0]
        title = (m.get('title') or [''])[0]
        jn = (m.get('container-title') or [''])[0]
        ok = (au.lower()[:5] in ref.lower()) if au else None
        out.append(dict(doi=doi, ref=ref, resolved=True, first_author=au, year=yr, title=title, container=jn, first_author_matches_ref=ok))
    except Exception as ex:
        out.append(dict(doi=doi, ref=ref, resolved=False, error=str(ex)[:80]))
    time.sleep(0.15)
bad = [o for o in out if not o['resolved'] or o.get('first_author_matches_ref') is False or (o.get('year') and str(o['year']) not in o['ref'])]
print('%d DOIs; resolved %d; to look at %d' % (len(out), sum(o['resolved'] for o in out), len(bad)))
for o in bad:
    print('  ', o['doi'], '|', o['ref'], '->', o.get('first_author'), o.get('year'), (o.get('title') or o.get('error') or '')[:70])
if '--json' in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index('--json') + 1], 'w', encoding='utf-8', newline='\n'), indent=1)
