"""Readers and writers of the tracks of ImageJ/Fiji: MTrackJ data files and the three files TrackMate writes.

  read_imagej(files, meta, out)                  -> report; the format of each file is told by its content
  write_imagej(dataset, out, form, pixel_size)   -> files, metadata; form: mtrackj | trackmate | trackmate_simple | trackmate_csv

Formats, from the page and source of MTrackJ and the source of TrackMate:
mtrackj            text, `Point id x y z t c` under Track, Cluster and Assembly; x and y in pixels, frames from 1; an Offset line is added on loading.
trackmate          the session (root TrackMate): spots by identifier, edges between them, the visible tracks in FilteredTracks; calibrated; frames from 0.
trackmate_simple   "Export tracks to XML" (root Tracks): one particle per track, detections t, x, y, z; calibrated; frames from 0; no identifiers.
trackmate_csv      the table of spots: from version 7 on, three more header rows, the last with the units; before, one header row and TRACK_ID None.
z is the position in the calibrated unit in the files of TrackMate and the number of the slice in MTrackJ (and in an image without calibration), so there
`imagej.slice_spacing` gives the distance between two slices. With n_dim 2, tracks whose z varies stop the reader unless the metadata declares z: project.
Canonical frames follow the numbering that ImageJ shows, from 1, so one is added to the frames of TrackMate.

A tracking file does not say which animal, cell or structure a track is: the section `imagej` of the metadata file does (spec/acquisition_template.yaml).
The pixel size and the frame interval written in a file are kept in the sidecar (`source_calibration`) and never used; a pixel size that contradicts
the declared one stops the reader, as does everything else that would need a guess. Nothing is written when a fault is found.
"""
import csv
import math
import os
import re
import xml.etree.ElementTree as ET
from collections import defaultdict

import pandas as pd

from .paths import EXACT, TEXT
import yaml

from . import ingest
from .ingest import ReadError

UNITS = {'um': 'um', '\u00b5m': 'um', '\u03bcm': 'um', 'micron': 'um', 'microns': 'um', 'micrometer': 'um', 'micrometre': 'um', 'nm': 'nm', 'mm': 'mm', 'pixel': 'pixel', 'pixels': 'pixel', 'px': 'pixel'}
FORMS = {'mtrackj': '.mdf', 'trackmate': '.xml', 'trackmate_simple': '.xml', 'trackmate_csv': '.csv'}


def _unit(u):
    u = (u or '').strip().strip('()').strip(); return UNITS.get(u.lower(), u)


def _frame(v, where, bad):
    try:
        f = float(v)
    except (TypeError, ValueError):
        f = math.nan
    if not math.isfinite(f) or abs(f - round(f)) > 1e-6:
        bad.append('%s: frame %r is not an integer' % (where, v)); return None
    return int(round(f))


def _num(v, where, bad):
    try:
        x = float(v)
    except (TypeError, ValueError):
        x = math.nan
    if not math.isfinite(x):
        bad.append('%s: %r is not a coordinate' % (where, v)); return None
    return x


def _mtrackj(path, bad):
    """Tracks {key: (name, [(frame, x, y, z, locator)])}, key "cluster:track", and what the file says of itself."""
    L = open(path, encoding='utf-8', errors='replace').read().splitlines(); info = dict(format='mtrackj', version=L[0].split()[1], unit='pixel', first_frame=1); T = {}; off = [0.0] * 5; c = t = None; end = False
    for i, l in enumerate(L[1:], 2):
        w = l.split(); at = 'line %d' % i
        if not w or w[0] == 'Displaying':
            continue
        if l.startswith('End of'):
            end = True; break
        try:
            if w[0] == 'Offset':
                off = [float(v) for v in w[1:6]]; assert len(off) == 5
            elif w[0] in ('Reference', 'Origin'):
                info['reference_point'] = (float(w[1]) + off[0], float(w[2]) + off[1], float(w[3]) + off[2] if len(w) > 3 else None, at)
            elif w[0] == 'Assembly':
                info['assemblies'] = info.get('assemblies', 0) + 1
            elif w[0] == 'Cluster':
                c = int(w[1]); t = None
            elif w[0] == 'Track' and c is not None:
                t = '%d:%d' % (c, int(w[1]))
                if t in T:
                    bad.append('%s: track %s appears twice' % (at, t))
                T[t] = (None, []); info['hidden_tracks'] = info.get('hidden_tracks', 0) + (len(w) > 3 and w[3] == 'false')
            elif w[0] == 'Point' and t is not None:
                assert len(w) >= 7; x, y, z = [_num(v, at, bad) for v in w[2:5]]; f = _frame(float(w[5]) + off[3], at, bad)
                if None not in (x, y, z, f):
                    T[t][1].append((f, x + off[0], y + off[1], z + off[2], at))
            else:
                raise AssertionError
        except (AssertionError, IndexError, ValueError):
            bad.append('%s: not a line of an MTrackJ file: %r' % (at, l[:60]))
    if not end:
        bad.append('the closing line "End of MTrackJ Data File" is absent: the file is cut short')
    if info.get('assemblies', 0) > 1:
        bad.append('%d assemblies: MTrackJ reads one' % info['assemblies'])
    return T, info


def _segments(ids, edges, spots):
    """A track with divisions or fusions cut into its unbranched pieces, in order of time."""
    nxt, prv = defaultdict(list), defaultdict(list)
    for a, b in edges:
        nxt[a].append(b); prv[b].append(a)
    out = []
    for s in sorted(ids, key=lambda s: (spots[s][0], s)):
        if len(prv[s]) == 1 and len(nxt[prv[s][0]]) == 1:
            continue
        p = [s]
        while len(nxt[p[-1]]) == 1 and len(prv[nxt[p[-1]][0]]) == 1:
            p.append(nxt[p[-1]][0])
        out.append(p)
    return out


def _session(root, bad, split):
    m = root.find('Model')
    if m is None:
        bad.append('no Model in the TrackMate session'); return {}, dict(format='trackmate')
    info = dict(format='trackmate', version=root.get('version'), unit=_unit(m.get('spatialunits')), first_frame=0); im = root.find('Settings/ImageData')
    if im is not None:
        info.update({k: float(im.get(a)) for k, a in (('pixel_width', 'pixelwidth'), ('pixel_height', 'pixelheight'), ('voxel_depth', 'voxeldepth'), ('frame_interval', 'timeinterval')) if im.get(a)}, image=im.get('filename'))
    info['time_unit'] = m.get('timeunits'); S = {}
    for g in m.iterfind('AllSpots/SpotsInFrame'):
        for s in g.iterfind('Spot'):
            at = 'spot %s' % s.get('ID'); v = [_num(s.get('POSITION_' + a), at, bad) for a in 'XYZ']; f = _frame(s.get('FRAME') or g.get('frame'), at, bad)
            if f is not None and None not in v:
                S[int(s.get('ID'))] = (f, v[0], v[1], v[2], at)
    vis = m.find('FilteredTracks'); vis = None if vis is None else {t.get('TRACK_ID') for t in vis.iterfind('TrackID')}; T = {}; used = set(); n = 0
    for t in m.iterfind('AllTracks/Track'):
        k = t.get('TRACK_ID'); n += 1
        if vis is not None and k not in vis:
            continue
        E = {(int(e.get('SPOT_SOURCE_ID')), int(e.get('SPOT_TARGET_ID'))) for e in t.iterfind('Edge')}; ids = {i for e in E for i in e}; lost = sorted(i for i in ids if i not in S)
        if lost:
            bad.append('track %s: spots %s of its edges are absent' % (k, ', '.join(map(str, lost[:5])))); continue
        E = {(a, b) if S[a][0] <= S[b][0] else (b, a) for a, b in E}; used |= ids; seg = _segments(ids, E, S)
        if len(seg) == 1:
            T[k] = (t.get('name'), [S[i] for i in seg[0]])
        elif split:
            T.update({'%s part %d' % (k, j + 1): (None, [S[i] for i in p]) for j, p in enumerate(seg)}); info['split_tracks'] = info.get('split_tracks', []) + [k]
        else:
            fr = sorted({S[i][0] + 1 for i in ids if sum(e[0] == i for e in E) > 1 or sum(e[1] == i for e in E) > 1}); bad.append('track %s (%s) divides or fuses at ImageJ frame %s: correct it in TrackMate, or declare `branches: split`' % (k, t.get('name'), ', '.join(map(str, fr[:8]))))
    info.update(tracks_hidden=n - (n if vis is None else len(vis)), spots_without_track=len(S) - len(used)); return T, info


def _simple(root, bad):
    info = dict(format='trackmate_simple', version=root.get('from'), unit=_unit(root.get('spaceUnits')), first_frame=0, time_unit=root.get('timeUnits')); T = {}
    if root.get('frameInterval'):
        info['frame_interval'] = float(root.get('frameInterval'))
    for i, p in enumerate(root.iterfind('particle'), 1):
        q = []
        for j, d in enumerate(p.iterfind('detection'), 1):
            at = 'particle %d detection %d' % (i, j); v = [_num(d.get(a), at, bad) for a in 'xy'] + [_num(d.get('z', 0), at, bad)]; f = _frame(d.get('t'), at, bad)
            if f is not None and None not in v:
                q.append((f, v[0], v[1], v[2], at))
        T[str(i)] = (None, q)
    if root.get('nTracks') and int(root.get('nTracks')) != len(T):
        bad.append('%s tracks announced, %d found: the file is cut short' % (root.get('nTracks'), len(T)))
    return T, info


def _table(path, bad):
    with open(path, newline='', encoding='utf-8-sig', errors='replace') as fh:
        R = list(csv.reader(fh))
    H = [h.strip().upper() for h in R[0]]; info = dict(format='trackmate_csv', unit=None, first_frame=0, version='one header row'); need = ('TRACK_ID', 'POSITION_X', 'POSITION_Y', 'FRAME'); lack = [n for n in need if n not in H]; T = {}; free = 0
    if lack:
        bad.append('columns %s absent: export the table of spots of TrackMate' % ', '.join(lack)); return T, info
    k = {n: H.index(n) for n in need + ('POSITION_Z',) if n in H}; i = 1

    def heading(r):
        try:
            float(r[k['POSITION_X']]); return False
        except (ValueError, IndexError):
            return len(r) == len(H) and not re.fullmatch(r'\d+(\.0)?', r[k['FRAME']].strip())
    while i < min(len(R), 4) and heading(R[i]):
        i += 1
    if i > 1:
        info.update(version='version 7 or later', unit=_unit(R[i - 1][k['POSITION_X']]))
    for j in range(i, len(R)):
        r = R[j]; at = 'row %d' % (j + 1)
        if not any(v.strip() for v in r):
            continue
        if len(r) != len(H):
            bad.append('%s: %d cells for %d columns' % (at, len(r), len(H))); continue
        t = r[k['TRACK_ID']].strip()
        if t in ('', 'None'):
            free += 1; continue
        t = _frame(t, at + ', TRACK_ID', bad); f = _frame(r[k['FRAME']], at, bad); v = [_num(r[k['POSITION_' + a]], at, bad) if 'POSITION_' + a in k else 0.0 for a in 'XYZ']
        if None not in (t, f, *v):
            T.setdefault(str(t), (None, []))[1].append((f, v[0], v[1], v[2], at))
    info['spots_without_track'] = free; return T, info


def read_file(path, split=False):
    """Tracks, calibration and faults of one file."""
    bad = []; head = open(path, encoding='utf-8', errors='replace').read(400).lstrip('\ufeff \n')
    if head.startswith('MTrackJ') and len(head.split('\n')[0].split()) >= 2:
        T, info = _mtrackj(path, bad)
    elif head.startswith('<'):
        try:
            root = ET.parse(path).getroot()
        except ET.ParseError as e:
            return {}, dict(format='xml'), ['not a complete XML file (%s)' % e]
        if root.tag not in ('TrackMate', 'Tracks'):
            return {}, dict(format='xml'), ['root %r: neither a TrackMate session nor its export of tracks' % root.tag]
        T, info = _session(root, bad, split) if root.tag == 'TrackMate' else _simple(root, bad)
    elif 'TRACK_ID' in head.split('\n')[0].upper():
        T, info = _table(path, bad)
    else:
        return {}, dict(format='unknown'), ['neither an MTrackJ data file nor a file of TrackMate (session, export of tracks, table of spots)']
    for t, (_, q) in T.items():
        seen = {}
        for m in q:
            if m[0] in seen:
                bad.append('%s: track %s has two marks at frame %d (the other at %s)' % (m[4], t, m[0] + 1 - info['first_frame'], seen[m[0]]))
            seen[m[0]] = m[4]
    z = sum(len({m[3] for m in q}) > 1 for _, q in T.values()); info.update(tracks=len(T), marks=sum(len(q) for _, q in T.values()), **({'tracks_with_varying_z': z} if z else {}))
    return T, info, bad


def read_imagej(files, meta, out, forms=None):
    """MTrackJ and TrackMate files to canonical tables; the section imagej of the metadata gives each file its subject and unit and each track
    its role. Every fault is listed and nothing is written when there is one."""
    files = ingest._paths(files); M = ingest._meta(meta); L = ingest._labels(M); A = M['acquisition']; C = M.get('imagej') or {}; F = C.get('files') or {}; problems, rows, cal, seen = [], [], {}, {}
    ps = C.get('pixel_size'); pat = re.compile(C['file_pattern']) if C.get('file_pattern') else None; unit = _unit(A['length_unit']); names = [os.path.basename(p) for p in files]
    three = A['n_dim'] == 3; dz = C.get('slice_spacing')
    if dz not in (None, '') and not (ingest._number(dz) and dz > 0):
        problems.append('imagej.slice_spacing must be a positive number, not %r' % (dz,)); dz = None
    if C.get('branches') not in (None, 'split') or C.get('other_tracks') not in (None, 'protrusion', 'ignore'):
        problems.append('imagej: `branches` is split or absent, `other_tracks` is protrusion, ignore or absent')
    if M.get('source_corrections'):
        problems.append('source_corrections refer to workbooks: correct the tracks in ImageJ')
    problems += ['imagej.files names %s, which was not given' % f for f in F if f not in names] + ['%s given twice' % f for f in sorted({f for f in names if names.count(f) > 1})]
    for p in sorted(files):
        f = os.path.basename(p); T, info, bad = read_file(p, C.get('branches') == 'split'); cfg = F.get(f) or {}; say = lambda s: problems.append('%s: %s' % (f, s))
        if forms and info['format'] not in forms and not bad:
            say('its format is %s' % info['format'])
        for b in bad[:20]:
            say(b)
        if len(bad) > 20:
            say('%d faults in all' % len(bad))
        if bad:
            continue
        g = pat.match(f).groupdict() if pat and pat.match(f) else {}; subject, cell = cfg.get('subject') or g.get('subject'), cfg.get('unit') or g.get('unit'); cl = {str(a): str(b) for a, b in (cfg.get('clusters') or {}).items()}
        if not subject or not (cell or cl):
            say('its subject and unit are not declared (imagej.files or imagej.file_pattern)'); continue
        u = info['unit']; scale = 1.0                                                                              # units
        if u is None:
            u = {'calibrated': unit, 'pixels': 'pixel'}.get(C.get('coordinates'))
            if u is None:
                say('the table does not state its unit: declare imagej.coordinates, calibrated or pixels'); continue
        if u != unit:
            if u != 'pixel' or not ps:
                say('coordinates in %s, data set in %s%s' % (u, A['length_unit'], ': declare imagej.pixel_size' if u == 'pixel' else '')); continue
            scale = float(ps)
        deep = 1.0
        if three:
            if u == 'pixel' and not dz:
                say('z in slices: declare imagej.slice_spacing, the distance between two slices in %s' % A['length_unit']); continue
            deep = float(dz) if u == 'pixel' else 1.0
            if dz and u != 'pixel' and info.get('voxel_depth') and abs(info['voxel_depth'] / float(dz) - 1) > 1e-3:
                say('voxel depth %g in the file, %g declared (imagej.slice_spacing)' % (info['voxel_depth'], float(dz)))
        elif info.get('tracks_with_varying_z') and A.get('z') != 'project':
            say('%d tracks: %s' % (info['tracks_with_varying_z'], ingest.PROJECT)); continue
        for k in ('pixel_width', 'pixel_height'):
            if ps and u != 'pixel' and info.get(k) and abs(info[k] / float(ps) - 1) > 1e-3:
                say('%s %g in the file, %g declared' % (k.replace('_', ' '), info[k], float(ps)))
        shift = 1 - info['first_frame'] + int(cfg.get('frame_offset') or 0); one = len({t.split(':')[0] for t in T}) <= 1; given = {str(a): b for a, b in (cfg.get('tracks') or {}).items()}; common = {str(a): b for a, b in (C.get('tracks') or {}).items()}; used = set()

        def put(lab, role, scope, sheet, marks):
            for fr, x, y, z, at in marks:
                key = (subject, '' if scope == 'subject' else sheet, lab, fr + shift, sheet)
                if key in seen:
                    say('%s: %s of %s %s has a mark at frame %d already (%s)' % (at, lab, subject, sheet, fr + shift, seen[key]))
                seen[key] = '%s %s' % (f, at); rows.append(dict(subject=str(subject), sheet=str(sheet), label=lab, role=role, scope=scope, frame=fr + shift, x=x * scale, y=y * scale, **(dict(z=z * deep) if three else {}), source_file=f, source_locator=at))
        lacking = []
        for t, (name, q) in T.items():
            c, _, short = t.rpartition(':'); ks = [t, t.split(' part ')[0]] + ([short] if one and c else []) + ([name] if name else []); k = next((k for k in ks if k in given), None); lab = given[k] if k else next((common[k] for k in ks if k in common), None); used.add(k); sheet = cl.get(c, cell)
            if sheet is None:
                say('cluster %s has no unit' % c); continue
            if lab == 'ignore':
                continue
            if lab is None and name and ingest._role_of(name, L):
                lab = name
            if lab is None and C.get('other_tracks') == 'ignore':
                continue
            if lab is None and C.get('other_tracks') == 'protrusion':
                put('protrusion ' + (short if one or c in cl else t), 'tip', 'track', sheet, q); continue
            rs = ingest._role_of(str(lab), L) if lab is not None else None
            if rs is None:
                lacking.append('%s%s' % (t, ' (label %r)' % lab if lab is not None else '')); continue
            put(str(lab), rs[0], rs[1], sheet, q)
        if lacking:
            say('no role for track %s: name it in imagej.files.%s.tracks, or declare imagej.other_tracks' % (', '.join(lacking[:12]) + (' and %d more' % (len(lacking) - 12) if len(lacking) > 12 else ''), f))
        for k in sorted(set(given) - used):
            say('track %s is declared and absent' % k)
        r = info.pop('reference_point', None); rc = cfg.get('reference_point', C.get('reference_point'))
        if r and rc is None:
            say('it holds a reference point: declare imagej.reference_point (a label with its first and last frame, or ignore)')
        elif r and rc != 'ignore':
            rs = ingest._role_of(str(rc.get('label')), L)
            if rs is None or rs[0] == 'tip' or not {'first_frame', 'last_frame'} <= set(rc):
                say('imagej.reference_point needs the label of a reference, first_frame and last_frame')
            elif three and r[2] is None:
                say('the reference point has no z')
            else:
                put(str(rc['label']), rs[0], rs[1], cell or next(iter(cl.values())), [(fr - shift, r[0], r[1], r[2], r[3]) for fr in range(int(rc['first_frame']), int(rc['last_frame']) + 1)])
        elif isinstance(cfg.get('reference_point'), dict) and not r:
            say('a reference point is declared and absent')
        cal[f] = {k: v for k, v in info.items() if v is not None}
    M = dict(M, acquisition=dict(A, source_calibration=cal, **({'pixel_size': float(ps)} if ps else {}), **({'slice_spacing': float(dz)} if three and dz else {})))
    return ingest._write(rows, M, files, 'imagej', out, problems, float(A.get('reference_tolerance', ingest.LESION_TOL)))


def write_imagej(dataset, out, form, pixel_size=1.0):
    """One file per unit, readable by ImageJ, and the metadata file that reads it back (imagej_metadata.yaml). Tracks are numbered from 1 in the
    order of the tables; a subject-scope reference is written in the file of every unit of the subject."""
    import json
    rd = lambda n: pd.read_csv(os.path.join(dataset, n), dtype=TEXT, keep_default_na=False, **EXACT); O, K = rd('observations.csv'), rd('tracks.csv'); A = json.load(open(os.path.join(dataset, 'acquisition.json'), encoding='utf-8')); os.makedirs(out, exist_ok=True)
    dt, L, T = float(A['frame_interval']), A['length_unit'], A['time_unit']; files, F = [], {}; pos = {t: g.sort_values('frame', kind='stable') for t, g in O.groupby('track_id', sort=False)}; q = {'"': '&quot;', '&': '&amp;', '<': '&lt;', '>': '&gt;'}; esc = lambda s: ''.join(q.get(c, c) for c in str(s)); ps = float(pixel_size) if form == 'mtrackj' else 1.0; three = A.get('n_dim') == 3; flat = 1.0 if form == 'mtrackj' else 0.0
    for u in [u for u in K['unit_id'].drop_duplicates() if u]:
        k = K[K['unit_id'] == u]; s = k['subject_id'].iloc[0]; cell = u.split('|')[-1]; k = pd.concat([k, K[(K['subject_id'] == s) & (K['scope'] == 'subject')]]); k = k[k['track_id'].isin(pos)]
        stem = re.sub(r'[^\w.-]+', '-', '%s_%s' % (s, cell)); low = {f.lower() for f in F}; name = next(n for n in (stem + ('' if i == 1 else '_%d' % i) + FORMS[form] for i in range(1, len(K) + 2)) if n.lower() not in low); P = [(i, r.label_original or r.track_id, [(int(m.frame), float(m.x) / ps, float(m.y) / ps, float(m.z) / ps if three else flat) for m in pos[r.track_id].itertuples()]) for i, r in enumerate(k.itertuples(), 1)]; X = []; sid = 0
        if form == 'mtrackj':
            X = ['MTrackJ 1.5.2 Data File', 'Assembly 1', 'Cluster 1']
            for i, _, z in P:
                X += ['Track %d' % i] + ['Point %d %r %r %r %r 1.0' % (j, x, y, h, float(f)) for j, (f, x, y, h) in enumerate(z, 1)]
            X.append('End of MTrackJ Data File')
        elif form == 'trackmate_simple':
            X = ['<?xml version="1.0" encoding="UTF-8"?>', '<Tracks nTracks="%d" spaceUnits="%s" frameInterval="%r" timeUnits="%s" from="navigator">' % (len(P), esc(L), dt, esc(T))]
            for _, _, z in P:
                X += ['  <particle nSpots="%d">' % len(z)] + ['    <detection t="%d" x="%r" y="%r" z="%r" />' % (f - 1, x, y, h) for f, x, y, h in z] + ['  </particle>']
            X.append('</Tracks>')
        else:
            spots = []
            for i, _, z in P:
                for f, x, y, h in z:
                    spots.append((sid, i, f - 1, x, y, h)); sid += 1
            if form == 'trackmate_csv':
                X = ['LABEL,ID,TRACK_ID,POSITION_X,POSITION_Y,POSITION_Z,POSITION_T,FRAME', 'Label,Spot ID,Track ID,X,Y,Z,T,Frame', 'Label,Spot ID,Track ID,X,Y,Z,T,Frame', ',,,(%s),(%s),(%s),(%s),' % (L, L, L, T)] + ['ID%d,%d,%d,%r,%r,%r,%r,%d' % (a, a, i, x, y, h, f * dt, f) for a, i, f, x, y, h in spots]
            else:
                X = ['<?xml version="1.0" encoding="UTF-8"?>', '<TrackMate version="7.0.0">', '  <Model spatialunits="%s" timeunits="%s">' % (esc(L), esc(T)), '    <AllSpots nspots="%d">' % len(spots)]
                for f in sorted({v[2] for v in spots}):
                    X += ['      <SpotsInFrame frame="%d">' % f] + ['        <Spot ID="%d" name="ID%d" QUALITY="1.0" POSITION_T="%r" MAX_INTENSITY="0.0" FRAME="%d" MEDIAN_INTENSITY="0.0" VISIBILITY="1" MEAN_INTENSITY="0.0" TOTAL_INTENSITY="0.0" STD_INTENSITY="0.0" RADIUS="1.0" POSITION_X="%r" POSITION_Y="%r" POSITION_Z="%r" />' % (a, a, f * dt, f, x, y, h) for a, _, g, x, y, h in spots if g == f] + ['      </SpotsInFrame>']
                X += ['    </AllSpots>', '    <AllTracks>']
                for i, lab, _ in P:
                    v = [a for a, j, *_ in spots if j == i]; X += ['      <Track name="%s" TRACK_ID="%d" TRACK_INDEX="%d">' % (esc(lab), i, i)] + ['        <Edge SPOT_SOURCE_ID="%d" SPOT_TARGET_ID="%d" />' % e for e in zip(v[:-1], v[1:])] + ['      </Track>']
                X += ['    </AllTracks>', '    <FilteredTracks>'] + ['      <TrackID TRACK_ID="%d" />' % i for i, _, _ in P] + ['    </FilteredTracks>', '  </Model>', '</TrackMate>']
        open(os.path.join(out, name), 'w', encoding='utf-8', newline='\n').write('\n'.join(X) + '\n'); files.append(os.path.join(out, name)); F[name] = dict(subject=s, unit=cell, tracks={str(i): lab for i, lab, _ in P})
    J = dict(imagej=dict(files=F, **({'pixel_size': ps} if form == 'mtrackj' else {}), **({'slice_spacing': ps} if form == 'mtrackj' and three else {}))); made = ('source_checksums', 'ingest_version', 'header_rate_tokens', 'sessions', 'source_corrections', 'source_calibration', 'slice_spacing')
    clean = lambda r: {k: v for k, v in r.items() if v != ''}; S = rd('subjects.csv'); M = dict(acquisition={k: v for k, v in A.items() if k not in made}, subjects={r['subject_id']: clean({k: v for k, v in r.items() if k not in ('dataset_id', 'subject_id')}) for r in S.to_dict('records')})
    own = {r.label_original or r.track_id: dict(role=r.role, scope=r.scope) for r in K.itertuples()}; own = {k: v for k, v in own.items() if ingest._role_of(k, ingest._labels({})) != (v['role'], v['scope'])}
    if own:
        M['labels'] = own
    if os.path.exists(os.path.join(dataset, 'events.csv')) and len(E := rd('events.csv')):
        e = E.iloc[0]; M['event'] = dict(name=e['name'], reference_role=K.set_index('track_id')['role'][e['reference_track_id']], boundary_policy=e['boundary_policy'])
    if os.path.exists(os.path.join(dataset, 'exclusions.csv')):
        M['exclusions'] = [clean({k: v for k, v in r.items() if k != 'dataset_id'}) for r in rd('exclusions.csv').to_dict('records')]
    yaml.safe_dump(dict(M, **J), open(os.path.join(out, 'imagej_metadata.yaml'), 'w', encoding='utf-8', newline='\n'), sort_keys=False, allow_unicode=True); return files, J
