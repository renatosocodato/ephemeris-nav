#!/usr/bin/env python3
"""The readers of ImageJ track files (python/ephemeris_nav/imagej.py): round trip of the demonstration data through every format, small files written by
hand from the published formats with their expected marks, and every fault by name."""
import json, os, shutil, sys, tempfile
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(HERE, 'python'))
from ephemeris_nav import imagej, ingest  # noqa: E402
from ephemeris_nav.paths import EXACT  # noqa: E402
DEMO = os.path.join(HERE, 'examples', 'demo_dataset'); fail = []
ACQ = dict(dataset_id='ij', frame_interval=1, time_unit='min', frame_interval_source='generator', length_unit='um', n_dim=2, axis_orientation='y_down', tracking_method='synthetic', causal_use='test', data_kind='empirical')
SUBJ = {'S%d' % i: dict(group='Group A' if i < 4 else 'Group B') for i in range(1, 7)}
EV = dict(name='lesion', reference_role='reference:lesion', boundary_policy='exclude_crossing_step')


def check(name, ok, detail=''):
    print('  %-86s %s' % (name, 'ok' if ok else 'FAIL ' + str(detail)[:300]))
    if not ok:
        fail.append(name)


def rd(d, t):
    return pd.read_csv(os.path.join(d, t + '.csv'), keep_default_na=False, **EXACT)


MDF = """MTrackJ 1.5.1 Data File
Displaying true true true 1 2 0 0 100 10 0 0 0 2 1 12 0 true false false false
Offset 10.0 20.0 0.0 1.0 0.0
Assembly 1 FF0000
Cluster 1 FF0000
Track 1 FF0000 true
Point 1 90.0 80.0 1.0 1.0 1.0
Point 2 90.0 80.0 1.0 2.0 1.0
Track 7 FFFF00 true
Point 1 110.0 80.0 1.0 1.0 1.0
Point 2 112.5 84.0 1.0 2.0 1.0
End of MTrackJ Data File
"""
XML = """<?xml version="1.0" encoding="UTF-8"?>
<TrackMate version="7.11.1"><Model spatialunits="micron" timeunits="sec"><AllSpots nspots="6">
<SpotsInFrame frame="0"><Spot ID="1" name="a" FRAME="0" POSITION_X="1.5" POSITION_Y="2.5" POSITION_Z="0.0" /><Spot ID="2" name="b" FRAME="0" POSITION_X="5.0" POSITION_Y="5.0" POSITION_Z="0.0" /></SpotsInFrame>
<SpotsInFrame frame="1"><Spot ID="3" name="c" FRAME="1" POSITION_X="1.75" POSITION_Y="2.0" POSITION_Z="0.0" /><Spot ID="4" name="d" FRAME="1" POSITION_X="5.0" POSITION_Y="5.0" POSITION_Z="0.0" /><Spot ID="9" name="alone" FRAME="1" POSITION_X="50" POSITION_Y="50" POSITION_Z="0" /></SpotsInFrame>
<SpotsInFrame frame="2"><Spot ID="5" name="e" FRAME="2" POSITION_X="2.0" POSITION_Y="1.0" POSITION_Z="0.0" />@SPOT@</SpotsInFrame></AllSpots>
<AllTracks><Track name="protrusion 4" TRACK_ID="0"><Edge SPOT_SOURCE_ID="3" SPOT_TARGET_ID="5" /><Edge SPOT_SOURCE_ID="1" SPOT_TARGET_ID="3" />@EDGE@</Track>
<Track name="Track_1" TRACK_ID="1"><Edge SPOT_SOURCE_ID="2" SPOT_TARGET_ID="4" /></Track><Track name="hidden" TRACK_ID="2"><Edge SPOT_SOURCE_ID="2" SPOT_TARGET_ID="9" /></Track></AllTracks>
<FilteredTracks><TrackID TRACK_ID="0" /><TrackID TRACK_ID="1" /></FilteredTracks></Model>
<Settings><ImageData filename="m.tif" folder="" width="9" height="9" nslices="1" nframes="3" pixelwidth="0.25" pixelheight="0.25" voxeldepth="1.0" timeinterval="7.0" /></Settings></TrackMate>
"""
CSV7 = """LABEL,ID,TRACK_ID,QUALITY,POSITION_X,POSITION_Y,POSITION_Z,POSITION_T,FRAME,RADIUS,VISIBILITY
Label,Spot ID,Track ID,Quality,X,Y,Z,T,Frame,Radius,Visibility
Label,Spot ID,Track ID,Quality,X,Y,Z,T,Frame,R,Visibility
,,,(quality),(micron),(micron),(micron),(sec),,(micron),
ID1,1,0,1.0,1.5,2.5,0.0,0.0,0,1.0,1
ID3,3,0,1.0,1.75,2.0,0.0,7.0,1,1.0,1
ID9,9,,1.0,50.0,50.0,0.0,7.0,1,1.0,1
"""
CSV6 = """Label,ID,TRACK_ID,QUALITY,POSITION_X,POSITION_Y,POSITION_Z,POSITION_T,FRAME
ID1,1,0,1.0,6.0,10.0,0,0,0
ID3,3,0,1.0,7.0,8.0,0,7,1
ID9,9,None,1.0,50.0,50.0,0,7,1
"""
SIMPLE = """<?xml version="1.0" encoding="UTF-8"?>
<Tracks nTracks="1" spaceUnits="micron" frameInterval="7.0" timeUnits="sec" generationDateTime="x" from="TrackMate v7.11.1"><particle nSpots="2"><detection t="0" x="1.5" y="2.5" z="0.0" /><detection t="1" x="1.75" y="2.0" z="0.0" /></particle></Tracks>
"""
WHO = dict(subject='S1', unit='Cell1')


def go(tmp, text, name, cfg=None, acq=None, forms=None, **C):
    """(report, observations, sidecar) or the faults as text; nothing may be written with faults."""
    d = tempfile.mkdtemp(dir=tmp); p = os.path.join(d, name); open(p, 'w', encoding='utf-8', newline='\n').write(text); out = os.path.join(d, 'out')
    try:
        rep = imagej.read_imagej([p], dict(acquisition=dict(ACQ, **(acq or {})), subjects=SUBJ, imagej=dict(dict(files={name: dict(WHO, **(cfg or {}))}, other_tracks='protrusion'), **C)), out, forms)
        return rep, rd(out, 'observations'), json.load(open(os.path.join(out, 'acquisition.json'), encoding='utf-8'))
    except ingest.ReadError as e:
        return str(e) + (' [WROTE TABLES]' if os.path.exists(out) else '')


def marks(r, label):
    O = r[1]; O = O[O['track_id'].str.endswith('|' + label)]; return [(int(a), float(b), float(c)) for a, b, c in zip(O['frame'], O['x'], O['y'])]


def roundtrip(tmp):
    O0, K0 = rd(DEMO, 'observations'), rd(DEMO, 'tracks'); key = ['subject_id', 'unit', 'role', 'label', 'frame']

    def table(O, K):
        O = O.merge(K[['track_id', 'label_original']].rename(columns={'label_original': 'label'}), on='track_id'); O['unit'] = O['unit_id'].astype(str).str.split('|').str[-1]; O.loc[O['role'] == 'reference:lesion', 'unit'] = ''; return O[key + ['x', 'y']].astype({'x': float, 'y': float}).sort_values(key).reset_index(drop=True)
    want = table(O0, K0)
    for form in imagej.FORMS:
        for ps in ((1.0, 0.2845) if form == 'mtrackj' else (1.0,)):
            d = os.path.join(tmp, 'rt_%s_%g' % (form, ps)); files, J = imagej.write_imagej(DEMO, d, form, ps); meta = dict(acquisition=ACQ, event=EV, subjects=SUBJ, **J); rep = imagej.read_imagej(files, meta, d + '_back', (form,)); got = table(rd(d + '_back', 'observations'), rd(d + '_back', 'tracks'))
            same = len(got) == len(want) and got[key].astype(str).equals(want[key].astype(str)); err = max(np.abs(got['x'] - want['x']).max(), np.abs(got['y'] - want['y']).max()) if same else np.inf
            check('round trip through %s%s: %d marks back, %s' % (form, '' if ps == 1 else ' at %g per pixel' % ps, len(want), 'identical' if ps == 1 else 'to 1e-12'), rep['status'] == 'pass' and err <= (0 if ps == 1 else 1e-12), (rep['status'], len(got), err))
            if form == 'mtrackj' and ps == 1:
                check('the lesion event at the same frames', sorted(rd(d + '_back', 'events')['frame']) == sorted(rd(DEMO, 'events')['frame']))
                check('the same files give the same fingerprint', imagej.read_imagej(files, meta, d + '_again')['canonical_sha256'] == rep['canonical_sha256'])


def by_hand(tmp):
    r = go(tmp, MDF, 'a.mdf', dict(tracks={'1': 'cell center'}), pixel_size=0.5); want = [(2, 60.0, 50.0), (3, 61.25, 52.0)]          # (110 + 10) / 2, (80 + 20) / 2, frame 1 + 1
    check('MTrackJ: offset, pixel size, frame and role as written by hand', not isinstance(r, str) and marks(r, 'protrusion 7') == want and marks(r, 'soma') == [(2, 50.0, 50.0), (3, 50.0, 50.0)], r if isinstance(r, str) else marks(r, 'protrusion 7'))
    r = go(tmp, MDF.replace('Assembly 1', 'Reference 5.0 6.0 1.0\nAssembly 1', 1), 'a.mdf', dict(reference_point=dict(label='Laser Injury center', first_frame=3, last_frame=4)), pixel_size=1.0)
    check('MTrackJ: the reference point as a lesion over declared frames', not isinstance(r, str) and marks(r, 'lesion') == [(3, 15.0, 26.0), (4, 15.0, 26.0)], r if isinstance(r, str) else marks(r, 'lesion'))
    two = MDF.replace('End of', 'Cluster 2 FF0000\nTrack 1 FF0000 true\nPoint 1 0.0 0.0 1.0 1.0 1.0\nPoint 2 1.0 0.0 1.0 2.0 1.0\nEnd of')
    r = go(tmp, two, 'a.mdf', dict(unit=None, clusters={1: 'CellA', 2: 'CellB'}, tracks={'1:1': 'cell center'}), pixel_size=1.0)
    check('MTrackJ: clusters read as cells', not isinstance(r, str) and marks(r, 'CellB|protrusion 1') == [(2, 10.0, 20.0), (3, 11.0, 20.0)] and len(marks(r, 'CellA|soma')) == 2, r if isinstance(r, str) else r[1]['track_id'].unique())
    good = XML.replace('@SPOT@', '').replace('@EDGE@', ''); want = [(1, 1.5, 2.5), (2, 1.75, 2.0), (3, 2.0, 1.0)]
    r = go(tmp, good, 's.xml', dict(tracks={'Track_1': 'cell center'})); ok = not isinstance(r, str)
    check('TrackMate session: links, order, frames from 1, names as labels', ok and marks(r, 'protrusion 4') == want and marks(r, 'soma') == [(1, 5.0, 5.0), (2, 5.0, 5.0)], r if not ok else marks(r, 'protrusion 4'))
    c = r[2]['source_calibration']['s.xml'] if ok else {}
    check('its hidden track and lone spot are left out and counted; its interval is kept, not used', ok and c.get('tracks_hidden') == 1 and c.get('spots_without_track') == 1 and c.get('frame_interval') == 7.0 and r[2]['frame_interval'] == 1 and len(r[1]) == 5, c)
    r = go(tmp, CSV7, 't.csv'); check('TrackMate table of version 7: three more header rows, unit read, lone spot left out', not isinstance(r, str) and marks(r, 'protrusion 0') == want[:2] and len(r[1]) == 2, r if isinstance(r, str) else marks(r, 'protrusion 0'))
    r = go(tmp, CSV6, 't.csv', coordinates='pixels', pixel_size=0.25); check('TrackMate table before version 7: unit declared, TRACK_ID None left out', not isinstance(r, str) and marks(r, 'protrusion 0') == want[:2], r)
    r = go(tmp, SIMPLE, 'e.xml'); check('TrackMate export of tracks', not isinstance(r, str) and marks(r, 'protrusion 1') == want[:2], r)
    div = XML.replace('@SPOT@', '<Spot ID="6" name="f" FRAME="2" POSITION_X="1.0" POSITION_Y="3.0" POSITION_Z="0.0" />').replace('@EDGE@', '<Edge SPOT_SOURCE_ID="3" SPOT_TARGET_ID="6" />')
    r = go(tmp, div, 's.xml', branches='split', tracks={'Track_1': 'ignore'}); lens = sorted(r[1].groupby('track_id').size()) if not isinstance(r, str) else r
    check('a dividing track cut into its three pieces when declared', lens == [1, 1, 2], lens)
    d = tempfile.mkdtemp(dir=tmp); ps_ = [os.path.join(d, n) for n in ('S1_Cell1.mdf', 'S1_Cell1b.mdf')]; [open(p, 'w', encoding='utf-8', newline='\n').write(MDF) for p in ps_]
    imagej.read_imagej(ps_, dict(acquisition=ACQ, subjects=SUBJ, imagej=dict(pixel_size=1.0, other_tracks='protrusion', file_pattern=r'(?P<subject>S\d+)_(?P<unit>Cell\d+)', files={'S1_Cell1b.mdf': dict(frame_offset=60)})), os.path.join(d, 'o'))
    check('two movies of one cell joined by a declared frame offset; names by pattern', sorted(rd(os.path.join(d, 'o'), 'observations').query("track_id == 'S1|Cell1|protrusion 7'")['frame']) == [2, 3, 62, 63])
    return good, div


def faults(tmp, good, div):
    X = [('an unknown kind of file', 'hello,world\n1,2\n', 'a.csv', {}, {}, 'neither an MTrackJ'), ('an MTrackJ file cut short', MDF.replace('End of MTrackJ Data File\n', ''), 'a.mdf', {}, dict(pixel_size=1), 'cut short'),
         ('a session cut short', good[:900], 's.xml', {}, {}, 'not a complete XML'), ('an export cut short of a track', SIMPLE.replace('nTracks="1"', 'nTracks="2"'), 'e.xml', {}, {}, '2 tracks announced'),
         ('pixels without a pixel size', MDF, 'a.mdf', {}, {}, 'declare imagej.pixel_size'), ('a pixel size that contradicts the file', good, 's.xml', {}, dict(pixel_size=0.3), 'pixel width 0.25 in the file'),
         ('a unit that is not the declared one', SIMPLE.replace('"micron"', '"mm"'), 'e.xml', {}, {}, 'coordinates in mm'), ('a table without its unit', CSV6, 't.csv', {}, {}, 'does not state its unit'),
         ('a track without a role', MDF, 'a.mdf', {}, dict(pixel_size=1, other_tracks=None), 'no role for track 1:1, 1:7'), ('a role that does not exist', MDF, 'a.mdf', dict(tracks={'1': 'nucleus'}), dict(pixel_size=1), "label 'nucleus'"),
         ('a declared track that is absent', MDF, 'a.mdf', dict(tracks={'5': 'cell center'}), dict(pixel_size=1), 'track 5 is declared and absent'), ('a file whose cell is not declared', MDF, 'a.mdf', dict(unit=None), dict(pixel_size=1), 'subject and unit are not declared'),
         ('two marks at one frame', MDF.replace('Point 2 112.5 84.0 1.0 2.0', 'Point 2 112.5 84.0 1.0 1.0'), 'a.mdf', {}, dict(pixel_size=1), 'two marks at frame 2'), ('two tracks under one label', MDF, 'a.mdf', dict(tracks={'1': 'protrusion 1', '7': 'protrusion 1'}), dict(pixel_size=1), 'has a mark at frame 2 already'),
         ('a frame between two frames', MDF.replace('84.0 1.0 2.0 1.0', '84.0 1.0 2.5 1.0'), 'a.mdf', {}, dict(pixel_size=1), 'is not an integer'), ('a coordinate that is not a number', MDF.replace('112.5', 'NaN'), 'a.mdf', {}, dict(pixel_size=1), 'is not a coordinate'),
         ('a track that divides', div, 's.xml', {}, {}, 'divides or fuses at ImageJ frame 2'), ('an edge to an absent spot', good.replace('SPOT_TARGET_ID="5"', 'SPOT_TARGET_ID="77"'), 's.xml', {}, {}, 'spots 77 of its edges are absent'),
         ('a reference point without a role', MDF.replace('Assembly 1', 'Reference 5.0 6.0 1.0\nAssembly 1', 1), 'a.mdf', {}, dict(pixel_size=1), 'it holds a reference point'), ('a table without TRACK_ID in its place', CSV7.replace('POSITION_Y', 'Y_POS'), 't.csv', {}, {}, 'columns POSITION_Y absent'),
         ('a line that is not of the format', MDF.replace('Point 2 112.5', 'Pont 2 112.5'), 'a.mdf', {}, dict(pixel_size=1), 'line 11: not a line of an MTrackJ file')]
    for what, text, name, cfg, C, say in X:
        r = go(tmp, text, name, cfg, **C); check('stopped: ' + what, isinstance(r, str) and say in r and 'WROTE' not in r, r if isinstance(r, str) else 'read')
    r = go(tmp, MDF, 'a.mdf', forms=('trackmate',), pixel_size=1); check('stopped: a file of the other program than the one named', isinstance(r, str) and 'its format is mtrackj' in r, r)
    r = go(tmp, MDF, 'a.mdf', acq=dict(n_dim=3), pixel_size=1); check('stopped: slices without their spacing, in three dimensions', isinstance(r, str) and 'declare imagej.slice_spacing' in r, r)


def command_line(tmp):
    import subprocess, yaml
    env = dict(os.environ, PYTHONPATH=os.path.join(HERE, 'python')); d = os.path.join(tmp, 'cli'); nav = lambda *a: subprocess.run([sys.executable, '-m', 'ephemeris_nav', *a], capture_output=True, text=True, env=env, encoding='utf-8', errors='replace')
    r = nav('export', 'mtrackj', DEMO, '--out', d, '--pixel-size', '0.5'); m = os.path.join(d, 'imagej_metadata.yaml'); q = nav('ingest', 'mtrackj', '--meta', m, '--out', d + '_o', *sorted(os.path.join(d, f) for f in os.listdir(d) if f.endswith('.mdf')))
    check('command line: export, then ingest', r.returncode == 0 and q.returncode == 0 and len(rd(d + '_o', 'observations')) == len(rd(DEMO, 'observations')), r.stderr[-200:] + q.stdout[-200:] + q.stderr[-200:])


def main():
    tmp = tempfile.mkdtemp(prefix='nav_ij_')
    try:
        print('ImageJ readers'); roundtrip(tmp); faults(tmp, *by_hand(tmp)); command_line(tmp)
    finally:
        shutil.rmtree(tmp)
    print('ImageJ readers: %s' % ('passed' if not fail else 'FAILED (%d)' % len(fail))); return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
