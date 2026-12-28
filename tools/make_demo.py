#!/usr/bin/env python3
"""Generate the demonstration data set (in silico): tips around somata, a lesion that appears at frame 61.

data_kind: in_silico. causal_use: demonstration of outputs only; the generating rules are stated below and
are not a model of any real cell.
  2 groups x 3 subjects x 4 cells x 2-4 tips, 180 frames, 1 min per frame, coordinates in um on a 0.142 lattice.
  Before the event each tip keeps a tethered range to its soma (mean-reverting) and wanders in angle.
  After it, tips on the lesion side extend toward the lesion (group B half as fast as group A).
  About 10% of steps are exact pauses; marks of soma and lesion move in a minority of frames; some frames are missing.
Usage: python3 tools/make_demo.py
"""
import csv, json, math, os
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'examples', 'demo_dataset')
rng = np.random.default_rng(20261214)
LAT, NF, EV = 0.142, 180, 61
q = lambda v: float(np.round(v / LAT) * LAT)

obs, tracks, subjects = [], [], []
for gi, (group, gain) in enumerate((('Group A', 0.30), ('Group B', 0.15))):
    for si in range(3):
        sid = 'S%d' % (gi * 3 + si + 1)
        subjects.append(dict(dataset_id='demo', subject_id=sid, group=group))
        les = np.array([145.0, 145.0]) + rng.normal(0, 3, 2)
        lid = sid + '_lesion'
        tracks.append(dict(dataset_id='demo', track_id=lid, unit_id='', subject_id=sid, role='reference:lesion', scope='subject', label_original='Laser Injury center'))
        lp = les.copy()
        for f in range(EV, NF + 1):
            if rng.random() < 0.10:
                lp = les + rng.normal(0, LAT, 2)
            obs.append(dict(dataset_id='demo', subject_id=sid, unit_id='', track_id=lid, role='reference:lesion', frame=f, x=q(lp[0]), y=q(lp[1]), data_kind='in_silico'))
        for ci in range(4):
            uid = '%s_C%d' % (sid, ci + 1)
            ang0 = rng.uniform(0, 2 * math.pi); dist = rng.uniform(60, 115)
            soma = les + dist * np.array([math.cos(ang0), math.sin(ang0)])
            soid = uid + '_soma'
            tracks.append(dict(dataset_id='demo', track_id=soid, unit_id=uid, subject_id=sid, role='reference:soma', scope='unit', label_original='cell center'))
            sp = soma.copy(); somas = {}
            for f in range(1, NF + 1):
                if rng.random() < 0.30:
                    sp = sp + rng.normal(0, 0.18, 2)
                    sp = soma + np.clip(sp - soma, -1.2, 1.2)
                somas[f] = sp.copy()
                obs.append(dict(dataset_id='demo', subject_id=sid, unit_id=uid, track_id=soid, role='reference:soma', frame=f, x=q(sp[0]), y=q(sp[1]), data_kind='in_silico'))
            to_les = math.atan2(*(les - soma)[::-1])
            for k in range(int(rng.integers(2, 5))):
                tid = '%s_T%d' % (uid, k + 1)
                tracks.append(dict(dataset_id='demo', track_id=tid, unit_id=uid, subject_id=sid, role='tip', scope='track', label_original='protrusion %d' % (k + 1)))
                th = rng.uniform(0, 2 * math.pi); r0 = rng.uniform(14, 30); r = r0 + rng.normal(0, 2)
                f_start = 1 if rng.random() < 0.75 else int(rng.integers(5, 40))
                f_end = NF if rng.random() < 0.7 else int(rng.integers(70, 170))
                facing = abs(math.atan2(math.sin(th - to_les), math.cos(th - to_les))) < math.pi / 2
                target = r0; prev = None
                for f in range(1, NF + 1):
                    if f >= EV and facing:
                        target += gain * (1.0 if f < EV + 70 else 0.2)
                        th += 0.04 * math.atan2(math.sin(to_les - th), math.cos(to_les - th))
                    r += 0.05 * (target - r) + rng.normal(0, 0.75)
                    r = max(2.0, r)
                    th += rng.normal(0, 0.025)
                    p = somas[f] + r * np.array([math.cos(th), math.sin(th)])
                    if prev is not None and rng.random() < 0.10:
                        p = prev
                    prev = p
                    if f < f_start or f > f_end or rng.random() < 0.015:
                        continue
                    obs.append(dict(dataset_id='demo', subject_id=sid, unit_id=uid, track_id=tid, role='tip', frame=f, x=q(p[0]), y=q(p[1]), data_kind='in_silico'))

os.makedirs(OUT, exist_ok=True)
def w(name, cols, rows):
    with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as fh:
        wr = csv.DictWriter(fh, fieldnames=cols); wr.writeheader(); wr.writerows(rows)
w('observations.csv', ['dataset_id', 'subject_id', 'unit_id', 'track_id', 'role', 'frame', 'x', 'y', 'data_kind'], obs)
w('tracks.csv', ['dataset_id', 'track_id', 'unit_id', 'subject_id', 'role', 'scope', 'label_original'], tracks)
w('subjects.csv', ['dataset_id', 'subject_id', 'group'], subjects)
w('events.csv', ['dataset_id', 'event_id', 'name', 'scope', 'scope_id', 'frame', 'reference_track_id', 'boundary_policy'],
  [dict(dataset_id='demo', event_id='E_' + s['subject_id'], name='lesion', scope='subject', scope_id=s['subject_id'], frame=EV,
        reference_track_id=s['subject_id'] + '_lesion', boundary_policy='exclude_crossing_step') for s in subjects])
json.dump(dict(dataset_id='demo', frame_interval=1.0, time_unit='min', length_unit='um', frame_interval_source='generator', n_dim=2,
               axis_orientation='y_down', tracking_method='synthetic', data_kind='in_silico',
               causal_use='demonstration of outputs only; generated by tools/make_demo.py with seed 20261214; no biological reading',
               declared={'target_radius': {'lesion': 15.0}, 'detection_radius': 2.0, 'equivalence_margin': {'hedges_g': 0.5, 'n3.mean_speed': 0.05}, 'equivalence_reason': 'demonstration of the output only'},
               localization_error=round(LAT / math.sqrt(12), 3),      # the marks carry no error but that of rounding to the lattice
               seed=20261214), open(os.path.join(OUT, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
print('demo: %d observations, %d tracks (%d tips), %d subjects' % (len(obs), len(tracks), sum(t['role'] == 'tip' for t in tracks), len(subjects)))
