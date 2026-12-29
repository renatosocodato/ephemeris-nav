#!/usr/bin/env python3
"""Fixtures of the instrument twin: an input data set of fixtures/analytic, the twin parameters, and the expected output.

fixtures/twin/<case>/{params.json, expected.json}; expected.json lists every output mark (track_id, frame, x, y) and the
frame interval and event frames. Values are derived here without any of the three engines; the marking errors of the noise
case come from R's built-in L'Ecuyer-CMRG generator, a separate implementation of the same generator.
Usage: python3 tools/make_twin_fixtures.py
"""
import csv, json, math, os, subprocess
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FA = os.path.join(HERE, 'fixtures', 'analytic')


def read(name):
    rows = list(csv.DictReader(open(os.path.join(FA, name, 'observations.csv'), encoding='utf-8'))); p = os.path.join(FA, name, 'events.csv')
    ev = list(csv.DictReader(open(p, encoding='utf-8'))) if os.path.exists(p) else []
    return rows, ev


def write(case, dataset, params, marks, dt, events, note):
    d = os.path.join(HERE, 'fixtures', 'twin', case); os.makedirs(d, exist_ok=True)
    json.dump(dict(dataset='fixtures/analytic/' + dataset, params=params, note=note), open(os.path.join(d, 'params.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    json.dump(dict(frame_interval=dt, events=events, marks=marks), open(os.path.join(d, 'expected.json'), 'w', encoding='utf-8', newline='\n'), indent=1)


def R_draws(seeds, n):
    """n uniform draws of R's L'Ecuyer-CMRG stream started at the six-integer seed, after 20 discarded draws."""
    code = 'RNGkind("L\'Ecuyer-CMRG"); set.seed(1); .Random.seed[2:7] <- as.integer(c(%s)); invisible(runif(20)); cat(formatC(runif(%d), digits = 17, format = "g"))' % (','.join(str(int(x)) for x in seeds), n)
    return [float(v) for v in subprocess.run(['Rscript', '-e', code], capture_output=True, text=True, check=True, encoding='utf-8', errors='replace').stdout.split()]


# 1. Quantisation only: the straight walk (tip at x = 1..6, soma at the origin) on a lattice of 0.3: v -> 0.3 * floor(v / 0.3 + 1/2).
rows, ev = read('straight'); q = 0.3
marks = [dict(track_id=r['track_id'], frame=int(r['frame']), x=q * math.floor(float(r['x']) / q + 0.5), y=q * math.floor(float(r['y']) / q + 0.5)) for r in rows]
write('quantise', 'straight', dict(quantum=q), marks, 1.0, [], 'lattice of 0.3, no marking error')

# 2. Subsampling by 2: the event data set (frames 1..6, event at 4) keeps frames 1, 3, 5, renumbered 1, 2, 3; the event moves to
#    the first kept frame at or after it, frame 5, renumbered 3; the frame interval doubles.
rows, ev = read('event')
marks = [dict(track_id=r['track_id'], frame=1 + (int(r['frame']) - 1) // 2, x=float(r['x']), y=float(r['y'])) for r in rows if (int(r['frame']) - 1) % 2 == 0]
write('subsample', 'event', dict(frame_step=2), marks, 2.0, [3], 'every second frame')

# 3. Every tip mark missing: only the references remain.
rows, ev = read('event')
marks = [dict(track_id=r['track_id'], frame=int(r['frame']), x=float(r['x']), y=float(r['y'])) for r in rows if r['role'] != 'tip']
write('gaps', 'event', dict(p_gap=1.0), marks, 1.0, [4], 'every tip mark dropped')

# 4. Marking error of SD 0.5 per axis on the straight walk. Tracks in the order A_soma (index 0), A_tip (index 1); seed 12345,
#    replicate 0: stream (12345, 12345 + i + 1, 12345, 12352, 12345, 12345 + i + 1); three draws per mark.
rows, ev = read('straight'); s = 12345; sd = 0.5; marks = []
for i, tid in enumerate(sorted({r['track_id'] for r in rows})):
    g = sorted([r for r in rows if r['track_id'] == tid], key=lambda r: int(r['frame']))
    u = R_draws((s, s + i + 1, s, s + 7, s, s + i + 1), 3 * len(g))
    for j, r in enumerate(g):
        u1, u2 = u[3 * j], u[3 * j + 1]; rad = math.sqrt(-2 * math.log(u1))
        marks.append(dict(track_id=tid, frame=int(r['frame']), x=float(r['x']) + sd * rad * math.cos(2 * math.pi * u2), y=float(r['y']) + sd * rad * math.sin(2 * math.pi * u2)))
write('noise', 'straight', dict(sigma=sd), marks, 1.0, [], 'marking error of SD 0.5 per axis')
# 5. A lattice of its own for each subject: the first subject of the groups on 0.3, the second on 0.5, the others on none.
rows, ev = read('groups'); subj = sorted({r['subject_id'] for r in rows}); Q = {subj[0]: 0.3, subj[1]: 0.5}
marks = [dict(track_id=r['track_id'], frame=int(r['frame']), **{c: Q[r['subject_id']] * math.floor(float(r[c]) / Q[r['subject_id']] + 0.5) if r['subject_id'] in Q else float(r[c]) for c in 'xy'}) for r in rows]
dt = json.load(open(os.path.join(FA, 'groups', 'acquisition.json'), encoding='utf-8'))['frame_interval']
write('lattices', 'groups', dict(quantum=Q), marks, dt, [int(e['frame']) for e in ev], 'a lattice for each subject')
# 6. Positions with z: SD 0.5 in the plane and 0.8 along z, then a lattice of 0.2 in the plane and 0.7 along z. Five draws per mark: the
#    three of the plane, then u4 and u5 for z.
rows, ev = read('helix'); marks = []; on = lambda v, q: q * math.floor(v / q + 0.5)
for i, tid in enumerate(sorted({r['track_id'] for r in rows})):
    g = sorted([r for r in rows if r['track_id'] == tid], key=lambda r: int(r['frame']))
    u = R_draws((s, s + i + 1, s, s + 7, s, s + i + 1), 5 * len(g))
    for j, r in enumerate(g):
        u1, u2, _, u4, u5 = u[5 * j:5 * j + 5]; rad = 0.5 * math.sqrt(-2 * math.log(u1))
        marks.append(dict(track_id=tid, frame=int(r['frame']), x=on(float(r['x']) + rad * math.cos(2 * math.pi * u2), 0.2), y=on(float(r['y']) + rad * math.sin(2 * math.pi * u2), 0.2),
                          z=on(float(r['z']) + 0.8 * math.sqrt(-2 * math.log(u4)) * math.cos(2 * math.pi * u5), 0.7)))
write('space', 'helix', dict(sigma=0.5, sigma_z=0.8, quantum=0.2, quantum_z=0.7), marks, 1.0, [], 'marking error and lattice of z apart from those of the plane')
print('twin fixtures written: quantise, subsample, gaps, noise, lattices, space')
