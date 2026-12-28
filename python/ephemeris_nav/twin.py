"""The instrument twin: what the instrument would record of a set of positions (architecture component instrument_twin).

observe(ds, params) degrades canonical tables as the instrument does, in this order:
  1. frame subsampling by an integer step k (frames renumbered from the first frame; events moved to the first kept frame
     at or after them; the frame interval multiplied by k);
  2. marking error: an isotropic Gaussian error of SD sigma per axis per mark (sigma_reference for reference points);
  3. coordinate quantisation to a lattice q: v -> q * floor(v / q + 1/2); q is one number, or one per subject (a mapping), for
     recordings made at different magnifications;
  4. missing marks: each tip mark is dropped with probability p_gap (references are kept).
Random numbers come from the engine's generator, MRG32k3a, one stream per track and replicate, so the three languages draw the
same numbers: tracks in the order of track_id (0-based index i), stream seed (s + r, s + i + 1, s, s + 7, s + r, s + i + 1) for
seed s and replicate r, 20 draws discarded, then three draws per kept mark in the order of frames: u1 and u2 give two normal
deviates by the Box-Muller transform, sqrt(-2 ln u1) (cos 2 pi u2, sin 2 pi u2), and u3 decides a missing mark (u3 < p_gap).
"""
import json
import math
import os

import numpy as np
import pandas as pd

from .core import MRG_NORM, mrg32k3a, reference_marks

DEFAULTS = dict(frame_step=1, sigma=0.0, sigma_reference=None, quantum=0.0, p_gap=0.0, seed=12345, replicate=0)


def observe(ds, params):
    """The data set as an instrument would record it. params may hold frame_step, sigma, sigma_reference, quantum, p_gap, seed and replicate;
    what is left out keeps its value in DEFAULTS, which changes nothing."""
    odd = sorted(set(params or {}) - set(DEFAULTS))
    if odd:
        raise ValueError('the instrument twin has no parameter %s; it has %s' % (', '.join(map(str, odd)), ', '.join(DEFAULTS)))
    p = dict(DEFAULTS, **(params or {}))
    k = int(p['frame_step']); s = float(p['seed']); r = int(p['replicate'])
    sig_t = float(p['sigma']); sig_r = sig_t if p['sigma_reference'] is None else float(p['sigma_reference'])
    qm = p['quantum']; many = isinstance(qm, dict); pg = float(p['p_gap'])
    obs = ds['obs']; f0 = int(obs['frame'].min())
    rows = []; at = obs.groupby('track_id', sort=False).indices          # the rows of every track, found once
    for i, tid in enumerate(sorted(at)):
        q = float(qm.get(str(obs['subject_id'].iloc[at[tid][0]]), 0.0)) if many else float(qm)
        g = obs.iloc[at[tid]].sort_values('frame', kind='stable')
        g = g[(g['frame'] - f0) % k == 0]
        gen = mrg32k3a((s + r, s + i + 1, s, s + 7, s + r, s + i + 1))
        for _ in range(20):
            next(gen)
        for row in g.itertuples(index=False):
            u1 = next(gen) * MRG_NORM; u2 = next(gen) * MRG_NORM; u3 = next(gen) * MRG_NORM
            rad = math.sqrt(-2.0 * math.log(u1)); sd = sig_t if row.role == 'tip' else sig_r
            x = row.x + sd * rad * math.cos(2.0 * math.pi * u2); y = row.y + sd * rad * math.sin(2.0 * math.pi * u2)
            if q > 0:
                x = q * math.floor(x / q + 0.5); y = q * math.floor(y / q + 0.5)
            if row.role == 'tip' and u3 < pg:
                continue
            d = row._asdict(); d.update(frame=f0 + (int(row.frame) - f0) // k, x=x, y=y, data_kind='in_silico'); rows.append(d)
    out = pd.DataFrame(rows, columns=list(obs.columns))
    ev = ds['events'].copy()
    if len(ev):
        ev['frame'] = [f0 + -(-(int(f) - f0) // k) for f in ev['frame']]
    acq = dict(ds['acq']); acq['frame_interval'] = float(acq['frame_interval']) * k; acq['data_kind'] = 'in_silico'
    acq['twin'] = dict(frame_step=k, sigma=sig_t, sigma_reference=sig_r, quantum=dict(qm) if many else float(qm), p_gap=pg, seed=s, replicate=r)
    acq['causal_use'] = 'the positions of %s seen through the instrument twin; conditional on the twin and its parameters' % ds['acq'].get('dataset_id', 'a data set')
    return dict(obs=out, tracks=ds['tracks'].copy(), subjects=ds['subjects'].copy(), events=ev, acq=acq, path=None)


def freeze(ds):
    """Every tracked point held at its mean observed position: the data set that marking error alone would turn into tracks."""
    obs = ds['obs'].copy()
    m = obs.groupby('track_id')[['x', 'y']].transform('mean')
    obs['x'] = m['x']; obs['y'] = m['y']; obs['data_kind'] = 'in_silico'
    return dict(ds, obs=obs)


def write(ds, path):
    """Write a data set as canonical tables."""
    os.makedirs(path, exist_ok=True)
    ds['obs'].to_csv(os.path.join(path, 'observations.csv'), index=False, float_format='%.17g', lineterminator='\n')
    ds['tracks'].to_csv(os.path.join(path, 'tracks.csv'), index=False, lineterminator='\n')
    ds['subjects'].to_csv(os.path.join(path, 'subjects.csv'), index=False, lineterminator='\n')
    if len(ds['events']):
        ds['events'].to_csv(os.path.join(path, 'events.csv'), index=False, lineterminator='\n')
    json.dump(ds['acq'], open(os.path.join(path, 'acquisition.json'), 'w', encoding='utf-8', newline='\n'), indent=1)


NOT_KNOWN = 'not known: none was declared, and no reference was marked anew in every frame; set to zero, so no value is called recoverable'


def marking_error(ds, metrology):
    """Per-axis SD of the marking error: declared in acquisition.json (localization_error), else half the root-mean-square step of the
    most static reference (two independent marks of a fixed point differ by an error of SD 2 sigma in the plane). A reference whose marks
    were copied from frame to frame, wholly or often (core.reference_marks), says nothing of the error and is left out. With nothing left the
    error is NOT_KNOWN."""
    for k in ('localization_error', 'marking_error'):          # marking_error: the name before 0.1.0
        if ds['acq'].get(k) is not None:
            return float(ds['acq'][k]), 'declared in acquisition.json'
    M = reference_marks(metrology); use = sorted((m['rms'], r) for r, m in M.items() if m['usable'])
    if not use:
        return 0.0, NOT_KNOWN
    out = sorted(r for r, m in M.items() if not m['usable'])
    return use[0][0] / 2.0, 'half the root-mean-square step of the reference %s, the most static one%s' % (use[0][1], ' marked anew in every frame; left out: %s' % ', '.join(out) if out else '')
