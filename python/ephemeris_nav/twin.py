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
With z (n_dim: 3) two draws more, u4 and u5, give the deviate of z, sqrt(-2 ln u4) cos 2 pi u5; its error has its own SD, sigma_z
(sigma_z_reference for reference points), and z its own lattice, quantum_z. Without a sigma_z the error of z is that of the plane.
"""
import json
import math
import os

import numpy as np
import pandas as pd

from . import space
from .core import MRG_NORM, mrg32k3a, reference_marks

DEFAULTS = dict(frame_step=1, sigma=0.0, sigma_reference=None, quantum=0.0, p_gap=0.0, seed=12345, replicate=0)
DEFAULTS_Z = dict(sigma_z=None, sigma_z_reference=None, quantum_z=0.0)      # with n_dim 3 only


def observe(ds, params):
    """The data set as an instrument would record it. params may hold frame_step, sigma, sigma_reference, quantum, p_gap, seed and replicate;
    what is left out keeps its value in DEFAULTS, which changes nothing."""
    d3 = space.n_dim(ds) == 3; known = dict(DEFAULTS, **(DEFAULTS_Z if d3 else {}))
    odd = sorted(set(params or {}) - set(known))
    if odd:
        raise ValueError('the instrument twin has no parameter %s; it has %s' % (', '.join(map(str, odd)), ', '.join(known)))
    p = dict(known, **(params or {}))
    k = int(p['frame_step']); s = float(p['seed']); r = int(p['replicate'])
    sig_t = float(p['sigma']); sig_r = sig_t if p['sigma_reference'] is None else float(p['sigma_reference'])
    qm = p['quantum']; many = isinstance(qm, dict); pg = float(p['p_gap'])
    if d3:
        zt = sig_t if p['sigma_z'] is None else float(p['sigma_z']); qz = p['quantum_z']; manyz = isinstance(qz, dict)
        zr = float(p['sigma_z_reference']) if p['sigma_z_reference'] is not None else (zt if p['sigma_reference'] is None else sig_r)
    obs = ds['obs']; f0 = int(obs['frame'].min())
    rows = []; at = obs.groupby('track_id', sort=False).indices          # the rows of every track, found once
    for i, tid in enumerate(sorted(at)):
        q = float(qm.get(str(obs['subject_id'].iloc[at[tid][0]]), 0.0)) if many else float(qm)
        qk = (float(qz.get(str(obs['subject_id'].iloc[at[tid][0]]), 0.0)) if manyz else float(qz)) if d3 else 0.0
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
            if d3:
                u4 = next(gen) * MRG_NORM; u5 = next(gen) * MRG_NORM; z = row.z + (zt if row.role == 'tip' else zr) * math.sqrt(-2.0 * math.log(u4)) * math.cos(2.0 * math.pi * u5)
                z = qk * math.floor(z / qk + 0.5) if qk > 0 else z
            if row.role == 'tip' and u3 < pg:
                continue
            d = row._asdict(); d.update(frame=f0 + (int(row.frame) - f0) // k, x=x, y=y, data_kind='in_silico', **(dict(z=z) if d3 else {})); rows.append(d)
    out = pd.DataFrame(rows, columns=list(obs.columns))
    ev = ds['events'].copy()
    if len(ev):
        ev['frame'] = [f0 + -(-(int(f) - f0) // k) for f in ev['frame']]
    acq = dict(ds['acq']); acq['frame_interval'] = float(acq['frame_interval']) * k; acq['data_kind'] = 'in_silico'
    acq['twin'] = dict(frame_step=k, sigma=sig_t, sigma_reference=sig_r, quantum=dict(qm) if many else float(qm), p_gap=pg, seed=s, replicate=r)
    if d3:
        acq['twin'].update(sigma_z=zt, sigma_z_reference=zr, quantum_z=dict(qz) if manyz else float(qz))
    acq['causal_use'] = 'the positions of %s seen through the instrument twin; conditional on the twin and its parameters' % ds['acq'].get('dataset_id', 'a data set')
    return dict(obs=out, tracks=ds['tracks'].copy(), subjects=ds['subjects'].copy(), events=ev, acq=acq, path=None)


def freeze(ds):
    """Every tracked point held at its mean observed position: the data set that marking error alone would turn into tracks."""
    obs = ds['obs'].copy()
    AX = space.axes(ds); m = obs.groupby('track_id')[AX].transform('mean')
    for c in AX:
        obs[c] = m[c]
    obs['data_kind'] = 'in_silico'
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
    if space.n_dim(ds) == 3:                        # the steps of the reference in the plane alone
        flat = metrology[metrology['quantity'] == 'n0.reference_jitter.rms_step_plane']; flat = dict(zip(flat['reference'], flat['value']))
    M = reference_marks(metrology); use = sorted((m['rms'], r) for r, m in M.items() if m['usable'])
    if not use:
        return 0.0, NOT_KNOWN
    out = sorted(r for r, m in M.items() if not m['usable'])
    return (flat[use[0][1]] if space.n_dim(ds) == 3 else use[0][0]) / 2.0, 'half the root-mean-square step of the reference %s, the most static one%s' % (use[0][1], ' marked anew in every frame; left out: %s' % ', '.join(out) if out else '')


def marking_error_z(ds, metrology, sigma):
    """SD of the marking error along z: declared in acquisition.json (localization_error_z), else the root-mean-square step along z of the
    most static usable reference over sqrt(2), else that of the plane, with the reason."""
    if ds['acq'].get('localization_error_z') is not None:
        return float(ds['acq']['localization_error_z']), 'declared in acquisition.json'
    M = reference_marks(metrology); use = sorted((m['rms'], r) for r, m in M.items() if m['usable'])
    z = metrology[metrology['quantity'] == 'n0.reference_jitter.rms_step_z']; z = dict(zip(z['reference'], z['value']))
    if use and z.get(use[0][1], 0.0) > 0:
        return z[use[0][1]] / math.sqrt(2), 'the root-mean-square step along z of the reference %s over the square root of 2' % use[0][1]
    return sigma, 'not known: none was declared, and no reference marked anew in every frame moves along z; the marking error of the plane stands in, and is probably too small'
