"""Simulation-based calibration (level N14, cards calibration_coverage and posterior_contraction) of an exact-likelihood inference.

The inference: the stiffness k and diffusion D of a tethered tip (rung 1, an Ornstein-Uhlenbeck position about an anchor) from its
marks, with Gaussian marking error of a stated SD, by an exact likelihood (Kalman filter) on a grid under a uniform prior on
log k and log D (julia/EphemerisNav, sbc_tether). For each replicate the truth is drawn from the prior, data are simulated and seen
with the true marking error, and the posterior is computed with the assumed one. If the inference is calibrated, the probability
integral transform of the truth in its posterior is uniform: nine in ten 90% central intervals contain the truth.
Scenarios: no marking error; marking error known to the inference; marking error ignored by it; a small design (one track of
fifteen frames) with the error known, where the posterior stays wide.
"""
import json
import os
import subprocess
import tempfile

import numpy as np
import pandas as pd

from .paths import ROOT as HERE, model
SCENARIOS = [('no marking error', 0.0, 0.0, 5, 60), ('marking error known', 0.2, 0.2, 5, 60), ('marking error ignored', 0.2, 0.0, 5, 60),
             ('small design, error known', 0.2, 0.2, 1, 15)]
N_REP = 300


def run(n_rep=N_REP, log=print):
    tmp = tempfile.mkdtemp(prefix='nav_sbc_'); parts = []
    for i, (name, st, sa, nt, nf) in enumerate(SCENARIOS):
        pj = os.path.join(tmp, 'p%d.json' % i); oc = os.path.join(tmp, 'o%d.csv' % i)
        json.dump(dict(**model(), n_rep=n_rep, n_tracks=nt, n_frames=nf, dt=1.0, sigma_true=st, sigma_assumed=sa, seed=31 + 1000 * i), open(pj, 'w', encoding='utf-8', newline='\n'))
        r = subprocess.run(['julia', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), os.path.join(HERE, 'julia', 'run_sbc.jl'), oc, pj], capture_output=True, text=True, encoding='utf-8', errors='replace')
        if r.returncode:
            raise RuntimeError(r.stderr[-1500:])
        d = pd.read_csv(oc); d.insert(0, 'scenario', name)
        for c, v in (('sigma_true', st), ('sigma_assumed', sa), ('n_tracks', nt), ('n_frames', nf), ('frame_interval', 1.0)):
            d[c] = v
        parts.append(d); log('  %s done' % name)
    D = pd.concat(parts, ignore_index=True); D['data_kind'] = 'in_silico'
    D['causal_use'] = 'calibration of an exact-likelihood inference; conditional on the rung-1 tether model and its prior'
    return D


def summary(D):
    rows = []
    for (sc, ), g in D.groupby(['scenario'], sort=False):
        for par in ('k', 'D'):
            u = g['u_' + par].to_numpy()
            hist = np.histogram(u, bins=10, range=(0, 1))[0]
            rows.append(dict(scenario=sc, parameter=par, replicates=len(u), coverage_90=float(((u >= 0.05) & (u <= 0.95)).mean()),
                             share_below_5=float((u < 0.05).mean()), share_above_95=float((u > 0.95).mean()), mean_pit=float(u.mean()),
                             ks_distance=float(np.max(np.abs(np.sort(u) - (np.arange(1, len(u) + 1) - 0.5) / len(u)))),
                             largest_decile_share=float(hist.max() / len(u)), mean_contraction=float(g['contraction_' + par].mean()),
                             sigma_true=float(g['sigma_true'].iloc[0]), sigma_assumed=float(g['sigma_assumed'].iloc[0]),
                             n_tracks=int(g['n_tracks'].iloc[0]), n_frames=int(g['n_frames'].iloc[0]), data_kind='in_silico'))
    return pd.DataFrame(rows)
