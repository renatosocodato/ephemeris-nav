"""Contrasts at a zero difference (level N14, card false_positive_rate_at_zero), read as calibration, never as a gate.

Two groups are drawn from tracks of the same rung-1 model, so the true difference between them is zero, and contrasted with the
engine's own inference (core.infer: difference of means with a 90% bootstrap interval, Hedges g, permutation p with its floor).
Two scenarios:
  same_error     both groups seen through the twin with the same marking error;
  doubled_error  the movement is the same but the second group is seen with twice the marking error, as when a condition is
            imaged in another session or by another annotator.
For each model, metric, scenario and group size, over many replicate pairs of groups: the share of p-values at or below 0.01,
0.05 and 0.10 (a calibrated test gives 1%, 5% and 10% under the null), and the coverage of the 90% interval of the difference
(the share of intervals that contain zero; 90% when calibrated). Tracks are independent: each replicate draws two disjoint sets
of tracks from a pool of simulated tracks (numpy generator, seed 12345).
"""
import os
import tempfile

import numpy as np
import pandas as pd

from . import core, recovery, twin

POOL = 1200
FRAME_INTERVAL, N_FRAMES = 1.0, 60
SIGMA_NULL, SIGMA_NUISANCE = 0.05, 0.10
GROUP_SIZES = (8, 16, 36)
REPLICATES = 200


def pools(models, log=print):
    """Track metrics of POOL tracks per model at the reference design, seen at both marking errors (disjoint tracks)."""
    tmp = tempfile.mkdtemp(prefix='nav_fp_'); k = int(round(FRAME_INTERVAL / recovery.H)); out = {}
    old = recovery.N_TRACKS; recovery.N_TRACKS = 2 * POOL
    try:
        for model in models:
            fine = recovery.simulate(model, tmp, N_FRAMES * k + 1, seed=777)
            ids = sorted(fine['tracks'][fine['tracks']['role'] == 'tip']['track_id'])
            for tag, sig, part in (('low', SIGMA_NULL, ids[:POOL]), ('high', SIGMA_NUISANCE, ids[POOL:])):
                keep = set(part) | {t + '_soma' for t in part} | {'lesion'}
                ds = dict(fine, obs=fine['obs'][fine['obs']['track_id'].isin(keep)], tracks=fine['tracks'][fine['tracks']['track_id'].isin(keep)])
                M = core.compute(twin.observe(ds, dict(frame_step=k, sigma=sig, sigma_reference=0.0, seed=core.RNG_SEED, replicate=7 if tag == 'low' else 8)),
                                 summaries=False)['track_metrics_long']
                out[(model, tag)] = M
            log('  pool of %s done' % model)
    finally:
        recovery.N_TRACKS = old
    return out


def run(models=('persistent', 'run_pause', 'tether', 'biased'), log=print):
    P = pools(models, log); rng = np.random.default_rng(12345); rows = []
    for model in models:
        mets = [m for (m, r) in recovery.truths(model, recovery.PARAMS, FRAME_INTERVAL)]
        refs = {m: r for (m, r) in recovery.truths(model, recovery.PARAMS, FRAME_INTERVAL)}
        for scen in ('same_error', 'doubled_error'):
            A = P[(model, 'low')]; B = P[(model, 'low' if scen == 'same_error' else 'high')]
            A = A[A['metric'].isin(mets) & (A['reference'] == A['metric'].map(refs))]; B = B[B['metric'].isin(mets) & (B['reference'] == B['metric'].map(refs))]
            ta = sorted(A['track_id'].unique()); tb = sorted(B['track_id'].unique())
            for n in GROUP_SIZES:
                res = {m: [] for m in mets}
                for r in range(REPLICATES):
                    if scen == 'same_error':
                        pick = rng.choice(len(ta), 2 * n, replace=False); ga = [ta[i] for i in pick[:n]]; gb = [ta[i] for i in pick[n:]]
                    else:
                        ga = [ta[i] for i in rng.choice(len(ta), n, replace=False)]; gb = [tb[i] for i in rng.choice(len(tb), n, replace=False)]
                    T = pd.concat([A[A['track_id'].isin(ga)].assign(subject_id='A'), B[B['track_id'].isin(gb)].assign(subject_id='B')], ignore_index=True)
                    _, C = core.infer([(T, 'track')], pd.DataFrame(dict(dataset_id='fp', subject_id=['A', 'B'], group=['G1', 'G2'])))
                    for c in C.itertuples():
                        res[c.metric].append((c.permutation_p, c.difference_ci90_low, c.difference_ci90_high, c.hedges_g, c.p_floor))
                for m in mets:
                    a = np.array(res[m], float)
                    if not len(a):
                        continue
                    rows.append(dict(model=model, metric=m, reference=refs[m], scenario=scen, n_per_group=n, replicates=len(a),
                                     share_p_le_001=float((a[:, 0] <= 0.01).mean()), share_p_le_005=float((a[:, 0] <= 0.05).mean()), share_p_le_010=float((a[:, 0] <= 0.10).mean()),
                                     coverage_ci90=float(((a[:, 1] <= 0) & (a[:, 2] >= 0)).mean()), median_abs_g=float(np.nanmedian(np.abs(a[:, 3]))), p_floor=float(np.nanmax(a[:, 4])),
                                     frame_interval=FRAME_INTERVAL, n_frames=N_FRAMES, sigma_first=SIGMA_NULL, sigma_second=SIGMA_NULL if scen == 'same_error' else SIGMA_NUISANCE))
            log('  %s, %s done' % (model, scen))
    R = pd.DataFrame(rows); R['data_kind'] = 'in_silico'; R['causal_use'] = 'calibration of contrasts at a zero difference; conditional on the rung-1 model and the twin'
    return R
