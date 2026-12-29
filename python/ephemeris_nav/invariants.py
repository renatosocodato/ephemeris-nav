"""The eight cross-level invariants (spec/architecture.yaml, invariants), as code: a pure function of the tables of a bundle.

Each check returns a MARGIN, not only a verdict: positive when the statement holds, negative when it is violated, with the two
sides (lhs, rhs) and their units. The status is one of
  holds | violated            the statement computed within its conditions;
  outside_validity            computed, but the conditions of the statement are not met (the margin is shown, the verdict is not);
  not_computable              an input is absent (the model was not fitted, a constant is not declared, a formula awaits checking).
Constants come from spec/physics.yaml, overridden by acquisition.physics of the data set. The function reads only bundle tables,
so the R and Julia ports read the same files and must give the same rows (conformance).

Checks and margins (log10 of a ratio unless stated):
  energy_covers_dissipation / tur_bound        P = outward advance / delta * N filaments * free energy per ATP (k_B T per time)
                                               against sigma = 2 m^2 / s^2, the uncertainty-relation bound on the radial current
                                               (m the pooled rate of the net range change, s^2 its variance per unit time over tracks);
                                               margin log10(P / sigma). Steady state assumed: the post epoch is outside validity.
  information_within_cost / heading_target     I = mutual information of heading and target-direction sectors (Miller-Madow), bits per
                                               time; bound P / ln 2; margin log10(bound / I).
  polymer_conservation / shared_pool           committed = rho * sum over tips of (range to the soma - r_base), the 90th percentile over
                                               cells of each cell's largest value; against the upper 90% bound of the rung-5 pool.
  activity_consistency / time_reversal         A = <dd^3> / <dd^2>^(3/2) of the range increments; the rung-2 tether is reversible, so its
                                               90% interval (tracks resampled) should hold 0; margin min(hi, -lo) / half-width.
  geometry_consistency / reverse_triangle      |d[i+1] - d[i]| <= ||w[i]|| for every step (w the reference-relative step); margin
                                               (numerical zero - largest excess) / median ||w||.
  geometry_consistency / two_centre_triangle   |d1 - d2| <= D12 <= d1 + d2 at every frame with two references.
  sensing_within_physics / sensing_limit       observed angular error over the smallest a perfect absorber of the tip's size allows; margin its
                                               log10. Needs the cue declared under acquisition.physics.
  load_within_mechanics / stall                F (rung-7 load) against N * (k_B T / delta) ln(kon / koff), N = nu / kc.
  load_within_mechanics / buckling             median longest range to the soma against (pi/2) sqrt(k_B T L_p I(N) / F).
  control_matches_response / <summary>         each response summary of the rung-4 posterior predictive check: margin
                                               1 - |observed - mid| / half-width of the 90% predictive interval.
"""
import json
import math
import os

import numpy as np
import pandas as pd
import yaml

from . import core, physical, space

from .paths import ROOT as HERE, TEXT
TO_UM = {'um': 1.0, 'µm': 1.0, 'micrometre': 1.0, 'micrometer': 1.0, 'nm': 1e-3, 'mm': 1e3}
LEVELS = {'energy_covers_dissipation': 'N8, N7', 'information_within_cost': 'N11, N8', 'polymer_conservation': 'N9, N8',
          'activity_consistency': 'N12, N7', 'geometry_consistency': 'N1, N6', 'sensing_within_physics': 'N11, N10, N18',
          'load_within_mechanics': 'N17, N8', 'control_matches_response': 'N19, N12'}
ORDER = list(LEVELS)
RESPONSE = ['m.onset_median|post', 'm.rise_median|post', 'lesion.n6.approach_rate|post']
COLS = ['invariant', 'check', 'levels', 'group', 'epoch', 'reference', 'lhs_name', 'lhs', 'rhs_name', 'rhs', 'unit', 'margin', 'status',
        'reason', 'inputs', 'data_kind', 'causal_use']


def constants(bundle, spec_dir=None):
    """Resolve the constants (spec/physics.yaml, overridden by acquisition.physics) and write them beside the tables, so that the
    three implementations read the same values: tables/models/invariants_constants.json."""
    T = os.path.join(bundle, 'tables'); acq = json.load(open(os.path.join(T, 'ingest', 'acquisition.json'), encoding='utf-8'))
    c, P, over = physical.resolve(acq, spec_dir)
    out = dict(constants=c, model_constants={k: {a: b for a, b in v.items() if a != 'source'} for k, v in P['model_constants'].items()},
               pending=P.get('pending', {}), overridden=over)
    os.makedirs(os.path.join(T, 'models'), exist_ok=True)
    json.dump(out, open(os.path.join(T, 'models', 'invariants_constants.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    return out


def _read(T, sub, name):
    p = os.path.join(T, sub, name + '.csv')
    if not os.path.exists(p) or os.path.getsize(p) < 3:
        return None
    d = pd.read_csv(p, keep_default_na=False, na_values=['', 'NA', 'NaN', 'nan'], dtype=str if name == 'subjects' else TEXT); return d if len(d) else None


def _status(margin, valid=True, tol=0.0):
    if margin is None or (isinstance(margin, float) and math.isnan(margin)):
        return 'not_computable'
    if not valid:
        return 'outside_validity'
    return 'holds' if margin >= -tol else 'violated'


def _l10(a, b):
    return math.log10(a / b) if a > 0 and b > 0 else float('nan')


def run(bundle, spec_dir=None):
    """The eight invariants of a bundle, from its tables: one row per check, group, epoch and reference, with both sides, a margin and a status."""
    T = os.path.join(bundle, 'tables')
    acq = json.load(open(os.path.join(T, 'ingest', 'acquisition.json'), encoding='utf-8'))
    K_ = constants(bundle, spec_dir); C, MC, PEND, over = K_['constants'], K_['model_constants'], K_['pending'], K_['overridden']
    dt = float(acq['frame_interval']); tu = acq['time_unit']; lu = acq['length_unit']; f_um = TO_UM.get(str(lu))
    S = _read(T, 'ingest', 'subjects'); K = _read(T, 'ingest', 'tracks'); O = _read(T, 'ingest', 'observations'); d3 = acq.get('n_dim') == 3; AX = ['x', 'y', 'z'] if d3 else ['x', 'y']
    gcol = [c for c in S.columns if c not in ('dataset_id', 'subject_id')][0]
    grp = dict(zip(S['subject_id'], S[gcol].astype(str))); groups = list(dict.fromkeys(grp.values()))
    tips = K[K['role'] == 'tip'][['track_id', 'unit_id', 'subject_id']].copy(); tips['group'] = tips['subject_id'].map(grp)
    tgroup = dict(zip(tips['track_id'], tips['group'])); tunit = dict(zip(tips['track_id'], tips['unit_id']))
    SR = _read(T, 'primitives', 'steps_reference'); ST = _read(T, 'primitives', 'steps')
    if SR is None:                                 # no reference point: the checks that need a range have no rows
        SR = pd.DataFrame(columns=['track_id', 'epoch', 'reference', 'frame0', 'range0', 'range1', 'range_rate', 'bearing'])
    SR = SR[SR['track_id'].isin(tgroup)].copy(); SR['group'] = SR['track_id'].map(tgroup); SR['reference'] = SR['reference'].astype(str)
    FG = _read(T, 'models', 'filament_groups'); SP = _read(T, 'models', 'sbi_posteriors'); PP = _read(T, 'models', 'sbi_predictive')
    LT = _read(T, 'models', 'landscape_tracks')
    kind = 'hybrid'; dk = acq.get('data_kind', 'empirical')
    rows = []
    note = ('constants overridden by the data set: %s' % ', '.join(over)) if over else ''

    def add(inv, check, g, ep, ref, ln, l, rn, r, unit, margin, status, reason, inputs, causal):
        rows.append(dict(invariant=inv, check=check, levels=LEVELS[inv], group=g, epoch=ep, reference=ref, lhs_name=ln, lhs=l, rhs_name=rn, rhs=r,
                         unit=unit, margin=margin, status=status, reason='; '.join(x for x in (reason, note) if x), inputs=inputs,
                         data_kind=kind if dk == 'empirical' else dk, causal_use=causal))

    keys = [(g, ep, rf) for g in groups for ep in sorted(SR['epoch'].unique()) for rf in sorted(SR['reference'].unique())
            if ((SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == rf)).any()]
    nbar = {}
    if FG is not None:
        for r in FG.itertuples():
            nbar[(str(r.group), str(r.epoch))] = max(float(r.nucleation_rate) / float(r.capping_rate), 1.0)
    supply = {}

    # 1. energy covers dissipation
    for g, ep, rf in keys:
        z = SR[(SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == rf)]
        dd = z['range1'] - z['range0']
        per = pd.DataFrame(dict(track_id=z['track_id'], J=dd, out=dd.clip(lower=0.0))).groupby('track_id', sort=True).agg(J=('J', 'sum'), out=('out', 'sum'), n=('J', 'size'))
        per['T'] = per['n'] * dt
        cause = 'conditional on one ATP per subunit added, on N filaments of the rung-7 model (1 when not fitted) and on a steady state'
        inp = 'primitives/steps_reference, models/filament_groups'
        if len(per) < 3 or f_um is None:
            add('energy_covers_dissipation', 'tur_bound', g, ep, rf, 'ATP power', float('nan'), 'dissipation bound', float('nan'), 'k_B T/' + tu, float('nan'),
                'not_computable', 'fewer than three tracks' if len(per) < 3 else 'length unit %s has no conversion to um' % lu, inp, cause); continue
        m = per['J'].sum() / per['T'].sum(); s2 = float(((per['J'] - m * per['T']) ** 2).sum() / per['T'].sum())
        sig = 2 * m * m / s2 if s2 > 0 else float('nan')
        N = nbar.get((g, ep)); adv = per['out'].sum() / per['T'].sum() * f_um
        P = adv / C['delta_um'] * (N or 1.0) * C['atp_free_energy_kT']; supply[(g, ep, rf)] = P
        rs = ('N = %.3g filaments (rung 7, at least 1)' % N) if N else 'N = 1 (rung 7 not fitted): the lowest ATP power'
        if sig == 0 or (m == 0):
            add('energy_covers_dissipation', 'tur_bound', g, ep, rf, 'ATP power', P, 'dissipation bound', 0.0, 'k_B T/' + tu, float('inf'), 'holds', rs + '; zero mean current', inp, cause)
            continue
        mg = _l10(P, sig); valid = ep != 'post'
        add('energy_covers_dissipation', 'tur_bound', g, ep, rf, 'ATP power', P, 'dissipation bound', sig, 'k_B T/' + tu, mg, _status(mg, valid),
            rs + ('' if valid else '; the uncertainty relation assumes a steady state, which the post epoch is not'), inp, cause)

    # 2. information within cost
    if ST is not None:
        J_ = SR.merge(ST[['track_id', 'epoch', 'frame0', 'heading', 'planar_speed'] + ['elevation'] * d3], on=['track_id', 'epoch', 'frame0'])
        J_ = J_[(J_['planar_speed'] > 0) & J_['heading'].notna() & J_['bearing'].notna()]
        k = 8 if d3 else int(C['heading_sectors'])          # in space: the eight octants
        for g, ep, rf in keys:
            z = J_[(J_['group'] == g) & (J_['epoch'] == ep) & (J_['reference'] == rf)]
            cause = 'conditional on the sectors, on the information per step standing for the learning rate of the cited bound, and on the ATP power of the energy check as the dissipation available'
            inp = 'primitives/steps, primitives/steps_reference, the energy check'
            P = supply.get((g, ep, rf))
            if len(z) < 2 * k * k or P is None:
                add('information_within_cost', 'heading_target', g, ep, rf, 'information rate', float('nan'), 'cost bound', float('nan'), 'bits/' + tu, float('nan'),
                    'not_computable', 'fewer than %d steps' % (2 * k * k) if P is not None else 'no ATP power for this group, epoch and reference', inp, cause); continue
            h = z['heading'].to_numpy(float); tgt = np.mod(h + z['bearing'].to_numpy(float) + math.pi, 2 * math.pi) - math.pi
            sec = lambda a: ((np.mod(a + math.pi, 2 * math.pi) + 1e-9) / (2 * math.pi / k)).astype(int) % k      # a direction on the edge of two sectors (positions on a lattice) goes to the upper one
            x, y = (space.octant(h, z['elevation']), space.octant(z['target_azimuth'], z['target_elevation'])) if d3 else (sec(h), sec(tgt)); n = len(x)
            def H(c):
                c = c[c > 0]; p = c / n
                return float(-(p * np.log(p)).sum() + (len(c) - 1) / (2 * n))
            I = (H(np.bincount(x, minlength=k)) + H(np.bincount(y, minlength=k)) - H(np.bincount(x * k + y, minlength=k * k))) / math.log(2) / dt
            bound = P / math.log(2)
            if I <= 0:
                add('information_within_cost', 'heading_target', g, ep, rf, 'information rate', I, 'cost bound', bound, 'bits/' + tu, float('inf'), 'holds',
                    'no information above the bias correction', inp, cause); continue
            mg = _l10(bound, I)
            add('information_within_cost', 'heading_target', g, ep, rf, 'information rate', I, 'cost bound', bound, 'bits/' + tu, mg, _status(mg), '', inp, cause)

    # 3. polymer conservation
    r5 = MC['rung5']; inp = 'primitives/steps_reference, models/sbi_posteriors (rung 5)'
    cause = 'conditional on the rung-5 model (one pool, polymer proportional to tip length above r_base)'
    for g in groups:
        for ep in sorted(SR['epoch'].unique()):
            z = SR[(SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == 'soma')]
            if not len(z):
                continue
            z = z.assign(unit=z['track_id'].map(tunit), L=(z['range0'] * (f_um or float('nan')) - r5['r_base_um']).clip(lower=0.0) * r5['rho'])
            cm = []
            for u, gu in z.groupby('unit', sort=True):
                n = gu['track_id'].nunique()
                if n < 2:
                    continue
                w = gu.pivot_table(index='frame0', columns='track_id', values='L', aggfunc='first').dropna()
                if len(w):
                    cm.append(float(w.sum(axis=1).max()))
            pr = None
            if SP is not None:
                q = SP[(SP['rung'] == 5) & (SP['parameter'] == 'pool') & (SP['group'].astype(str) == g) & (SP['epoch'].astype(str) == ep)]
                pr = float(q['ci90_high'].iloc[0]) if len(q) else None
            if not cm or pr is None or f_um is None:
                add('polymer_conservation', 'shared_pool', g, ep, 'soma', 'committed polymer', float('nan'), 'pool (upper 90%)', float('nan'), 'um', float('nan'),
                    'not_computable', 'no cell with two tips marked together' if not cm else ('rung 5 not fitted' if pr is None else 'length unit %s' % lu), inp, cause); continue
            lhs = core.qtl(np.sort(np.array(cm)), 0.9); mg = _l10(pr, lhs) if lhs > 0 else float('inf')
            add('polymer_conservation', 'shared_pool', g, ep, 'soma', 'committed polymer (90th percentile of cells)', lhs, 'pool (upper 90%)', pr, 'um', mg, _status(mg),
                '%d cells' % len(cm), inp, cause)

    # 4. activity consistency
    inp = 'primitives/steps_reference, models/landscape_tracks'
    cause = 'conditional on the rung-2 tether being a passive, reversible process in a steady state'
    for g, ep, rf in keys:
        z = SR[(SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == rf)]
        fitted = LT is not None and len(LT) and ((LT['epoch'] == ep) & (LT['reference'].astype(str) == rf) & LT['track_id'].isin(z['track_id'])).any()
        tr = sorted(z['track_id'].unique())
        if not fitted or len(tr) < 3:
            add('activity_consistency', 'time_reversal', g, ep, rf, 'increment asymmetry', float('nan'), 'reversible model', 0.0, '1', float('nan'), 'not_computable',
                'rung 2 not fitted for this epoch and reference' if not fitted else 'fewer than three tracks', inp, cause); continue
        dd = (z['range1'] - z['range0']).to_numpy(float); ti = pd.Categorical(z['track_id'], categories=tr).codes
        s2 = np.bincount(ti, weights=dd ** 2, minlength=len(tr)); s3 = np.bincount(ti, weights=dd ** 3, minlength=len(tr)); nn = np.bincount(ti, minlength=len(tr)).astype(float)
        A = lambda ix: (s3[ix].sum(axis=-1) / nn[ix].sum(axis=-1)) / np.maximum(s2[ix].sum(axis=-1) / nn[ix].sum(axis=-1), 1e-300) ** 1.5
        a0 = float(A(np.arange(len(tr)))); B = core.boot_indices(len(tr), 0); ab = np.sort(A(B))
        lo, hi = core.qtl(ab, 0.05), core.qtl(ab, 0.95); half = (hi - lo) / 2
        mg = min(hi, -lo) / half if half > 0 else float('nan'); valid = ep != 'post'
        add('activity_consistency', 'time_reversal', g, ep, rf, 'increment asymmetry', a0, 'reversible model', 0.0, '1', mg, _status(mg, valid),
            '90%% interval %.3g to %.3g' % (lo, hi) + ('' if valid else '; the post epoch is not a steady state'), inp, cause)

    # 5. geometry consistency
    inp = 'ingest/observations, primitives/steps_reference'
    cause = 'arithmetic of the positions: no model'
    R_ = O[O['role'].astype(str).str.startswith('reference:')].copy(); R_['name'] = R_['role'].str.split(':').str[1]
    Tp = O[O['track_id'].isin(tgroup)][['track_id', 'subject_id', 'unit_id', 'frame'] + AX]
    pos = {}
    for rf in sorted(SR['reference'].unique()):
        q = R_[R_['name'] == rf]
        sub = (q['unit_id'].fillna('') == '').all()
        on = ['subject_id', 'frame'] if sub else ['unit_id', 'frame']
        pos[rf] = Tp.merge(q[on + AX].rename(columns={c: 'q' + c for c in AX}), on=on)
    for g, ep, rf in keys:
        z = SR[(SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == rf)][['track_id', 'frame0', 'range0', 'range1']]
        P0 = pos[rf][['track_id', 'frame'] + AX + ['q' + c for c in AX]]
        a = z.merge(P0.rename(columns={'frame': 'frame0'}), on=['track_id', 'frame0'])
        a = a.merge(P0.assign(frame0=P0['frame'] - 1).drop(columns='frame'), on=['track_id', 'frame0'], suffixes=('', '_1'))
        if not len(a):
            continue
        w = pd.Series(space.norm(np.column_stack([(a[c + '_1'] - a['q' + c + '_1']) - (a[c] - a['q' + c]) for c in AX])), index=a.index)
        ex = float(((a['range1'] - a['range0']).abs() - w).max()); sc = core.qtl(np.sort(w[w > 0].to_numpy(float)), 0.5) if (w > 0).any() else 1.0
        tol = 1e-9 * max(1.0, float(a['range0'].abs().max()))
        mg = (tol - ex) / sc
        add('geometry_consistency', 'reverse_triangle', g, ep, rf, 'largest |range change| - |relative step|', ex, 'numerical zero', tol, lu, mg, _status(mg),
            '%d steps' % len(a), inp, cause)
    refs = sorted(pos)
    for i in range(len(refs)):
        for j in range(i + 1, len(refs)):
            r1, r2 = refs[i], refs[j]
            m_ = pos[r1].merge(pos[r2], on=['track_id', 'subject_id', 'unit_id', 'frame'] + AX, suffixes=('1', '2'))
            if not len(m_):
                continue
            m_['group'] = m_['track_id'].map(tgroup)
            gap = lambda a, b: pd.Series(space.norm(np.column_stack([m_[a % c] - m_[b % c] for c in AX])), index=m_.index); d1, d2 = gap('%s', 'q%s1'), gap('%s', 'q%s2')
            D = gap('q%s1', 'q%s2')
            m_['ex'] = np.maximum((d1 - d2).abs() - D, D - (d1 + d2)); m_['sc'] = D
            for g, gg in m_.groupby('group', sort=False):
                ex = float(gg['ex'].max()); sc = core.qtl(np.sort(gg['sc'].to_numpy(float)), 0.5) or 1.0; tol = 1e-9 * max(1.0, float(gg['sc'].max()))
                mg = (tol - ex) / sc
                add('geometry_consistency', 'two_centre_triangle', g, 'all frames', '%s and %s' % (r1, r2), 'largest triangle excess', ex, 'numerical zero', tol, lu,
                    mg, _status(mg), '%d frames' % len(gg), inp, cause)

    # 6. sensing within physics
    PG = _read(T, 'models', 'physical_groups')
    for g in groups:
        z = PG[(PG['group'].astype(str) == g) & (PG['epoch'] == 'post') & (PG['metric'] == 'n11.sensing_limit_ratio')] if PG is not None else []
        r = float(z['value'].iloc[0]) if len(z) else float('nan'); mg = _l10(r, 1.0)
        add('sensing_within_physics', 'sensing_limit', g, 'post', 'lesion', 'angular error / smallest possible', r, 'limit', 1.0, '1', mg, _status(mg),
            PEND.get('sensing_within_physics', '') if math.isnan(mg) else '', 'models/physical_groups', 'conditional on a perfect absorber of the tip radius and the declared cue')

    # 7. load within mechanics
    r7 = MC['rung7']; inp = 'models/filament_groups, primitives/steps_reference'
    cause = 'conditional on the rung-7 model (Brownian ratchet, Poisson filament number, equal load sharing)'
    f1 = C['kT_pN_nm'] / (C['delta_um'] * 1000) * math.log(r7['kon_per_min'] / r7['koff_per_min'])
    eps = sorted(SR['epoch'].unique())
    for g in groups:
        for ep in eps:
            r = FG[(FG['group'].astype(str) == g) & (FG['epoch'].astype(str) == ep)] if FG is not None else []
            if not len(r):
                for ck in ('stall', 'buckling'):
                    add('load_within_mechanics', ck, g, ep, 'soma', '', float('nan'), '', float('nan'), 'pN' if ck == 'stall' else 'um', float('nan'), 'not_computable',
                        'rung 7 not fitted', inp, cause)
                continue
            F = float(r['load_force'].iloc[0]); N = nbar[(g, ep)]
            mg = _l10(N * f1, F)
            add('load_within_mechanics', 'stall', g, ep, 'soma', 'load', F, 'stall force of N filaments', N * f1, 'pN', mg, _status(mg),
                'N = %.3g; one filament %.3g pN' % (N, f1), inp, cause)
            z = SR[(SR['group'] == g) & (SR['epoch'] == ep) & (SR['reference'] == 'soma')]
            if not len(z) or f_um is None:
                add('load_within_mechanics', 'buckling', g, ep, 'soma', 'protrusion length', float('nan'), 'buckling length', float('nan'), 'um', float('nan'), 'not_computable',
                    'no soma ranges' if f_um else 'length unit %s' % lu, inp, cause); continue
            Lm = core.qtl(np.sort(z.groupby('track_id')[['range0', 'range1']].max().max(axis=1).to_numpy(float)), 0.5) * f_um
            I = N if C['bundle_moment'] == 'weak' else 0.5 * N * N
            Lb = (math.pi / 2) * math.sqrt(C['kT_pN_nm'] * 1e-3 * C['persistence_length_um'] * I / F)
            mg = _l10(Lb, Lm)
            add('load_within_mechanics', 'buckling', g, ep, 'soma', 'protrusion length (median longest range)', Lm, 'buckling length', Lb, 'um', mg, _status(mg),
                'I(N) %s' % ('= N' if C['bundle_moment'] == 'weak' else '= N^2/2'), inp, cause)

    # 8. control matches response
    inp = 'models/sbi_predictive (rung 4)'; cause = 'conditional on the rung-4 model, its prior and the reference table'
    for g in groups:
        q = PP[(PP['rung'] == 4) & (PP['group'].astype(str) == g)] if PP is not None else []
        if not len(q):
            add('control_matches_response', 'response', g, 'post', 'lesion', 'observed', float('nan'), 'predictive median', float('nan'), '', float('nan'),
                'not_computable', 'rung 4 not fitted', inp, cause); continue
        want = RESPONSE + sorted(s for s in q['summary'] if s.startswith('m.app_t') and s.endswith('|post'))
        for s in want:
            r = q[q['summary'] == s]
            if not len(r):
                continue
            r = r.iloc[0]; lo, hi = float(r['predictive_low']), float(r['predictive_high']); half = (hi - lo) / 2
            mg = 1 - abs(float(r['observed']) - (lo + hi) / 2) / half if half > 0 else float('nan')
            add('control_matches_response', s.split('|')[0], g, 'post', 'lesion', 'observed', float(r['observed']), 'predictive median', float(r['predictive_median']), '',
                mg, _status(mg), '90%% predictive interval %.4g to %.4g' % (lo, hi), inp, cause)

    R = pd.DataFrame(rows, columns=COLS)
    if len(R):
        R['_o'] = R['invariant'].map(ORDER.index); R['_g'] = R['group'].map(lambda v: groups.index(v) if v in groups else len(groups))
        R = R.sort_values(['_o', 'check', '_g', 'epoch', 'reference'], kind='mergesort').drop(columns=['_o', '_g']).reset_index(drop=True)
    return R


def summary(R):
    """One line per invariant: how many checks hold, are violated, fall outside validity or cannot be computed, and the worst margin."""
    out = []
    for inv in ORDER:
        z = R[R['invariant'] == inv]
        m = z.loc[z['status'].isin(['holds', 'violated']), 'margin']
        out.append(dict(invariant=inv, levels=LEVELS[inv], checks=int(len(z)), holds=int((z['status'] == 'holds').sum()), violated=int((z['status'] == 'violated').sum()),
                        outside_validity=int((z['status'] == 'outside_validity').sum()), not_computable=int((z['status'] == 'not_computable').sum()),
                        worst_margin=float(m.min()) if len(m) else float('nan')))
    return pd.DataFrame(out)
