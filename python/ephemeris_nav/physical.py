"""Bridge cards: what the motion implies for filaments, energy, forces and sensing, under stated physical constants.

Constants come from spec/physics.yaml, overridden by acquisition.physics. Ports: r/ephemerisnav/R/physical.R and julia/EphemerisNav/src/physical.jl,
which read spec/physics.json (the same content); conformance compares the tables.
physical_tracks   one value per track, epoch and reference.
physical_groups   their means over the tracks of a group and epoch with 90% bootstrap intervals; the quantities of a group (information per
                  ATP, sensing limit); and the quantities fixed by the constants alone (group "constants").
Every value is conditional on a model: causal_use says which. v is the mean outward velocity to the soma (n4.growth_velocity).
"""
import math
import os

import numpy as np
import pandas as pd
import scipy.special as _sp
import yaml

from . import core, space

from .paths import ROOT as HERE

NAN = float('nan')
TO_UM = {'um': 1.0, '\u00b5m': 1.0, 'micrometre': 1.0, 'micrometer': 1.0, 'nm': 1e-3, 'mm': 1e3}
TO_MIN = {'min': 1.0, 's': 1 / 60, 'h': 60.0}
AVOGADRO = 602.214                                                  # molecules per um3 at 1 uM
SECTORS = 8
RATCHET, ENERGY, DRAG = 'conditional on filaments that push by adding subunits', 'conditional on one ATP per subunit added and the stated number of filaments', 'conditional on a sphere of the tip radius in the stated fluid'


def resolve(acq, spec_dir=None):
    P = yaml.safe_load(open(os.path.join(spec_dir or os.path.join(HERE, 'spec'), 'physics.yaml'), encoding='utf-8'))
    c = {k: v['value'] for k, v in P['constants'].items()}; over = acq.get('physics') or {}
    c.update({k: v for k, v in over.items() if k in c})
    return c, P, sorted(k for k in over if k in c)


def advance_quantum(f, l):
    """Variance over mean of the outward steps that belong to runs of three or more outward steps in succession (ten steps or more)."""
    x = []; i = 0
    while i < len(f):
        j = i
        while j + 1 < len(f) and f[j + 1] == f[j] + 1:
            j += 1
        if j - i >= 2:
            x += list(l[i:j + 1])
        i = j + 1
    x = np.array(x, float)
    return (float(x.var() / x.mean()) if len(x) >= 10 else NAN), len(x)


def sensing_cos(c):
    """<cos> of the direction a perfect absorber of radius a would read in time T (Endres and Wingreen 2008, equations 6 and 21 to 23)."""
    y = 3 * math.pi * c['cue_diffusion_um2_min'] * c['tip_radius_um'] ** 3 * c['sensing_time_min'] * c['cue_uM'] * AVOGADRO * c['cue_gradient_per_um'] ** 2
    return math.sqrt(math.pi * y / 2) * float(_sp.ive(0, y) + _sp.ive(1, y))


def sensing_cos3(c):
    """The same mean cosine for a direction read in space: a gradient estimate with the noise of sensing_cos on each of three axes."""
    y = 3 * math.pi * c['cue_diffusion_um2_min'] * c['tip_radius_um'] ** 3 * c['sensing_time_min'] * c['cue_uM'] * AVOGADRO * c['cue_gradient_per_um'] ** 2; r = math.sqrt(4 * y)
    return (1 - 1 / (r * r)) * math.erf(r / math.sqrt(2)) + math.sqrt(2 / math.pi) * math.exp(-r * r / 2) / r if r > 1e-2 else 2 * math.sqrt(2) * r / (3 * math.sqrt(math.pi))


def run(ds, res, spec_dir=None):
    A = ds['acq']; d3 = space.n_dim(ds) == 3; fl, ft = TO_UM.get(str(A['length_unit'])), TO_MIN.get(str(A['time_unit'])); S, R, M = res['steps'], res['steps_reference'], res['track_metrics_long']
    if fl is None or ft is None or not len(S):
        return {}
    c, _, over = resolve(A, spec_dir); dt = float(A['frame_interval']) * ft; kind = A.get('data_kind', 'empirical'); kind = 'hybrid' if kind == 'empirical' else kind
    gcol = [x for x in ds['subjects'].columns if x not in ('dataset_id', 'subject_id')][0]; sg = dict(zip(ds['subjects']['subject_id'], ds['subjects'][gcol].astype(str)))
    val = {(t, e, r or '', m): v for t, e, r, m, v in zip(M['track_id'], M['epoch'], M['reference'], M['metric'], M['value']) if not math.isnan(v)}
    who = M.drop_duplicates(['track_id', 'epoch'])[['track_id', 'epoch', 'subject_id', 'unit_id']]
    kd = c['kT_pN_nm'] / (c['delta_um'] * 1000); v0 = c['delta_um'] * (c['kon_per_uM_min'] * c['free_actin_uM'] - c['koff_per_min']); N = c['filaments_per_tip']; a = c['tip_radius_um']
    gam = 6 * math.pi * c['viscosity_mPa_s'] * 1e-3 * a / 60                                     # pN min / um
    area = math.pi * a * a; rows, G = [], []

    def add(q, ref, metric, v, unit, cause):
        rows.append(dict(track_id=q.track_id, epoch=q.epoch, reference=ref, metric=metric, value=float(v), unit=unit, group=sg[q.subject_id], subject_id=q.subject_id, unit_id=q.unit_id, data_kind=kind, causal_use=cause))
    rr = {k: g.sort_values('frame0', kind='stable') for k, g in R.groupby(['track_id', 'epoch', 'reference'])} if len(R) else {}; refs = sorted(R['reference'].unique()) if len(R) else []
    st = {k: g for k, g in S.groupby(['track_id', 'epoch'])}
    for q in who.sort_values(['track_id', 'epoch']).itertuples():
        if q.subject_id not in sg:
            continue
        g = lambda m, r='': val.get((q.track_id, q.epoch, r, m), NAN)
        sp = g('n3.mean_speed') * fl / ft; path = g('n2.path_length') * fl; z = st.get((q.track_id, q.epoch)); dur = len(z) * dt if z is not None else 0.0
        cost = N * path / (c['delta_um'] * dur) if dur > 0 else NAN
        add(q, '', 'n8.surveillance_energy_cost', cost, 'ATP/min', ENERGY)
        add(q, '', 'n18.coverage_per_energy', (g('n2.explored_volume_rate') * fl if d3 else g('n2.explored_area_rate')) * fl * fl / ft / cost if cost > 0 else NAN, 'um^3/ATP' if d3 else 'um^2/ATP', ENERGY)
        add(q, '', 'n17.drag_force', gam * sp, 'pN', DRAG); add(q, '', 'n17.reynolds_number', c['density_kg_m3'] * sp * 1e-6 / 60 * a * 1e-6 / (c['viscosity_mPa_s'] * 1e-3), '1', DRAG)
        add(q, '', 'n8.pause_gtpase_ratio', g('n3.pause_durations.mean') * ft / c['gtpase_cycle_min'], '1', 'conditional on pauses timed by a GTPase cycle')
        for r in refs:
            z = rr.get((q.track_id, q.epoch, r)); w = gam * float((z['range_rate'] ** 2).sum()) * (fl / ft) ** 2 * dt / (c['kT_pN_nm'] * 1e-3) if z is not None else NAN
            add(q, r, 'n7.work_toward_target', w, 'k_B T', DRAG); add(q, r, 'n7.power_toward_target', w / (len(z) * dt) if z is not None else NAN, 'k_B T/min', DRAG)
        z = rr.get((q.track_id, q.epoch, 'soma'))
        if z is None:
            continue
        v, s = g('n4.growth_velocity', 'soma') * fl / ft, g('n4.shrink_velocity', 'soma') * fl / ft; C = (v / c['delta_um'] + c['koff_per_min']) / c['kon_per_uM_min']; L = float(z['range0'].mean()) * fl
        add(q, 'soma', 'n8.subunit_addition_rate', v / c['delta_um'], '1/min', RATCHET); add(q, 'soma', 'n8.depolymerization_rate', s / c['delta_um'], '1/min', 'upper bound: retraction by subunit loss alone')
        add(q, 'soma', 'n8.implied_monomer_concentration', C if C <= c['linear_limit_uM'] else NAN, 'uM', RATCHET)
        add(q, 'soma', 'n8.ratchet_load', kd * math.log(v0 / v) if 0 < v < v0 else NAN, 'pN', RATCHET + ' and on the free actin assumed')
        add(q, 'soma', 'n8.rate_limiting_polymer.actin', v / v0, '1', RATCHET + ' and on the free actin assumed'); add(q, 'soma', 'n8.rate_limiting_polymer.microtubule', v / c['microtubule_um_min'], '1', 'conditional on growth by microtubules')
        add(q, 'soma', 'n8.catastrophe_capping_ratio', g('n4.catastrophe_frequency', 'soma') / ft / (c['kcap_per_uM_min'] * c['capping_protein_uM']), '1', 'conditional on retraction started by capping')
        o = z[z['radial_class'] == 'outward']; add(q, 'soma', 'n8.advance_quantum', advance_quantum(o['frame0'].to_numpy(), (o['range1'] - o['range0']).to_numpy() * fl)[0], 'um', 'conditional on a one-way stepper; marking error raises it')
        add(q, 'soma', 'n20.damkohler_number', c['kon_per_uM_min'] * N * L / (AVOGADRO * area * c['actin_diffusion_um2_min']), '1', 'conditional on monomer supplied by diffusion along a process of the tip radius')
    T = pd.DataFrame(rows)

    def grp(g, ep, ref, metric, v, ci, unit, n, of, cause):
        G.append(dict(group=g, epoch=ep, reference=ref, metric=metric, value=float(v), ci90_low=float(ci[0]), ci90_high=float(ci[1]), unit=unit, n=int(n), n_of=of, data_kind=kind, causal_use=cause))
    none = (NAN, NAN)
    for (g, ep, ref, m), z in T.groupby(['group', 'epoch', 'reference', 'metric'], sort=True):
        v = np.sort(z['value'].dropna().to_numpy()); grp(g, ep, ref, m, v.mean() if len(v) else NAN, core.boot_ci(v), z['unit'].iloc[0], len(v), 'tracks', z['causal_use'].iloc[0])
    if len(R):
        h = R.merge(S[['track_id', 'epoch', 'frame0', 'heading', 'planar_speed'] + ['elevation'] * d3], on=['track_id', 'epoch', 'frame0']); sub = dict(zip(who['track_id'], who['subject_id'])); h = h[h['track_id'].map(lambda t: sub.get(t) in sg)]; h['group'] = h['track_id'].map(lambda t: sg[sub[t]])
        sec = lambda x: ((np.mod(x + math.pi, 2 * math.pi) + 1e-9) / (2 * math.pi / SECTORS)).astype(int) % SECTORS
        for (g, ep, ref), z in h.groupby(['group', 'epoch', 'reference'], sort=True):
            z = z[(z['planar_speed'] > 0) & z['bearing'].notna()]; n = len(z); b = NAN
            cost = T[(T['group'] == g) & (T['epoch'] == ep) & (T['metric'] == 'n8.surveillance_energy_cost')]['value'].mean()
            if n >= 2 * SECTORS ** 2 and cost > 0:
                x = z['heading'].to_numpy(float); y = np.mod(x + z['bearing'].to_numpy(float) + math.pi, 2 * math.pi) - math.pi; u, w = (space.octant(x, z['elevation']), space.octant(z['target_azimuth'], z['target_elevation'])) if d3 else (sec(x), sec(y)); q = np.bincount(u * SECTORS + w, minlength=SECTORS ** 2).reshape(SECTORS, SECTORS).astype(float)

                def H(k):
                    k = k[k > 0]; p = k / n
                    return -float((p * np.log(p)).sum()) + (len(k) - 1) / (2 * n)
                b = (H(q.sum(axis=1)) + H(q.sum(axis=0)) - H(q.ravel())) / math.log(2) / dt / cost
            grp(g, ep, ref, 'n11.bits_per_atp', b, none, 'bits/ATP', n, 'steps', ENERGY)
            if ref == 'lesion':
                r = NAN
                if n and all(c[k] is not None for k in ('cue_uM', 'cue_diffusion_um2_min', 'cue_gradient_per_um', 'sensing_time_min')):
                    ob, best = float(np.cos(z['bearing']).mean()), sensing_cos3(c) if d3 else sensing_cos(c); r = 0.0 if ob >= 1 - 1e-12 else (math.sqrt(math.log(ob) / math.log(best)) if ob > 0 and 0 < best < 1 else NAN)
                grp(g, ep, ref, 'n11.sensing_limit_ratio', r, none, '1', n, 'steps', 'conditional on a perfect absorber of the tip radius and the declared cue')
    f1 = kd * math.log(c['free_actin_uM'] / c['critical_uM'])
    for m, v, u, k in (('n8.atp_per_length', N / c['delta_um'], 'ATP/um', ENERGY), ('n8.min_filament_number', c['tube_force_pN'] / (c['load_sharing'] * f1), 'count', 'filaments that hold the membrane tube force; ' + RATCHET),
                       ('n17.membrane_tension_load', 2 * math.pi * math.sqrt(2 * c['bending_pN_um'] * c['tension_pN_um']), 'pN', 'conditional on a membrane tube of the stated rigidity and tension')):
        grp('constants', 'all', '', m, v, none, u, 1, 'constants', k)
    out = pd.DataFrame(G); out['overridden'] = ', '.join(over)
    return dict(tracks=T, groups=out)
