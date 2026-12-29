"""Noise floor and recoverability of every value, through the instrument twin (outputs: noise_floor, recoverable).

Two families of replicates are run through the twin with the marking error of the data set (declared, or estimated from the
most static reference) and its coordinate lattice, keeping the frames and the missing marks of the data:
  floor:   every tracked point held at its mean position, then observed through the twin. The metric on these tracks is the
           value that marking error alone produces with this track's length, gaps and geometry; its mean is the noise floor.
  renoise: the data themselves observed through the twin once more. The spread of the metric over these replicates is the
           sensitivity of the value to one more dose of the same error, and the distance of their mean from the value is its drift.
A value is recoverable when it is immune to the error (no change in either family), or when it stands clear of its floor
(|value - floor mean| > 2 floor SD), is stable (renoise SD <= tau times the SD of the metric between tracks, units or
subjects of the same epoch and reference) and does not drift (|renoise mean - value| <= tau times the same SD): a value that one more dose
of error moves to one side was probably moved to that side by the dose it already holds. A value that its definition builds on the length
of the steps (BUILT_ON_PATH: straightness and other ratios) needs in addition the path length of the same track and epoch to be recoverable:
where the first dose has already lengthened the path, one more changes the ratio little. Otherwise it is not; with fewer than two defined replicates, or when the marking error itself is not known, it is unknown.
This is a self-consistent reading of the twin at the design of the data set; recovery against a known truth over designs
(level N14) needs the simulators of the model ladder.
"""
import math

import numpy as np
import pandas as pd

from . import core, space, twin

R_REPLICATES = 20       # replicates of each family
TAU = 0.25              # stability and drift: renoise SD, and distance of the renoise mean from the value, at most this share of the between-unit SD
Z_FLOOR = 2.0           # distinguishability: distance from the floor in floor SDs
PATH = 'n2.path_length'
BUILT_ON_PATH = ('n2.straightness', 'n2.tortuosity', 'n2.sinuosity', 'n5.persistence_length', 'n6.chemotactic_index', 'n6.forward_migration_index', 'n12.response_gain',
                 'n15.maximum_excursion', 'n15.hull_perimeter_ratio', 'n15.hull_area_ratio', 'n15.hull_volume_ratio', 'n17.bundle_persistence_length', 'n18.search_efficiency', 'n20.persistence_number')
BOTH_EPOCHS = ('n12.response_gain',)      # compares two epochs: the path of the track in every epoch
KEYS = {'track_metrics_long': 'track_id', 'unit_metrics_long': 'unit_id', 'field_metrics_long': 'subject_id'}


def quantum(par):
    """The twin's lattice: one number, or one per subject when the recordings have different lattices."""
    return par.get('quantum_by_subject', par['quantum'])


def parameters(ds, metrology, seed=core.RNG_SEED):
    sigma, source = twin.marking_error(ds, metrology)
    lat = core.recording_lattices(metrology); q = max(lat.values(), default=0.0); several = dict(quantum_by_subject=lat) if len(set(lat.values())) > 1 else {}
    dt = float(ds['acq']['frame_interval'])
    par = dict(sigma=sigma, sigma_source=source, quantum=q, **several, seed=seed, replicates=R_REPLICATES, tau=TAU, z_floor=Z_FLOOR,
               speed_noise_floor=sigma * math.sqrt(math.pi) / dt, min_detectable_displacement=2 * sigma * math.sqrt(-math.log(0.05)))
    if space.n_dim(ds) == 3:
        sz, zsource = twin.marking_error_z(ds, metrology, sigma); m = metrology[metrology['quantity'] == 'n0.recording_lattice.z']; lz = dict(zip(m['reference'].astype(str), m['value'].astype(float))); r2 = math.sqrt(2)
        par.update(sigma_z=sz, sigma_z_source=zsource, quantum_z=max(lz.values(), default=0.0), **(dict(quantum_z_by_subject=lz) if len(set(lz.values())) > 1 else {}),
                   speed_noise_floor=space.mean_rest_step(r2 * sigma, r2 * sz) / dt, min_detectable_displacement=space.rest_quantile(r2 * sigma, r2 * sz, 0.05))
    return par


def per_axis(par):
    """The marking error per axis at which the reference studies are read: in space the root mean square of the errors along x, y and z,
    because those studies give the three axes the same error."""
    return math.sqrt((2 * par['sigma'] ** 2 + par['sigma_z'] ** 2) / 3) if 'sigma_z' in par else par['sigma']


def dose(par):
    """The parameters of the twin that make one more dose of the error of the data set."""
    d = dict(sigma=par['sigma'], quantum=quantum(par), seed=par['seed'])
    if 'sigma_z' in par:
        d.update(sigma_z=par['sigma_z'], quantum_z=par.get('quantum_z_by_subject', par['quantum_z']))
    return d


def _collect(res, store, fam):
    for tab, key in KEYS.items():
        T = res[tab]
        if not len(T):
            continue
        for k_, e, r, m, v in zip(T[key], T['epoch'], T['reference'], T['metric'], T['value']):
            store.setdefault((tab, str(k_), e, r, m), {'floor': [], 'renoise': []})[fam].append(v)


def quality(ds, res, par):
    """One row per value of the three metric tables: floor mean and SD, renoise mean and SD, between-unit SD, the flags."""
    store = {}; known = par['sigma_source'] != twin.NOT_KNOWN
    frozen = twin.freeze(ds)
    for i in range(par['replicates']):
        base = dose(par)
        _collect(core.compute(twin.observe(frozen, dict(base, replicate=i)), summaries=False), store, 'floor')
        _collect(core.compute(twin.observe(ds, dict(base, replicate=par['replicates'] + i)), summaries=False), store, 'renoise')
    rows = []
    for tab, key in KEYS.items():
        T = res[tab]
        if not len(T):
            continue
        spread = T.groupby(['epoch', 'reference', 'metric'])['value'].std(ddof=1).to_dict()
        for k_, e, r, m, v in zip(T[key], T['epoch'], T['reference'], T['metric'], T['value']):
            st = store.get((tab, str(k_), e, r, m), {'floor': [], 'renoise': []})
            f = np.array([x for x in st['floor'] if np.isfinite(x)]); n_ = np.array([x for x in st['renoise'] if np.isfinite(x)])
            fm = float(f.mean()) if len(f) else np.nan; fs = float(f.std(ddof=1)) if len(f) > 1 else np.nan
            rm = float(n_.mean()) if len(n_) else np.nan; rs = float(n_.std(ddof=1)) if len(n_) > 1 else np.nan
            sp = spread.get((e, r, m), np.nan); tol = 1e-9 * max(1.0, abs(v)) if np.isfinite(v) else 0
            if not known or not np.isfinite(v) or len(f) < 2 or len(n_) < 2:
                dis = stab = still = None; rec = 'unknown'
            elif rs <= tol and abs(rm - v) <= tol:
                dis = stab = still = True; rec = 'yes'                       # immune to marking error
            else:
                dis = bool(abs(v - fm) > (Z_FLOOR * fs if fs > tol else 0) + tol)     # a tie is not decided by rounding: tol on every limit
                stab = bool(rs <= TAU * sp + tol) if np.isfinite(sp) and sp > 0 else None
                still = bool(abs(rm - v) <= TAU * sp + tol) if stab is not None else None
                rec = 'unknown' if stab is None else ('yes' if dis and stab and still else 'no')
            rows.append(dict(table=tab, entity=str(k_), epoch=e, reference=r, metric=m, value=v, floor_mean=fm, floor_sd=fs, n_floor=len(f),
                             renoise_mean=rm, renoise_sd=rs, n_renoise=len(n_), between_sd=sp, distinguishable=dis, stable=stab, undrifted=still, recoverable=rec))
    return on_path(pd.DataFrame(rows))


def on_path(Q):
    """Column path_recoverable, for the metrics built on the length of the steps: whether the path length of the same track and epoch is recoverable.
    Such a value is recoverable only when it is."""
    if not len(Q):
        return Q
    P = Q[Q['metric'] == PATH]; one = dict(zip(zip(P['entity'], P['epoch']), P['recoverable'])); every = P.groupby('entity')['recoverable'].agg(set).to_dict(); via, rec = [], []
    for k_, e, m, r in zip(Q['entity'], Q['epoch'], Q['metric'], Q['recoverable']):
        if m not in BUILT_ON_PATH:
            via.append(None); rec.append(r); continue
        s = every.get(k_, set()) if m in BOTH_EPOCHS else {one.get((k_, e), 'unknown')}
        p = False if 'no' in s else True if s == {'yes'} else None
        via.append(p); rec.append(r if r != 'yes' or p else 'unknown' if p is None else 'no')
    Q.insert(Q.columns.get_loc('recoverable'), 'path_recoverable', via); Q['recoverable'] = rec
    return Q


def attach(res, Qn):
    """Write noise_floor and recoverable into the three metric tables (the unit and field tables gain the two columns)."""
    for tab, key in KEYS.items():
        T = res[tab]
        if not len(T):
            continue
        q = Qn[Qn['table'] == tab].set_index(['entity', 'epoch', 'reference', 'metric'])
        idx = list(zip(T[key].astype(str), T['epoch'], T['reference'], T['metric']))
        T['noise_floor'] = [q['floor_mean'].get(i, np.nan) for i in idx]
        T['recoverable'] = [q['recoverable'].get(i, 'unknown') for i in idx]
    return res


def by_metric(Qn, units):
    """Share of recoverable values per metric, reference and epoch."""
    g = Qn.groupby(['table', 'metric', 'reference', 'epoch'])
    out = g.agg(n_values=('recoverable', 'size'), n_yes=('recoverable', lambda s: int((s == 'yes').sum())), n_no=('recoverable', lambda s: int((s == 'no').sum())),
                n_unknown=('recoverable', lambda s: int((s == 'unknown').sum())), floor_median=('floor_mean', 'median'), renoise_sd_median=('renoise_sd', 'median')).reset_index()
    out['share_yes'] = out['n_yes'] / out['n_values']
    out['unit_of_inference'] = out['table'].map(units)
    return out
