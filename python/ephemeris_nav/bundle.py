"""Write the bundle of a run: tables, dictionary, workbooks, reports, manifest (spec/outputs.yaml)."""
import datetime
import glob
import hashlib
import json
import math
import os
import re
import shutil

import numpy as np
import pandas as pd
import yaml

from . import __version__, ingest, TRACK_METRICS, UNIT_METRICS, FIELD_METRICS, CURVES, DISTRIBUTIONS, core, declared, ensemble, filaments, fits, invariants, landscape, sbi, mechanics, noise, physical, pool, signalling, systems, tissue, twin

from . import space
from .paths import REFERENCE, ROOT, reference as reference_tables
SPEC = os.path.join(ROOT, 'spec')
RECOVERY = os.path.join(REFERENCE, 'recovery', 'recovery_curves.csv')   # rung-1 recovery curves of the software (python -m ephemeris_nav recovery)

LEVEL_NAMES = {}


def _in_space(cards, spec_dir):
    """The cards as they are defined for positions with z (spec/three_dimensions.yaml)."""
    Z = yaml.safe_load(open(os.path.join(spec_dir, 'three_dimensions.yaml'), encoding='utf-8'))
    for part in ('definition', 'space_only'):
        for k, d in Z[part].items():
            d = d if isinstance(d, dict) else {'is': d}; cards[k] = dict(cards[k], formula=d['is'], **({'unit': d['unit']} if 'unit' in d else {}))
    for k, d in Z['not_defined'].items():
        cards[k] = dict(cards[k], formula='not defined in space: %s' % (d['is'] if isinstance(d, dict) else d))


def _spec(spec_dir):
    m = yaml.safe_load(open(os.path.join(spec_dir, 'metrics.yaml'), encoding='utf-8'))
    cards = {}
    for lv in m['levels']:
        LEVEL_NAMES[lv['id']] = lv['name']
        for c in lv['metrics']:
            cards['%s.%s' % (lv['id'].lower(), c['id'])] = dict(level=lv['id'], level_name=lv['name'], family=lv['family'], name=c['name'], formula=c['formula'],
                                                               unit=c['unit'], origin=c.get('origin', lv['origin']), refs=c.get('refs', lv['refs']))
    theme = yaml.safe_load(open(os.path.join(spec_dir, 'theme.yaml'), encoding='utf-8'))

    class Cards(dict):
        """A metric id may carry a suffix after its card (n3.run_durations.mean): it resolves to the card."""
        def __missing__(self, key):
            base = '.'.join(key.split('.')[:2])
            if base in self:
                c = dict(dict.__getitem__(self, base)); c['name'] = '%s (%s)' % (c['name'], key.split('.', 2)[2].replace('_', ' '))
                return c
            raise KeyError(key)
    return m, Cards(cards), theme


def _save(df, path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df.to_csv(path + '.csv', index=False, float_format='%.12g', lineterminator='\n')
    df.to_parquet(path + '.parquet', index=False)


def _sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


SHEET_ROWS = 1000000


def _workbook(path, sheets, theme, title, notes):
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
    wb = Workbook(); ws = wb.active; ws.title = 'About'
    t = theme['workbook']
    navy = PatternFill('solid', fgColor=t['header_fill'].lstrip('#')); band = PatternFill('solid', fgColor=t['band_fill'].lstrip('#'))
    ws['A1'] = title; ws['A1'].font = Font(name='Arial', size=16, bold=True, color=t['header_fill'].lstrip('#'))
    ws['A2'] = 'NAVIGATOR-Ephemeris bundle workbook'; ws['A2'].font = Font(name='Arial', size=10, color=t['accent'].lstrip('#'))
    for i, line in enumerate(notes, start=4):
        ws.cell(row=i, column=1, value=line).font = Font(name='Arial', size=10)
    ws.column_dimensions['A'].width = 110
    ws.sheet_view.showGridLines = False
    for name, df in sheets.items():
        if len(df) > SHEET_ROWS:                     # Excel holds 1,048,576 rows in a sheet
            ws.cell(row=ws.max_row + 1, column=1, value='%s: the first %d of %d rows; the table in tables/ holds all of them' % (name, SHEET_ROWS, len(df)))
            df = df.head(SHEET_ROWS)
        s = wb.create_sheet(name[:31])
        s.sheet_view.showGridLines = False
        for j, col in enumerate(df.columns, start=1):
            c = s.cell(row=1, column=j, value=col)
            c.fill = navy; c.font = Font(name='Arial', size=9, bold=True, color=t['header_font'].lstrip('#'))
            c.alignment = Alignment(vertical='center', wrap_text=True)
        thin = Side(style='hair', color='CFCFCF')
        for i, row in enumerate(df.itertuples(index=False), start=2):
            for j, v in enumerate(row, start=1):
                if isinstance(v, float) and math.isnan(v):
                    v = None
                c = s.cell(row=i, column=j, value=v)
                c.font = Font(name='Arial', size=9)
                c.border = Border(bottom=thin)
                if isinstance(v, float):
                    c.number_format = '0.000'
                if i % 2 == 0:
                    c.fill = band
        s.freeze_panes = 'A2'
        s.row_dimensions[1].height = 26
        for j, col in enumerate(df.columns, start=1):
            w = max([len(str(col))] + [len(str(x)) for x in df[col].head(200)])
            s.column_dimensions[get_column_letter(j)].width = min(60, max(9, w + 2))
        if len(df):
            s.auto_filter.ref = s.dimensions
    wb.save(path)


def check_destination(out, dataset=None):
    """A bundle replaces an earlier bundle or fills an empty directory; anything else stops, because what a directory holds is not ours to delete."""
    if not os.path.lexists(out):
        return
    if not os.path.isdir(out):
        raise SystemExit('%s exists and is not a directory: give another --out' % out)
    if dataset is not None:
        o, d = os.path.realpath(out), os.path.realpath(dataset)
        if os.path.normcase(os.path.commonpath([o, d]) if os.path.splitdrive(o)[0] == os.path.splitdrive(d)[0] else '') == os.path.normcase(o):
            raise SystemExit('%s holds the data set itself: give another --out' % out)
    known = {'README.md', 'manifest.json', 'dictionary.csv', 'tables', 'workbooks', 'figures', 'reports', '.run.json', '.DS_Store'}
    here = set(os.listdir(out)); marked = os.path.isfile(os.path.join(out, 'tables', 'ingest', 'ingestion_report.json')) or os.path.isfile(os.path.join(out, 'manifest.json'))
    if here - {'.DS_Store'} and (not marked or here - known):
        raise SystemExit('%s exists and holds what is not a bundle (%s): nothing was deleted; give another --out' % (out, ', '.join(sorted(here if not marked else here - known)[:4])))


def build(dataset, out, spec_dir=None, profile='descriptive', with_twin=True, say=None):
    """Validate a data set, compute every table and write the bundle without its figures: tables, dictionary, workbooks, Markdown reports.
    dataset and out are directories; spec_dir is the directory spec/, by default the one of the software; say is called with a line of text as each part begins. Call finalize after the figures, or at once when there are none.
    An earlier bundle at out is replaced; a directory that holds anything else stops the run."""
    check_destination(out, dataset); spec_dir = spec_dir or SPEC; say = say or (lambda text: None); say('reading and checking %s' % dataset)
    m, cards, theme = _spec(spec_dir)
    V = ingest.validate(dataset)          # the input contract first: an error stops the run, with its rule and rows
    if V['status'] != 'pass':
        raise SystemExit('the input does not meet the contract (spec/data_contract.yaml):\n' + ingest.summary(V))
    ds = core.read_dataset(dataset); d3 = space.n_dim(ds) == 3; REF = reference_tables(d3); REC = os.path.join(REF, 'recovery', 'recovery_curves.csv')
    if d3:
        _in_space(cards, spec_dir)
    say('computing the metrics of %d tracks, %d marks' % ((ds['tracks']['role'] == 'tip').sum(), len(ds['obs'])))
    res = core.compute(ds)
    UNITS = {'track_metrics_long': 'track', 'unit_metrics_long': 'unit', 'field_metrics_long': 'subject'}
    if with_twin:        # noise floor and recoverability of every value through the instrument twin
        say('noise floor: recording the data again %d times' % (2 * noise.R_REPLICATES)); tpar = noise.parameters(ds, res['metrology']); Qn = noise.quality(ds, res, tpar); noise.attach(res, Qn); Qb = noise.by_metric(Qn, UNITS)
    else:
        tpar = Qn = Qb = None
    say('readings through models, workbooks and reports'); level = theme['intervals']['level']; n_boot = core.BOOT_B; seed = core.RNG_SEED
    if os.path.exists(out):
        shutil.rmtree(out)
    T = os.path.join(out, 'tables')
    os.makedirs(os.path.join(T, 'ingest'), exist_ok=True)
    for f in ('observations.csv', 'tracks.csv', 'subjects.csv', 'events.csv', 'acquisition.json'):
        if os.path.exists(os.path.join(dataset, f)):
            shutil.copy(os.path.join(dataset, f), os.path.join(T, 'ingest', f))
    obs = ds['obs']
    tips = obs[obs['role'] == 'tip']
    span = tips.groupby('track_id')['frame'].agg(['min', 'max', 'size'])
    report = dict(observations=int(len(obs)), tracks=int(ds['tracks'].shape[0]), tips=int((ds['tracks']['role'] == 'tip').sum()),
                  references=int(ds['tracks']['role'].str.startswith('reference:').sum()), subjects=int(ds['subjects'].shape[0]),
                  units=int(tips['unit_id'].nunique()), frames=[int(obs['frame'].min()), int(obs['frame'].max())], duplicate_keys=0,
                  tips_with_gaps=int(((span['max'] - span['min'] + 1) != span['size']).sum()), missing_frames_inside_tracks=int(((span['max'] - span['min'] + 1) - span['size']).sum()),
                  events=int(len(ds['events'])))
    json.dump(report, open(os.path.join(T, 'ingest', 'ingestion_report.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    json.dump(V, open(os.path.join(T, 'ingest', 'validation_report.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    met = res['metrology']; _save(met, os.path.join(T, 'ingest', 'metrology'))
    _save(res['steps'], os.path.join(T, 'primitives', 'steps'))
    _save(res['steps_reference'], os.path.join(T, 'primitives', 'steps_reference'))
    M = res['track_metrics_long']
    _save(M, os.path.join(T, 'metrics', 'track_metrics_long'))
    Mw = M.assign(col=np.where(M['reference'] != '', M['metric'] + '@' + M['reference'], M['metric'])).pivot_table(
        index=['dataset_id', 'subject_id', 'unit_id', 'track_id', 'epoch'], columns='col', values='value', aggfunc='first').reset_index()
    Mw.columns.name = None
    _save(Mw, os.path.join(T, 'metrics', 'track_metrics_wide'))
    S = res['summaries']; C = res['contrasts']     # computed by the engine, identical in the three languages
    LS = landscape.run(ds, res)                    # level N7 and the response radius (also in R and Julia)
    M7 = pd.DataFrame()
    if LS:
        for k_, f_ in (('fields', 'landscape_fields'), ('potential', 'landscape_potential'), ('tether', 'landscape_tracks'), ('response_radius', 'response_radius')):
            if len(LS[k_]):
                _save(LS[k_], os.path.join(T, 'models', f_))
        if len(LS['tether']):
            St, Ctt = core.infer([(LS['tether'], 'track')], ds['subjects'], ds['acq'].get('contrasts'))
            S = pd.concat([S, St], ignore_index=True); C = pd.concat([C, Ctt], ignore_index=True) if len(Ctt) else C
            M7 = LS['tether']
    MX = mechanics.run(ds, res)                    # rung 3: speed-length law per track, evidence for the three variants
    M17 = pd.DataFrame()
    if MX:
        _save(MX['speed_length'], os.path.join(T, 'models', 'speed_length_tracks'))
        if len(MX['evidence']):
            _save(MX['evidence'], os.path.join(T, 'models', 'rung3_evidence'))
        Ss, Cs = core.infer([(MX['speed_length'], 'track')], ds['subjects'], ds['acq'].get('contrasts'))
        S = pd.concat([S, Ss], ignore_index=True); C = pd.concat([C, Cs], ignore_index=True) if len(Cs) else C; M17 = MX['speed_length']
    TS = tissue.run(ds, res)                       # rung 6: overlap of territories between the cells of a subject
    if TS:
        _save(TS['cells'], os.path.join(T, 'models', 'tissue_cells')); _save(TS['subjects'], os.path.join(T, 'models', 'tissue_subjects')); _save(TS['groups'], os.path.join(T, 'models', 'tissue_groups'))
    PL = pool.run(ds, res)                         # rung 5: competition of the tips of a cell for a shared pool
    if PL:
        _save(PL['cells'], os.path.join(T, 'models', 'pool_cells')); _save(PL['groups'], os.path.join(T, 'models', 'pool_groups'))
    EN = ensemble.run(ds, res)                     # cards of a group of tracks
    for k_, f_ in (('metrics', 'ensemble_metrics'), ('maps', 'ensemble_maps'), ('fingerprints', 'fingerprints')):
        if EN and len(EN[k_]):
            _save(EN[k_], os.path.join(T, 'models', f_))
    PH = physical.run(ds, res, spec_dir)           # bridge cards: filaments, energy, forces, sensing
    for k_ in ('tracks', 'groups'):
        if PH and len(PH[k_]):
            _save(PH[k_], os.path.join(T, 'models', 'physical_' + k_))
    DE = declared.run(ds, res)                     # cards that need a declared target; equivalence follows the contrasts below
    for k_ in ('tracks', 'units', 'groups'):
        if len(DE[k_]):
            _save(DE[k_], os.path.join(T, 'models', 'declared_' + k_))
    for mod_, pre_ in ((fits, 'fit_'), (systems, 'system_')):          # models fitted to the tracks; control, search and coverage
        for k_, t_ in mod_.run(ds, res).items():
            if len(t_):
                _save(t_, os.path.join(T, 'models', pre_ + k_))
    for f_ in ('spectrum', 'indices', 'fingerprint'):                  # what the summaries say about each model (software reference)
        p_ = os.path.join(REF, 'sensitivity', f_ + '.csv')
        if os.path.exists(p_):
            _save(pd.read_csv(p_), os.path.join(T, 'quality', 'sensitivity_' + f_))
    SG = signalling.run(ds, res)                   # rung 4: onset, cue diffusivity, adaptation
    M12 = pd.DataFrame()
    if SG:
        _save(SG['tracks'], os.path.join(T, 'models', 'signalling_tracks')); _save(SG['groups'], os.path.join(T, 'models', 'signalling_groups'))
        Sg, Cg = core.infer([(SG['long'], 'track')], ds['subjects'], ds['acq'].get('contrasts'))
        S = pd.concat([S, Sg], ignore_index=True); C = pd.concat([C, Cg], ignore_index=True) if len(Cg) else C; M12 = SG['long']
    U = res['unit_metrics_long']
    if len(U):
        _save(U, os.path.join(T, 'metrics', 'unit_metrics_long'))
    Fd = res['field_metrics_long']
    if len(Fd):
        _save(Fd, os.path.join(T, 'metrics', 'field_metrics_long'))
    _save(S, os.path.join(T, 'summaries', 'summaries'))
    if Qn is not None:
        _save(Qn, os.path.join(T, 'quality', 'noise'))
        _save(Qb, os.path.join(T, 'quality', 'recoverability'))
        pd.DataFrame([dict(parameter=k, value=v) for k, v in dict(tpar, **{k: json.dumps(tpar[k], sort_keys=True) for k in ('quantum_by_subject', 'quantum_z_by_subject') if k in tpar}).items()]).to_csv(os.path.join(T, 'quality', 'twin_parameters.csv'), index=False, float_format='%.12g', lineterminator='\n')
        syn = twin.observe(twin.freeze(ds), dict(noise.dose(tpar), replicate=0))
        _save(syn['obs'], os.path.join(T, 'synthetic', 'noise_floor_observations'))
        if os.path.exists(REC):     # where this data set's design sits on the recovery curves of the software
            rc = pd.read_csv(REC, keep_default_na=False, na_values=['']); _save(rc, os.path.join(T, 'quality', 'recovery_curves'))
            near = lambda col, x: min(sorted(rc[col].unique()), key=lambda v: (abs(v - x), v))
            n_med = float(M[M['metric'] == 'n3.mean_speed']['n_steps'].median())
            des = dict(frame_interval=near('frame_interval', float(ds['acq']['frame_interval'])), sigma=near('sigma', noise.per_axis(tpar)), n_frames=near('n_frames', n_med))
            rad = rc[(rc['frame_interval'] == des['frame_interval']) & (rc['sigma'] == des['sigma']) & (rc['n_frames'] == des['n_frames'])].copy()
            rad['design_of'] = 'frame interval %g, marking error %.3g, median steps per track %g' % (float(ds['acq']['frame_interval']), noise.per_axis(tpar), n_med)
            _save(rad, os.path.join(T, 'quality', 'recovery_at_design'))
        LR = os.path.join(os.path.dirname(REC), 'landscape_recovery.csv')
        if os.path.exists(LR):       # rung-2 recovery of the landscape at the frame interval and marking error nearest to this data set's
            lr = pd.read_csv(LR, keep_default_na=False, na_values=['']); _save(lr, os.path.join(T, 'quality', 'landscape_recovery'))
            nr_ = lambda col, x: min(sorted(lr[col].unique()), key=lambda v: (abs(v - x), v))
            _save(lr[(lr['frame_interval'] == nr_('frame_interval', float(ds['acq']['frame_interval']))) & (lr['sigma'] == nr_('sigma', noise.per_axis(tpar)))],
                  os.path.join(T, 'quality', 'landscape_recovery_at_design'))
        R7 = os.path.join(os.path.dirname(REC), 'rung7_recovery.csv')
        FE = filaments.load(os.path.join(os.path.dirname(REC), 'rung7_emulator.json'))
        if FE:                       # rung 7: filament parameters per group and epoch through the emulator nearest to this design
            FL = filaments.run(ds, res, FE, noise.per_axis(tpar))
            if FL:
                _save(FL['groups'], os.path.join(T, 'models', 'filament_groups'))
        if os.path.exists(R7):       # rung-7 recovery and coarse-graining at the frame interval and marking error nearest to this data set's
            r7 = pd.read_csv(R7, keep_default_na=False, na_values=['']); _save(r7, os.path.join(T, 'quality', 'rung7_recovery'))
            c7 = pd.read_csv(os.path.join(os.path.dirname(REC), 'rung7_coarse_graining.csv'), keep_default_na=False, na_values=['']); _save(c7, os.path.join(T, 'quality', 'rung7_coarse_graining'))
            n7 = lambda col, x, z: min(sorted(z[col].unique()), key=lambda v: (abs(v - x), v))
            q7 = r7[(r7['frame_interval'] == n7('frame_interval', float(ds['acq']['frame_interval']), r7)) & (r7['sigma'] == n7('sigma', noise.per_axis(tpar), r7))]
            srow = []
            if 'split' in q7.columns:  # coverage on the evaluation sets only; the calibration sets fitted the interval factor
                q7 = q7[q7['split'] == 'evaluation']
            tf = lambda c: float(c.astype(str).str.lower().eq('true').mean())
            if 'summary_set' not in q7.columns:
                q7 = q7.assign(summary_set='rates')
            for (sset, n), z in q7.groupby(['summary_set', 'n_tips'], sort=True):
                for par in ('nucleation_rate', 'capping_rate', 'load_force'):
                    e = np.abs(z[par + '_log_error'].to_numpy())
                    r_ = dict(summary_set=sset, n_tips=int(n), parameter=par, test_sets=int(len(z)), median_fold_error=float(np.exp(np.median(e))), coverage90=tf(z[par + '_covered']))
                    if par + '_covered_bootstrap' in z.columns:
                        lo_, hi_ = filaments.BOUNDS[dict(nucleation_rate='nu', capping_rate='kc', load_force='F')[par]]
                        wl = np.log(np.clip(z[par + '_ci90_high'].to_numpy(float), lo_, hi_)) - np.log(np.clip(z[par + '_ci90_low'].to_numpy(float), lo_, hi_))
                        r_.update(coverage90_bootstrap=tf(z[par + '_covered_bootstrap']), coverage90_residual=tf(z[par + '_covered_residual']), calibration_factor=float(z[par + '_calibration_factor'].iloc[0]),
                                  interval_share_of_range=float(np.median(wl / np.log(hi_ / lo_))))
                    srow.append(dict(r_, data_kind='in_silico', causal_use='conditional on the rung-7 model, its emulator and the twin'))
            _save(pd.DataFrame(srow), os.path.join(T, 'quality', 'rung7_recovery_at_design'))
        SBD = os.path.join(os.path.dirname(os.path.dirname(REC)), 'sbi')
        SB = sbi.load(SBD)
        if SB:                       # simulation-based inference: posteriors of every rung's parameters, and their calibration
            SP = sbi.run(ds, res, SB, noise.per_axis(tpar))
            if len(SP):
                _save(SP, os.path.join(T, 'models', 'sbi_posteriors'))
            SQ = sbi.predictive(ds, res, SB, noise.per_axis(tpar))      # what each fitted rung reproduces of the summaries
            if len(SQ):
                _save(SQ, os.path.join(T, 'models', 'sbi_predictive'))
            cs = [pd.read_csv(os.path.join(SBD, 'rung%d_sbc_summary.csv' % r_), keep_default_na=False, na_values=['']) for r_ in sorted(SB) if os.path.exists(os.path.join(SBD, 'rung%d_sbc_summary.csv' % r_))]
            if cs:
                CS = pd.concat(cs, ignore_index=True); _save(CS, os.path.join(T, 'quality', 'sbi_calibration'))
                rs = [sbi.resolution(r_, pd.read_csv(os.path.join(SBD, 'rung%d_sbc.csv' % r_))) for r_ in sorted(SB) if os.path.exists(os.path.join(SBD, 'rung%d_sbc.csv' % r_))]
                rs = [x for x in rs if len(x)]
                if rs:
                    _save(pd.concat(rs, ignore_index=True), os.path.join(T, 'quality', 'sbi_resolution'))
                ns = lambda col, x: min(sorted(CS[col].unique()), key=lambda v: (abs(v - x), v))
                _save(CS[(CS['frame_interval'] == ns('frame_interval', float(ds['acq']['frame_interval']))) & (CS['sigma'] == ns('sigma', noise.per_axis(tpar)))], os.path.join(T, 'quality', 'sbi_calibration_at_design'))
        R6 = os.path.join(os.path.dirname(REC), 'rung6_recovery.csv')
        if os.path.exists(R6):       # rung-6 recovery at the frame interval and marking error nearest to this data set's (every number of fields)
            r6 = pd.read_csv(R6, keep_default_na=False, na_values=['']); _save(r6, os.path.join(T, 'quality', 'rung6_recovery'))
            n6 = lambda col, x, z: min(sorted(z[col].unique()), key=lambda v: (abs(v - x), v))
            _save(r6[(r6['frame_interval'] == n6('frame_interval', float(ds['acq']['frame_interval']), r6)) & (r6['sigma'] == n6('sigma', noise.per_axis(tpar), r6))], os.path.join(T, 'quality', 'rung6_recovery_at_design'))
        R5 = os.path.join(os.path.dirname(REC), 'rung5_recovery.csv')
        if os.path.exists(R5):       # rung-5 recovery at the frame interval, marking error and number of cells nearest to this data set's
            r5 = pd.read_csv(R5, keep_default_na=False, na_values=['']); _save(r5, os.path.join(T, 'quality', 'rung5_recovery'))
            n5 = lambda col, x, z: min(sorted(z[col].unique()), key=lambda v: (abs(v - x), v))
            q5 = r5[(r5['frame_interval'] == n5('frame_interval', float(ds['acq']['frame_interval']), r5)) & (r5['sigma'] == n5('sigma', noise.per_axis(tpar), r5))]
            ncell = float(ds['tracks'][ds['tracks']['role'] == 'tip'].merge(ds['subjects'], on='subject_id').groupby([c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0])['unit_id'].nunique().median())
            _save(q5[q5['n_cells'] == n5('n_cells', ncell, q5)], os.path.join(T, 'quality', 'rung5_recovery_at_design'))
        R4 = os.path.join(os.path.dirname(REC), 'rung4_recovery.csv')
        if os.path.exists(R4):       # rung-4 recovery at the frame interval, marking error and group size nearest to this data set's
            r4 = pd.read_csv(R4, keep_default_na=False, na_values=['']); _save(r4, os.path.join(T, 'quality', 'rung4_recovery'))
            n4 = lambda col, x, z: min(sorted(z[col].unique()), key=lambda v: (abs(v - x), v))
            q4 = r4[(r4['frame_interval'] == n4('frame_interval', float(ds['acq']['frame_interval']), r4)) & (r4['sigma'] == n4('sigma', noise.per_axis(tpar), r4))]
            q4 = q4[q4['pool'].astype(str) == 'False']
            ngrp = float(ds['tracks'][ds['tracks']['role'] == 'tip'].merge(ds['subjects'], on='subject_id').groupby([c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]).size().median())
            _save(q4[q4['n_tracks'] == n4('n_tracks', ngrp, q4)], os.path.join(T, 'quality', 'rung4_recovery_at_design'))
        for f_ in ('rung3_resolution', 'rung3_exponents'):   # rung-3 resolution map (software reference)
            if os.path.exists(os.path.join(os.path.dirname(REC), f_ + '.csv')):
                rz = pd.read_csv(os.path.join(os.path.dirname(REC), f_ + '.csv'), keep_default_na=False, na_values=['']); _save(rz, os.path.join(T, 'quality', f_))
                if f_ == 'rung3_resolution':
                    nz = lambda col, x: min(sorted(rz[col].unique()), key=lambda v: (abs(v - x), v))
                    _save(rz[(rz['frame_interval'] == nz('frame_interval', float(ds['acq']['frame_interval']))) & (rz['sigma'] == nz('sigma', noise.per_axis(tpar)))],
                          os.path.join(T, 'quality', 'rung3_resolution_at_design'))
        for f_ in ('sbc_summary', 'sbc_replicates'):   # simulation-based calibration of the exact-likelihood inference (software reference)
            if os.path.exists(os.path.join(os.path.dirname(REC), f_ + '.csv')):
                _save(pd.read_csv(os.path.join(os.path.dirname(REC), f_ + '.csv'), keep_default_na=False, na_values=['']), os.path.join(T, 'quality', f_))
        FP = os.path.join(os.path.dirname(REC), 'false_positive_at_zero.csv')
        if os.path.exists(FP):       # contrasts at a zero difference, at the group size nearest to this data set's
            fp = pd.read_csv(FP, keep_default_na=False, na_values=['']); _save(fp, os.path.join(T, 'quality', 'false_positive_at_zero'))
            gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
            tips = ds['tracks'][ds['tracks']['role'] == 'tip'].merge(ds['subjects'][['subject_id', gcol]], on='subject_id')
            n_g = float(tips.groupby(gcol).size().median())
            ng = min(sorted(fp['n_per_group'].unique()), key=lambda v: (abs(v - n_g), v))
            _save(fp[fp['n_per_group'] == ng], os.path.join(T, 'quality', 'false_positive_at_design'))
    if len(C):
        _save(C, os.path.join(T, 'summaries', 'contrasts')); EQ = declared.equivalence(C, ds['acq'])
        if len(EQ):
            _save(EQ, os.path.join(T, 'summaries', 'equivalence'))
    Cv = res['curves']; CS = pd.DataFrame()
    if len(Cv):
        _save(Cv, os.path.join(T, 'curves', 'curves'))
        gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
        X = Cv.merge(ds['tracks'][['track_id', 'subject_id']], on='track_id').merge(ds['subjects'][['subject_id', gcol]].rename(columns={gcol: 'group'}), on='subject_id')
        crv = []
        for (grp, ep, cu, lag), g in X.groupby(['group', 'epoch', 'curve', 'lag'], sort=True):
            v = np.sort(g['value'].to_numpy()); lo, hi = core.boot_ci(v)
            crv.append(dict(group=grp, epoch=ep, curve=cu, lag=int(lag), lag_time=float(lag) * float(ds['acq']['frame_interval']), unit=g['unit'].iloc[0], n_tracks=int(len(v)),
                            mean=float(v.mean()), ci90_low=lo, ci90_high=hi, unit_of_inference='track', data_kind=g['data_kind'].iloc[0]))
        CS = pd.DataFrame(crv); _save(CS, os.path.join(T, 'curves', 'curve_summaries'))
    Dd = res['distributions']; DS = pd.DataFrame()
    if len(Dd):
        _save(Dd, os.path.join(T, 'distributions', 'distributions'))
        gcol = [c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]
        X = Dd.merge(ds['subjects'][['subject_id', gcol]].rename(columns={gcol: 'group'}), on='subject_id')
        DS = X.groupby(['group', 'epoch', 'reference', 'distribution', 'bin', 'lower', 'upper', 'unit', 'data_kind'], sort=True)['count'].sum().reset_index()
        tot = DS.groupby(['group', 'epoch', 'reference', 'distribution'])['count'].transform('sum')
        DS['n_total'] = tot; DS['share'] = DS['count'] / tot
        DS['density'] = np.where(DS['upper'] > DS['lower'], DS['share'] / (DS['upper'] - DS['lower']).where(DS['upper'] > DS['lower'], 1.0), np.nan)
        DS = DS[['group', 'epoch', 'reference', 'distribution', 'bin', 'lower', 'upper', 'unit', 'count', 'n_total', 'share', 'density', 'data_kind']]
        _save(DS, os.path.join(T, 'distributions', 'distribution_summaries'))
    _save(res['selftest'], os.path.join(T, 'quality', 'selftest'))

    # dictionary
    L, Tm = ds['acq']['length_unit'], ds['acq']['time_unit']
    drow = []
    units = M.groupby('metric')['unit'].first().to_dict()          # the unit actually written for each metric
    if len(U):
        units.update(U.groupby('metric')['unit'].first().to_dict())
    if len(Fd):
        units.update(Fd.groupby('metric')['unit'].first().to_dict())
    for mid in CURVES:
        c = cards[mid]
        drow.append(dict(table='curves / curve_summaries', column=mid, card=mid, level=c['level'], name=c['name'], definition=c['formula'] + '; lags 1 to %d frames (0 to %d for the autocorrelation)' % (core.MAX_LAG, core.MAX_LAG),
                         unit=c['unit'].replace('L', L).replace('T', Tm), references_needed=c['refs'], origin=c['origin']))
    for mid in DISTRIBUTIONS:
        c = cards[mid]
        drow.append(dict(table='distributions / distribution_summaries', column=mid, card=mid, level=c['level'], name=c['name'], definition=c['formula'],
                         unit={'n5.displacement_distribution': L, 'n1.range_rate': L + '/' + Tm, 'n0.gap_length_spectrum': 'frame'}.get(mid, 'rad'), references_needed=c['refs'], origin=c['origin']))
    for mid in FIELD_METRICS:
        c = cards[mid]
        drow.append(dict(table='field_metrics_long', column=mid, card=mid, level=c['level'], name=c['name'], definition=c['formula'],
                         unit=units.get(mid, c['unit']), references_needed=c['refs'], origin=c['origin']))
    for mid in UNIT_METRICS:
        c = cards[mid]
        drow.append(dict(table='unit_metrics_long', column=mid, card='.'.join(mid.split('.')[:2]), level=c['level'], name=c['name'], definition=c['formula'],
                         unit=units.get(mid, c['unit']), references_needed=c['refs'], origin=c['origin']))
    for mid in TRACK_METRICS:
        c = cards[mid]
        drow.append(dict(table='track_metrics_long / track_metrics_wide', column=mid, card='.'.join(mid.split('.')[:2]), level=c['level'], name=c['name'], definition=c['formula'],
                         unit=units.get(mid, c['unit']), references_needed=c['refs'], origin=c['origin']))
    for col, card, tab in (('dx, dy', 'n1.displacement_vector', 'steps'), ('planar_speed', 'n1.planar_speed', 'steps'), ('heading', 'n1.heading', 'steps'),
                           ('turning_angle', 'n1.turning_angle', 'steps'), ('range0, range1', 'n1.range', 'steps_reference'), ('range_rate', 'n1.range_rate', 'steps_reference'),
                           ('tangential_rate', 'n1.tangential_rate', 'steps_reference'), ('directional_cosine', 'n1.directional_cosine', 'steps_reference'),
                           ('bearing', 'n1.bearing_to_reference', 'steps_reference'), ('radial_class', 'n4.radial_state_sequence', 'steps_reference')):
        c = cards[card]
        drow.append(dict(table=tab, column=col, card=card, level=c['level'], name=c['name'], definition=c['formula'],
                         unit=c['unit'].replace('L', L).replace('T', Tm) if c['unit'] not in ('1', 'count', 'categorical', 'rad') else c['unit'], references_needed=c['refs'], origin=c['origin']))
    for col, name, dfn, u in (('noise_floor', 'Noise floor', 'mean of the metric over %d replicates of the data with every point held at its mean position and seen through the instrument twin (marking error and coordinate lattice of the data set)' % noise.R_REPLICATES, 'metric unit'),
                              ('recoverable', 'Recoverable', 'yes when the value is immune to marking error, or stands more than %g floor SDs from its noise floor and, when the data are seen through the twin again, neither scatters nor drifts by more than %g of the between-unit SD; a value built on the length of the steps, such as straightness, needs the path length of its track to be recoverable too; no otherwise; unknown with fewer than two defined replicates' % (noise.Z_FLOOR, noise.TAU), 'yes, no, unknown')):
        drow.append(dict(table='track_metrics_long / unit_metrics_long / field_metrics_long', column=col, card='n14.metric_recovery_curve', level='N14', name=name, definition=dfn, unit=u, references_needed=0, origin='PLUS'))
    if len(M12):
        for mid, name, dfn, u in (('n12.onset_half_approach', 'Onset of the approach', 'time after the event at which the approach to the lesion first reaches half of its maximum; tips whose maximal approach stays below five length units carry none', Tm),
                                  ('n12.adaptation_index', 'Adaptation index', '1 - late approach rate / peak approach rate, the peak over sliding windows of ten minutes and the late rate over the last window, on the part of the approach before the tip comes within the near radius of the lesion', '1'),
                                  ('n12.max_approach', 'Maximal approach', 'largest decrease of the range to the lesion from its value at the event', L)):
            drow.append(dict(table='models/signalling_tracks', column=mid, card=mid.rsplit('.', 1)[0] if mid.count('.') > 1 else mid, level='N12', name=name, definition=dfn, unit=u, references_needed=1, origin='PLUS'))
    if len(M17):
        for mid, what in (('n17.speed_length_law.b_out', 'outward steps'), ('n17.speed_length_law.b_in', 'inward steps')):
            drow.append(dict(table='models/speed_length_tracks', column=mid, card='n17.speed_length_law', level='N17', name='Speed-length exponent, ' + what,
                             definition='least-squares slope of log |rate| on log range to the soma at the start of the step, over the %s of a track and epoch that start beyond one frame of shrinkage from its minimum range (at least five)' % what,
                             unit='1', references_needed=1, origin='PLUS'))
    if len(M7):
        for mid in ('n7.tether_stiffness', 'n7.tether_relaxation_time'):
            c = cards[mid]; drow.append(dict(table='models/landscape_tracks', column=mid, card=mid, level=c['level'], name=c['name'], definition=c['formula'] + '; range to the soma, epoch by epoch, at least ten steps',
                                             unit=M7[M7['metric'] == mid]['unit'].iloc[0], references_needed=c['refs'], origin=c['origin']))
    D = pd.DataFrame(drow); D.to_csv(os.path.join(out, 'dictionary.csv'), index=False, lineterminator='\n')

    # workbooks, one per level
    os.makedirs(os.path.join(out, 'workbooks'), exist_ok=True)
    kind = ds['acq'].get('data_kind', obs['data_kind'].iloc[0])
    notes_base = ['Data set: %s' % ds['acq'].get('dataset_id', ''), 'data_kind: %s' % kind, 'causal_use: %s' % ds['acq'].get('causal_use', ''),
                  'Frame interval: %s %s; length unit: %s' % (ds['acq']['frame_interval'], Tm, L), 'Unit of inference: the track. Intervals: %d%% bootstrap over tracks.' % round(level * 100),
                  'Every column is defined in the Dictionary sheet. Empty cells are missing values; their reason is in the long table.']
    ALL = TRACK_METRICS + UNIT_METRICS + FIELD_METRICS
    Ux = U.rename(columns={'unit_id': 'track_id', 'n': 'n_steps'}).assign(unit_id='') if len(U) else U
    Fx = Fd.rename(columns={'n': 'n_steps'}).assign(unit_id='', track_id='') if len(Fd) else Fd
    MU = pd.concat([d for d in (M, Ux, Fx) if len(d)], ignore_index=True)
    levels = sorted({cards[mid]['level'] for mid in ALL}, key=lambda z: int(z[1:]))
    for lv in levels:
        ids = [mid for mid in ALL if cards[mid]['level'] == lv]
        Ml = MU[MU['metric'].isin(ids)]
        wide = Ml.assign(col=np.where(Ml['reference'] != '', Ml['metric'] + '@' + Ml['reference'], Ml['metric'])).pivot_table(
            index=['subject_id', 'unit_id', 'track_id', 'epoch'], columns='col', values='value', aggfunc='first').reset_index()
        wide.columns.name = None
        sheets = {'Track metrics': wide, 'Summaries': S[S['metric'].isin(ids)], 'Dictionary': D[D['level'] == lv]}
        if lv == 'N5' and len(CS):
            sheets['Curves'] = CS
        if len(DS) and DS['distribution'].str.startswith(lv.lower() + '.').any():
            sheets['Distributions'] = DS[DS['distribution'].str.startswith(lv.lower() + '.')]
        if len(C):
            sheets['Contrasts'] = C[C['metric'].isin(ids)]
        if Qn is not None:
            sheets['Noise and recoverability'] = Qn[Qn['metric'].isin(ids)]
        sheets['Missing values'] = Ml[Ml['value'].isna()].groupby(['metric', 'epoch', 'reference', 'na_reason']).size().reset_index(name='n_tracks')
        _workbook(os.path.join(out, 'workbooks', '%s_%s.xlsx' % (lv, LEVEL_NAMES[lv].lower().replace(' ', '_'))), sheets, theme, '%s. %s' % (lv, LEVEL_NAMES[lv]), notes_base)
    _workbook(os.path.join(out, 'workbooks', 'N1_step_primitives.xlsx'), {'Steps': res['steps'], 'Steps by reference': res['steps_reference'], 'Dictionary': D[D['level'].isin(['N1'])]},
              theme, 'N1. Step primitives', notes_base)

    # reports
    R = os.path.join(out, 'reports'); os.makedirs(R, exist_ok=True)
    summary = dict(dataset=ds['acq'].get('dataset_id', ''), data_kind=kind, causal_use=ds['acq'].get('causal_use', ''), ingestion=report, levels={})
    master = ['# NAVIGATOR-Ephemeris bundle report: %s' % ds['acq'].get('dataset_id', ''), '',
              '`data_kind`: %s. `causal_use`: %s' % (kind, ds['acq'].get('causal_use', '')), '',
              'Unit of inference: the track (the unit, a cell, for level N9 and the territory metrics of N10; the subject for the field metrics of N10). Intervals: %d%% percentile bootstrap over tracks or units (%d resamples, seed %d). Every number below is a cell of `tables/summaries/summaries.csv`.' % (round(level * 100), n_boot, seed), '',
              '| observations | tips | references | units | subjects | frames | tips with gaps |', '|---|---|---|---|---|---|---|',
              '| %d | %d | %d | %d | %d | %d to %d | %d |' % (report['observations'], report['tips'], report['references'], report['units'], report['subjects'], report['frames'][0], report['frames'][1], report['tips_with_gaps']), '',
              'Differences between groups: `contrasts.md`.' if len(C) else 'One group, or fewer than three tracks in a group: no contrast was computed.', '']
    fmt = lambda v: '' if v is None or (isinstance(v, float) and math.isnan(v)) else ('%.3g' % v)
    span = lambda a, b: '%s to %s' % (fmt(a), fmt(b)) if fmt(a) and fmt(b) else ''
    for lv in levels:
        ids = [mid for mid in ALL if cards[mid]['level'] == lv]
        lines = ['## %s. %s' % (lv, LEVEL_NAMES[lv]), '', '| metric | reference | epoch | group | n | mean | 90% interval | unit |', '|---|---|---|---|---|---|---|---|']
        Sl = S[S['metric'].isin(ids)]
        for r in Sl.itertuples():
            lines.append('| %s | %s | %s | %s | %d | %s | %s | %s |' % (cards[r.metric]['name'], r.reference, r.epoch, r.group, r.n_tracks, fmt(r.mean), span(r.ci90_low, r.ci90_high), r.unit))
        miss = MU[MU['metric'].isin(ids) & MU['value'].isna()].groupby('na_reason').size().to_dict()
        lines += ['', 'Missing values by reason: %s.' % (', '.join('%s %d' % kv for kv in miss.items()) if miss else 'none'),
                  ('Recoverable values through the instrument twin: %d of %d.' % (int(Qb[Qb['metric'].isin(ids)]['n_yes'].sum()), int(Qb[Qb['metric'].isin(ids)]['n_values'].sum())) if Qb is not None else 'Noise floor and recoverability: not computed in this run; the flag reads `unknown`.'), '',
                  'Figures of %s: not drawn in this bundle.' % lv, '']
        if lv == 'N12' and not len(Sl):
            lines.insert(2, 'This data set has no event, or no track that crosses it, so there is no response to measure.\n')
        open(os.path.join(R, '%s.md' % lv), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines))
        master += lines
        summary['levels'][lv] = [dict(metric=r.metric, reference=r.reference, epoch=r.epoch, group=r.group, n=int(r.n_tracks), mean=None if math.isnan(r.mean) else r.mean,
                                      ci90=[None if math.isnan(r.ci90_low) else r.ci90_low, None if math.isnan(r.ci90_high) else r.ci90_high], unit=r.unit) for r in Sl.itertuples()]
    master += ['## Metrology', '', '| quantity | reference | value | unit | n |', '|---|---|---|---|---|'] + ['| %s | %s | %s | %s | %d |' % (r.quantity, r.reference, fmt(r.value), r.unit, r.n) for r in met.itertuples()]
    open(os.path.join(R, 'master.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join(master) + '\n')
    if len(C):
        cl = ['# Differences between groups', '', 'Each line reads second minus first, with its 90% interval over tracks; the same rows, with effect sizes and p-values, are in `tables/summaries/contrasts.csv`.',
              '',
              '| group | subjects |', '|---|---|'] + ['| %s | %d |' % kv for kv in ds['subjects'].groupby([c for c in ds['subjects'].columns if c not in ('dataset_id', 'subject_id')][0]).size().items()]
        for lv in levels:
            Cl = C[C['metric'].map(lambda k: k in cards and cards[k]['level'] == lv)]
            if len(Cl):
                cl += ['', '## %s. %s' % (lv, LEVEL_NAMES[lv]), '', '| metric | reference | epoch | contrast | n | difference | 90% interval | Hedges g | unit |', '|---|---|---|---|---|---|---|---|---|']
                cl += ['| %s | %s | %s | %s | %d, %d | %s | %s | %s | %s |' % (cards[r.metric]['name'], r.reference, r.epoch, r.contrast, r.n_first, r.n_second, fmt(r.difference),
                                                                             span(r.difference_ci90_low, r.difference_ci90_high), fmt(r.hedges_g), r.unit) for r in Cl.itertuples()]
        open(os.path.join(R, 'contrasts.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join(cl) + '\n')
    methods = ['# Methods text generated from the cards used', '',
               ('Positions held x, y and z, and every quantity was computed in space. ' if d3 else '') + 'Positions were read from canonical tables (one row per tracked point per frame). The frame interval was %s %s and coordinates were in %s. A step was defined only between two consecutive frames that both carried a position; the step crossing an event belonged to neither epoch. A range rate was counted as zero when its absolute value was at most %g %s/%s. Ratios that need the whole path (straightness, chemotactic index, search efficiency) were computed only for tracks without gaps in the epoch. %s of side %g %s; curves were computed for lags up to %d frames; the surveillance time is the time at which a unit has visited %g of the grid %s it visits in the epoch. Distributions were counted per subject and epoch in bins of %g %s for lengths and pi/12 for angles; a value within the numerical zero below a bin edge was counted in the upper bin. The sign-flip null of the record statistics enumerated every sign pattern for up to %d increments and otherwise used %d patterns drawn with the generator MRG32k3a (seed %d plus the number of increments), with p = (1 + count) / (%d + 1); the smallest attainable p is reported beside each p.' % (ds['acq']['frame_interval'], Tm, L, core.EPS_ZERO, L, Tm, 'Visited volume was counted on a grid of cubes' if d3 else 'Visited area was counted on a square grid', core.GRID, L, core.MAX_LAG, core.HALF, 'cubes' if d3 else 'cells', core.BIN_L, L, core.EXACT_MAX, core.NULL_B, core.RNG_SEED, core.NULL_B),
               '', 'Summaries are means over tracks with %d%% percentile bootstrap intervals (%d resamples drawn with the generator MRG32k3a, seed %d). Contrasts between groups report the difference of means, Hedges g, the difference of medians and the Wasserstein-1 distance, with a two-sided permutation p of the difference of means: every relabelling when there are at most %d, otherwise %d random relabellings with p = (1 + count) / (%d + 1); the smallest attainable p is reported beside each p. The unit of inference is the track for track metrics, the unit for unit metrics and the subject for field metrics.' % (round(level * 100), n_boot, seed, core.PERM_EXACT_MAX, core.PERM_B, core.PERM_B)
               + ((' Every value carries a noise floor and a recoverability flag from an instrument twin that adds a%s Gaussian marking error of SD %.3g %s per axis%s (%s) and rounds coordinates to a lattice of %s. The noise floor is the mean of the metric over %d replicates in which every tracked point is held at its mean position; the data were also seen through the twin %d more times. A value is recoverable when it is unchanged in both families, or when it lies more than %g floor SDs from its floor and both its SD over the second family and the distance of the mean of that family from the value are at most %g of the SD of the metric between units of the same epoch and reference. A value built on the length of the steps, such as straightness, needs the path length of its track to be recoverable too.' % ('' if d3 else 'n isotropic', tpar['sigma'], L, ' of the plane' if d3 else '', tpar['sigma_source'], '%.3g %s' % (tpar['quantum'], L) + (' at most, each recording to its own' if 'quantum_by_subject' in tpar else '') + (' in the plane; along z the error is %.3g %s (%s) and the lattice %.3g %s' % (tpar['sigma_z'], L, tpar['sigma_z_source'], tpar['quantum_z'], L) if d3 else ''), noise.R_REPLICATES, noise.R_REPLICATES, noise.Z_FLOOR, noise.TAU)) if tpar else ''), '', '| quantity | definition | unit |', '|---|---|---|']
    methods += ['| %s | %s | %s |' % (r.name, r.definition.replace('|', '\\|'), r.unit) for r in D.itertuples()]
    open(os.path.join(R, 'methods.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join(methods) + '\n')
    IV = invariants.run(out, spec_dir)              # the eight cross-level invariants, with margins (also in R and Julia)
    if len(IV):
        _save(IV, os.path.join(T, 'models', 'invariants')); _save(invariants.summary(IV), os.path.join(T, 'models', 'invariants_summary'))
    json.dump(summary, open(os.path.join(R, 'summary.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    json.dump(dict(dataset=dataset, profile=profile, seed=seed, eps_zero=core.EPS_ZERO, grid=core.GRID, max_lag=core.MAX_LAG, coverage_fraction=core.HALF, bin_length=core.BIN_L, bin_angle='pi/12', distribution_lags=list(core.DIST_LAGS), null_patterns=core.NULL_B, null_exact_up_to=core.EXACT_MAX, rng='MRG32k3a', rng_seed=core.RNG_SEED, spec_version=m['version'], software_version=__version__, language='python',
                   levels=levels + ['N1']), open(os.path.join(out, '.run.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    return out


def finalize(out, spec_dir=None):
    """Write README and the manifest with checksums, after figures exist."""
    spec_dir = spec_dir or SPEC
    rp = os.path.join(out, '.run.json')
    if os.path.exists(rp):
        run = json.load(open(rp, encoding='utf-8')); os.remove(rp)
    else:                                  # finishing again (ephemeris-nav finish): the run parameters are in the manifest already
        run = json.load(open(os.path.join(out, 'manifest.json'), encoding='utf-8'))['run']
    acq = json.load(open(os.path.join(out, 'tables', 'ingest', 'acquisition.json'), encoding='utf-8'))
    for p in glob.glob(os.path.join(out, 'reports', '*.md')):          # a report names the figures that exist
        s = open(p, encoding='utf-8').read(); t = re.sub(r'Figures of (\w+): .*', lambda k: 'Figures of %s: %s.' % (k.group(1), '`figures/%s/`' % k.group(1) if os.path.isdir(os.path.join(out, 'figures', k.group(1))) else 'not drawn in this bundle'), s)
        if t != s:
            open(p, 'w', encoding='utf-8', newline='\n').write(t)
    has = lambda *q: os.path.exists(os.path.join(out, *q))
    files = []
    for root, _, names in os.walk(out):
        for n in sorted(names):
            p = os.path.join(root, n)
            if n == 'manifest.json' or p == os.path.join(out, 'README.md'):      # both are written below
                continue
            files.append(dict(path=os.path.relpath(p, out).replace(os.sep, '/'), bytes=os.path.getsize(p), sha256=_sha(p)))
    open(os.path.join(out, 'README.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join([
        '# NAVIGATOR-Ephemeris bundle: %s' % acq.get('dataset_id', ''), '', '`data_kind`: %s. `causal_use`: %s' % (acq.get('data_kind', ''), acq.get('causal_use', '')), '',
        '- `tables/`: every table as CSV and Parquet (ingest, primitives, metrics, summaries).', '- `dictionary.csv`: definition, unit and card of every column.',
        '- `workbooks/`: one workbook per level, for reading.', *(['- `figures/`: vector figures per level and the atlas, with one source table per panel.'] if has('figures') else []),
        '- `reports/`: start with `master.md`; one summary per level, `contrasts.md` when groups are compared, `methods.md`, `summary.json`.', '- `manifest.json`: checksums, versions, parameters.', '',
        'Levels run: %s. Specification %s, software %s (%s).' % (', '.join(sorted(run['levels'], key=lambda z: int(z[1:]))), run['spec_version'], run['software_version'], run['language'])]) + '\n')
    files.append(dict(path='README.md', bytes=os.path.getsize(os.path.join(out, 'README.md')), sha256=_sha(os.path.join(out, 'README.md'))))
    json.dump(dict(bundle=os.path.basename(out.rstrip('/')), created=datetime.date.today().isoformat(), run=run, data_kind=acq.get('data_kind', ''), causal_use=acq.get('causal_use', ''),
                   n_files=len(files), files=sorted(files, key=lambda f: f['path'])), open(os.path.join(out, 'manifest.json'), 'w', encoding='utf-8', newline='\n'), indent=1)
    return len(files)
