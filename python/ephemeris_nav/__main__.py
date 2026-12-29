"""The command line: `ephemeris-nav <command>` after installation, or `python3 -m ephemeris_nav <command>` from python/.
`ephemeris-nav --help` lists the commands; docs/COMMANDS.md is written from this file by tools/make_command_reference.py."""
import argparse, json, os, subprocess, sys
import yaml
from . import bundle

from .paths import ROOT as HERE, model_dim, reference, writable_reference


def draw_figures(out, jobs=4):
    """Every figure script whose table exists, a few at a time. Returns what could not be drawn, one line each."""
    from concurrent.futures import ThreadPoolExecutor
    q = lambda *p: os.path.join(out, 'tables', *p); n14 = os.path.join(out, 'figures', 'N14'); todo = [('draw_bundle.R', [out], None), *[('draw_panels.R', [out, k], None) for k in ('^N[0-4]_', '^N([6-9]|10)_', '^N(11|12|13)_', '^N(14|15|16|17|18|19|20|21)_')]]; rc = q('quality', 'recovery_at_design.csv')
    if os.path.exists(rc):
        import pandas as pd
        todo.append(('draw_recovery.R', [q('quality', 'recovery_curves.csv'), n14, str(int(pd.read_csv(rc)['n_frames'].iloc[0]))], None))
    todo += [('draw_landscape.R', [out], q('models', 'landscape_fields.csv')), ('draw_sbc.R', [q('quality', 'sbc_replicates.csv'), n14], q('quality', 'sbc_replicates.csv')),
             ('draw_rung3.R', [q('quality', 'rung3_resolution.csv'), n14], q('quality', 'rung3_resolution.csv')), ('draw_signalling.R', [out], q('models', 'signalling_tracks.csv')),
             ('draw_filaments.R', [out], q('quality', 'rung7_coarse_graining.csv')), ('draw_sbi.R', [out], q('quality', 'sbi_calibration_at_design.csv')), ('draw_tissue.R', [out], q('models', 'tissue_cells.csv')),
             ('draw_pool.R', [out], q('models', 'pool_cells.csv')), ('draw_falsepos.R', [q('quality', 'false_positive_at_zero.csv'), n14], q('quality', 'false_positive_at_zero.csv'))]
    todo = [t for t in todo if t[2] is None or os.path.exists(t[2])]
    with ThreadPoolExecutor(jobs) as pool:
        res = list(pool.map(lambda t: subprocess.run(['Rscript', os.path.join(HERE, 'r', 'figures', t[0]), *t[1]], capture_output=True, text=True, encoding='utf-8', errors='replace'), todo))
    bad = []
    for t, r in zip(todo, res):
        sys.stdout.write(r.stdout[-6000:])
        if r.returncode:
            bad.append('%s: %s' % (t[0], r.stderr.strip()[-1500:]))
    return bad


def say_undrawn(bad):
    if bad:
        sys.exit('ephemeris-nav: the tables are complete, but some figures could not be drawn:\n' + '\n'.join(bad))


def lacking():
    """What this machine lacks to draw the figures; an empty text when nothing is."""
    import shutil
    from . import doctor
    if not shutil.which('Rscript'):
        return 'Rscript not found'
    st = doctor.r_state(); fig = [p for p in st[1] if p in doctor.R_FIGURES] if st else []
    return 'Rscript does not run' if not st else 'R packages absent: ' + ', '.join(fig) if fig else '' if st[3] else 'R cannot write PDF through cairo'


RECOMPUTE = ('sensitivity', 'recovery', 'falsepositive', 'landscape', 'calibration', 'mechanics', 'signalling', 'pool', 'tissue', 'filaments', 'sbi')


def parser():
    ap = argparse.ArgumentParser(prog='ephemeris-nav', description='NAVIGATOR-Ephemeris. One data set of tracked positions in, one self-describing bundle out.')
    from . import __version__
    ap.add_argument('--version', action='version', version='ephemeris-nav ' + __version__)
    sub = ap.add_subparsers(dest='cmd', required=True)
    v = sub.add_parser('validate', help='check a data set against the input contract (exit 1 on any error)'); v.add_argument('dataset', help='directory of canonical tables'); v.add_argument('--json', help='write the report here as well')
    g = sub.add_parser('ingest', help='read source files into canonical tables, then validate them')
    g.add_argument('reader', choices=['workbook_single', 'workbook_pair', 'long_table', 'trackmate', 'mtrackj', 'imagej']); g.add_argument('--meta', required=True, help='the metadata file (spec/acquisition_template.yaml)'); g.add_argument('--out', required=True, help='directory of canonical tables to write'); g.add_argument('files', nargs='+', help='the source files; workbook_pair: baseline then injury, for each subject')
    g.add_argument('--subjects', help='long_table: keep these subjects only (comma-separated, names as in the table)')
    g.add_argument('--faults-json', help='write the list of layout faults (empty when the files are read) to this file')
    xp = sub.add_parser('export', help='write canonical tables as track files that ImageJ opens, one per unit')
    xp.add_argument('form', choices=['mtrackj', 'trackmate', 'trackmate_simple', 'trackmate_csv']); xp.add_argument('dataset'); xp.add_argument('--out', required=True); xp.add_argument('--pixel-size', type=float, default=1.0, help='mtrackj: length units per pixel')
    cp = sub.add_parser('compare', help='compare two canonical data sets mark by mark (track_id, frame), subject by subject')
    cp.add_argument('a'); cp.add_argument('b'); cp.add_argument('--tolerance', type=float, default=0.0); cp.add_argument('--json')
    sm = sub.add_parser('summary', help='counts of a bundle'); sm.add_argument('bundle'); sm.add_argument('--json')
    r = sub.add_parser('run', help='compute every table of a data set and write its bundle: tables, workbooks, figures, reports, manifest'); r.add_argument('dataset', help='directory of canonical tables'); r.add_argument('--out', required=True, help='the bundle to write; an earlier bundle there is replaced, and any other directory that is not empty is refused'); r.add_argument('--profile', default='descriptive', help='name of the profile, kept in the manifest')
    r.add_argument('--no-figures', action='store_true', help='no figures: only Python is needed'); r.add_argument('--no-twin', action='store_true', help='skip the instrument twin: no noise floor and no recoverability flag')
    wh = sub.add_parser('warehouse', help='keep bundles in one local store of Parquet tables and read across data sets'); ws = wh.add_subparsers(dest='action', required=True)
    for act, args in (('add', ['store', 'bundle+']), ('list', ['store']), ('query', ['store', 'table']), ('reference', ['store', 'dataset']), ('collapse', ['store']), ('remove', ['store', 'dataset', 'version'])):
        w = ws.add_parser(act, help={'add': 'keep the tables of finished bundles, each as a new version of its data set', 'list': 'the catalogue: data sets, versions, design, units', 'query': 'one table over data sets, for instance metrics/track_metrics_long', 'reference': 'the group means of a data set beside those of the others', 'collapse': 'displacement curves of the data sets rescaled by speed and persistence, with the figure', 'remove': 'delete one version of a data set'}[act]); [w.add_argument(x.rstrip('+'), **(dict(nargs='+') if x.endswith('+') else {})) for x in args]
        if act in ('query', 'reference', 'collapse'):
            w.add_argument('--out', help='collapse: a directory (tables and figure); the others: a CSV file', required=act == 'collapse')
        if act == 'query':
            w.add_argument('--metric'); w.add_argument('--all-versions', action='store_true')
        if act in ('query', 'collapse'):
            w.add_argument('--datasets', help='comma-separated')
    fg = sub.add_parser('figures', help='draw the figures of a bundle whose tables exist'); fg.add_argument('bundle')
    fz = sub.add_parser('finish', help='draw the figures and write the manifest of a bundle whose tables exist (after a figure fix)'); fz.add_argument('bundle')
    cb = sub.add_parser('combine', help='join canonical data sets with the same acquisition and distinct subjects, then validate')
    cb.add_argument('datasets', nargs='+'); cb.add_argument('--out', required=True); cb.add_argument('--dataset-id'); cb.add_argument('--causal-use'); cb.add_argument('--subject-order', help='a metadata file whose subjects mapping gives the order')
    ex = sub.add_parser('example', help='write the files of the tutorials, and the metadata template, under a directory of yours'); ex.add_argument('directory')
    sub.add_parser('sensitivity', help='recompute what the summaries say about each model (reference/sensitivity)')
    sub.add_parser('recovery', help='recompute the rung-1 recovery curves of the software (reference/recovery)')
    sub.add_parser('falsepositive', help='recompute the contrasts at a zero difference (reference/recovery)')
    sub.add_parser('landscape', help='recompute the rung-2 recovery of the landscape (reference/recovery)')
    sub.add_parser('calibration', help='recompute the simulation-based calibration (reference/recovery)')
    sub.add_parser('mechanics', help='recompute the rung-3 resolution map (reference/recovery)')
    sub.add_parser('signalling', help='recompute the rung-4 recovery (reference/recovery)')
    sub.add_parser('pool', help='recompute the rung-5 recovery (reference/recovery)')
    sub.add_parser('tissue', help='recompute the rung-6 recovery (reference/recovery)')
    sub.add_parser('filaments', help='recompute the rung-7 coarse-graining, emulator and recovery (reference/recovery)')
    sp = sub.add_parser('sbi', help='reference table and simulation-based calibration of one rung, 2 to 7 (reference/sbi)'); sp.add_argument('rung', type=int, choices=range(2, 8))
    for c in RECOMPUTE:
        sub.choices[c].add_argument('--space', action='store_true', help='simulate positions with z and write under reference/space')
    dr = sub.add_parser('doctor', help='what this machine can run: core, figures, engines in R and Julia (exit 1 when the core cannot)'); dr.add_argument('--no-julia', action='store_true', help='skip the Julia check, which compiles on the first use')
    return ap


def main():
    for s in (sys.stdout, sys.stderr):                       # a Windows console may not be in UTF-8
        if hasattr(s, 'reconfigure'):
            s.reconfigure(encoding='utf-8', errors='replace')
    try:
        run()
    except KeyboardInterrupt:
        sys.exit('ephemeris-nav: interrupted')
    except (ValueError, OSError, yaml.YAMLError) as e:       # a mistake in a file, a path or a field: one line for a person
        if os.environ.get('EPHEMERIS_NAV_DEBUG'):
            raise
        if isinstance(e, FileNotFoundError) and e.filename in ('julia', 'Rscript'):
            sys.exit('ephemeris-nav: this command needs %s, which is not installed (ephemeris-nav doctor says what to install)' % ('Julia' if e.filename == 'julia' else 'R'))
        what = 'not found: %s' % e.filename if isinstance(e, FileNotFoundError) and e.filename else str(e) or type(e).__name__
        sys.exit('ephemeris-nav: %s\n(set EPHEMERIS_NAV_DEBUG=1 to see where it stopped)' % what)


def run():
    a = parser().parse_args()
    if a.cmd == 'doctor':
        from . import doctor
        sys.exit(doctor.main(not a.no_julia))
    spec = os.path.join(HERE, 'spec')
    if a.cmd == 'example':
        from . import paths
        print('\n'.join(paths.write_example(a.directory))); sys.exit(0)
    if a.cmd in RECOMPUTE:
        writable_reference()
    if a.cmd == 'validate':
        from . import ingest
        rep = ingest.validate(a.dataset); print(ingest.summary(rep))
        if a.json:
            json.dump(rep, open(a.json, 'w', encoding='utf-8', newline='\n'), indent=1)
        sys.exit(0 if rep['status'] == 'pass' else 1)
    if a.cmd == 'ingest':
        from . import ingest
        lost = [p for p in [a.meta] + a.files if not os.path.exists(p)]
        if lost:
            print('nothing was written; not found: %s' % ', '.join(lost)); sys.exit(1)
        try:
            meta = ingest.load_meta(a.meta)
        except (ValueError, OSError) as e:
            print('nothing was written: %s' % e); sys.exit(1)
        if a.subjects:
            meta['long_table'] = dict(meta.get('long_table') or {}, include_subjects=[x.strip() for x in a.subjects.split(',') if x.strip()])
        try:
            if a.reader == 'workbook_single':
                rep = ingest.read_workbook_single(a.files, meta, a.out)
            elif a.reader == 'long_table':
                rep = ingest.read_long_table(a.files, meta, a.out)
            elif a.reader in ('trackmate', 'mtrackj', 'imagej'):
                from . import imagej
                rep = imagej.read_imagej(a.files, meta, a.out, {'mtrackj': ('mtrackj',), 'trackmate': ('trackmate', 'trackmate_simple', 'trackmate_csv')}.get(a.reader))
            else:
                if len(a.files) % 2:
                    sys.exit('workbook_pair takes the files in pairs: baseline then injury, for each subject')
                pairs = {os.path.splitext(os.path.basename(b))[0].replace('_Baseline', ''): (b, i) for b, i in zip(a.files[::2], a.files[1::2])}
                rep = ingest.read_workbook_pair(pairs, meta, a.out)
        except ingest.ReadError as e:
            if a.faults_json:
                json.dump(dict(reader=a.reader, faults=str(e).splitlines()), open(a.faults_json, 'w', encoding='utf-8', newline='\n'), indent=1)
            print('the source files do not meet the layout; nothing was written:'); print(e); sys.exit(1)
        except ValueError as e:
            print('nothing was written: %s' % e); sys.exit(1)
        if a.faults_json:
            json.dump(dict(reader=a.reader, faults=[]), open(a.faults_json, 'w', encoding='utf-8', newline='\n'), indent=1)
        print(ingest.summary(rep)); print('canonical tables: %s' % a.out); sys.exit(0 if rep['status'] == 'pass' else 1)
    if a.cmd == 'export':
        from . import imagej
        files, _ = imagej.write_imagej(a.dataset, a.out, a.form, a.pixel_size); print('%d files, and imagej_metadata.yaml that reads them back: %s' % (len(files), a.out)); sys.exit(0)
    if a.cmd in ('compare', 'summary'):
        from . import checks
        if a.cmd == 'compare':
            res = checks.compare(a.a, a.b, a.tolerance)
            print('%d of %d subjects identical' % (res['identical'], res['subjects']))
        else:
            res = checks.bundle_summary(a.bundle)
        txt = json.dumps(res, indent=1, default=float)
        if a.json:
            open(a.json, 'w', encoding='utf-8', newline='\n').write(txt + '\n')
        if a.cmd != 'compare' or not a.json:
            print(txt)
        sys.exit(0)
    if a.cmd == 'combine':
        from . import ingest
        order = list((yaml.safe_load(open(a.subject_order, encoding='utf-8')) or {}).get('subjects') or {}) if a.subject_order else None
        rep = ingest.combine(a.datasets, a.out, a.dataset_id, a.causal_use, order)
        print(ingest.summary(rep)); print('canonical tables: %s' % a.out); sys.exit(0 if rep['status'] == 'pass' else 1)
    if getattr(a, 'space', False):
        os.environ['EPHEMERIS_NAV_DIM'] = '3'
    REF = reference(getattr(a, 'space', False)); REC = os.path.join(REF, 'recovery', 'recovery_curves.csv')
    if a.cmd in RECOMPUTE:
        [os.makedirs(os.path.join(REF, d), exist_ok=True) for d in ('recovery', 'sbi', 'sensitivity')]
    if a.cmd == 'sensitivity':
        from . import sensitivity
        sensitivity.main(); print('sensitivity: %s' % sensitivity.OUT); sys.exit(0)
    if a.cmd == 'recovery':
        from . import recovery
        recovery.curves().to_csv(REC, index=False, float_format='%.10g', lineterminator='\n'); print('recovery curves: %s' % REC); sys.exit(0)
    if a.cmd == 'sbi':
        from . import sbi
        d = os.path.join(REF, 'sbi'); os.makedirs(d, exist_ok=True); ref, D, S = sbi.run_rung(a.rung)
        ref.to_csv(os.path.join(d, 'rung%d_reference.csv.gz' % a.rung), index=False, float_format='%.8g', lineterminator='\n')
        D.to_csv(os.path.join(d, 'rung%d_sbc.csv' % a.rung), index=False, float_format='%.8g', lineterminator='\n'); S.to_csv(os.path.join(d, 'rung%d_sbc_summary.csv' % a.rung), index=False, float_format='%.8g', lineterminator='\n')
        print('rung %d: %s' % (a.rung, d)); sys.exit(0)
    if a.cmd == 'filaments':
        from . import recovery
        d = os.path.dirname(REC); C, R, E = recovery.curves7()
        C.to_csv(os.path.join(d, 'rung7_coarse_graining.csv'), index=False, float_format='%.10g', lineterminator='\n'); R.to_csv(os.path.join(d, 'rung7_recovery.csv'), index=False, float_format='%.10g', lineterminator='\n')
        json.dump(E, open(os.path.join(d, 'rung7_emulator.json'), 'w', encoding='utf-8', newline='\n'), indent=1); print('rung 7: %s' % d); sys.exit(0)
    if a.cmd == 'tissue':
        from . import recovery
        f = os.path.join(os.path.dirname(REC), 'rung6_recovery.csv'); recovery.curves6().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('rung 6: %s' % f)
        if model_dim() == 3:
            f = os.path.join(os.path.dirname(REC), 'rung6_tips.csv'); recovery.curves6_tips().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('rung 6, more tips per cell: %s' % f)
        sys.exit(0)
    if a.cmd == 'pool':
        from . import recovery
        f = os.path.join(os.path.dirname(REC), 'rung5_recovery.csv'); recovery.curves5().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('rung 5: %s' % f); sys.exit(0)
    if a.cmd == 'signalling':
        from . import recovery
        f = os.path.join(os.path.dirname(REC), 'rung4_recovery.csv'); recovery.curves4().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('rung 4: %s' % f); sys.exit(0)
    if a.cmd == 'mechanics':
        from . import recovery
        d = os.path.dirname(REC); R, X = recovery.curves3()
        R.to_csv(os.path.join(d, 'rung3_resolution.csv'), index=False, float_format='%.10g', lineterminator='\n'); X.to_csv(os.path.join(d, 'rung3_exponents.csv'), index=False, float_format='%.10g', lineterminator='\n')
        print('rung 3: %s' % d); sys.exit(0)
    if a.cmd == 'calibration':
        from . import calibration
        d = os.path.dirname(REC); D = calibration.run()
        D.to_csv(os.path.join(d, 'sbc_replicates.csv'), index=False, float_format='%.10g', lineterminator='\n'); calibration.summary(D).to_csv(os.path.join(d, 'sbc_summary.csv'), index=False, float_format='%.10g', lineterminator='\n')
        print('calibration: %s' % d); sys.exit(0)
    if a.cmd == 'landscape':
        from . import recovery
        f = os.path.join(os.path.dirname(REC), 'landscape_recovery.csv')
        recovery.curves2().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('landscape recovery: %s' % f); sys.exit(0)
    if a.cmd == 'falsepositive':
        from . import falsepos
        f = os.path.join(os.path.dirname(REC), 'false_positive_at_zero.csv')
        falsepos.run().to_csv(f, index=False, float_format='%.10g', lineterminator='\n'); print('contrasts at zero: %s' % f); sys.exit(0)
    if a.cmd == 'warehouse':
        from . import warehouse as W
        only = [x for x in (getattr(a, 'datasets', None) or '').split(',') if x] or None
        if a.action == 'add':
            for b in a.bundle:
                r, new = W.add(a.store, b); print('%s version %d: %s' % (r['dataset'], r['version'], 'added, %d tables' % r['tables'] if new else 'the same tables are already there'))
        elif a.action == 'list':
            print(W.catalog(a.store).drop(columns=['fingerprint', 'causal_use', 'schema']).to_string(index=False))
        elif a.action == 'remove':
            W.remove(a.store, a.dataset, a.version); print('removed: %s version %s' % (a.dataset, a.version))
        elif a.action == 'collapse':
            c, q = W.collapse(a.store, only); os.makedirs(a.out, exist_ok=True); c.to_csv(os.path.join(a.out, 'collapse_curves.csv'), index=False, float_format='%.12g', lineterminator='\n'); q.to_csv(os.path.join(a.out, 'collapse_quality.csv'), index=False, float_format='%.12g', lineterminator='\n'); print(q.to_string(index=False))
            if len(c) and lacking():
                print('no figure: %s (ephemeris-nav doctor says what to install)' % lacking())
            elif len(c):
                f = subprocess.run(['Rscript', os.path.join(HERE, 'r', 'figures', 'draw_collapse.R'), a.out], capture_output=True, text=True, encoding='utf-8', errors='replace'); sys.stdout.write(f.stdout)
                if f.returncode:
                    sys.stderr.write(f.stderr[-3000:]); sys.exit(1)
        else:
            d = W.query(a.store, a.table, only, a.metric, a.all_versions) if a.action == 'query' else W.reference(a.store, a.dataset)
            if a.out:
                d.to_csv(a.out, index=False, float_format='%.17g', lineterminator='\n'); print('%d rows: %s' % (len(d), a.out))
            else:
                print(d.head(40).to_string(index=False)); print('%d rows' % len(d))
        sys.exit(0)
    if a.cmd == 'figures' and lacking():
        print('%s; see ephemeris-nav doctor' % lacking()); sys.exit(1)
    if a.cmd == 'figures':
        say_undrawn(draw_figures(a.bundle)); sys.exit(0)
    if a.cmd == 'finish':
        out = a.bundle; a.no_figures = False
    if not a.no_figures and lacking():
        print('no figures: %s (ephemeris-nav doctor says what to install)' % lacking()); a.no_figures = True
    if a.cmd != 'finish':
        out = bundle.build(a.dataset, a.out, spec, a.profile, with_twin=not a.no_twin, say=lambda t: print(t, flush=True))
    bad = []
    if not a.no_figures:
        print('drawing the figures', flush=True); bad = draw_figures(out)
    n = bundle.finalize(out, spec)
    print('bundle written: %s (%d files)' % (out, n)); say_undrawn(bad)


if __name__ == '__main__':
    main()
