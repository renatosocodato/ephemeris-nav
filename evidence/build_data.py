"""The two public data sets, from the files of their archives to the tables used here.

    python3 evidence/build_data.py <directory with the downloaded files>

It is needed only to check or rebuild evidence/data: the tables are already there. The addresses of the archives are in evidence/README.md
and the checksums of the files below; nothing is downloaded by this script. It needs xlrd (for the .xls files).
"""
import hashlib
import os
import re
import sys
import zipfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = {'cell trajectories data.xls': '3372d1b03036917f30f5d75aac307bc2', 'summary directedness angle.xls': 'ba5c5d4f20a430cd5b9362bbc2e0b9ef',
           'CellTracksColab_result.zip': '65885648b507bb385c61287e6691f982'}
PER_MOVIE = 20          # tracks kept per movie of the filopodia
MIN_SPOTS = 10


def find(folder):
    """The three source files under a folder, each with the checksum its archive publishes."""
    out = {}
    for base, _, names in os.walk(folder):
        for n in names:
            if n in SOURCES:
                h = hashlib.md5()
                with open(os.path.join(base, n), 'rb') as f:
                    for b in iter(lambda: f.read(1 << 22), b''):
                        h.update(b)
                if h.hexdigest() != SOURCES[n]:
                    raise SystemExit('%s: the checksum differs from the published one' % n)
                out[n] = os.path.join(base, n)
    lacking = sorted(set(SOURCES) - set(out))
    if lacking:
        raise SystemExit('not found: ' + ', '.join(lacking))
    return out


def experiment(title):
    """Genotype, field, substrate and date of one block of columns, from its title."""
    d, m, y = (int(v) for v in re.search(r'(\d+)-(\d+)-(\d+)\s*$', title).groups())
    if (d, m, y) == (25, 3, 10):        # one title says 25-3-10; the authors' summary has no such date and gives this value under 25-2-10
        m = 2
    return dict(genotype='wt' if title.startswith('wt') else 'pax6', field='field' if '250' in title else 'no field',
                substrate='grooves' if 'grooves' in title else 'flat', date='20%02d-%02d-%02d' % (y, m, d))


def electric_field(files, out):
    import xlrd
    s = xlrd.open_workbook(files['cell trajectories data.xls']).sheet_by_index(0)
    rows, subj = [], []
    for c in range(s.ncols):
        title = str(s.cell_value(0, c)).strip()
        if not title:
            continue
        k = next(j for j in range(c, c + 3) if s.cell_value(1, j) == 'X')
        e = experiment(title)
        name = '%s_%s_%s_%s' % (e['genotype'], e['field'].replace(' ', ''), e['substrate'], e['date'])
        subj.append(dict(subject=name, group='%s, %s, %s' % (e['genotype'], e['substrate'], e['field']), **e))
        cell = 0
        for r in range(2, s.nrows):
            x, y, f = (s.cell_value(r, k + j) for j in range(3))
            if f == '':
                continue
            cell += f == 1
            rows.append((name, 'C%03d' % cell, int(f), x, y))
    M = pd.DataFrame(rows, columns=['experiment', 'cell', 'frame', 'x_um', 'y_um'])
    M.to_csv(os.path.join(out, 'marks.csv.gz'), index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    order = {'wt': 0, 'pax6': 1, 'flat': 0, 'grooves': 1, 'no field': 0, 'field': 1}
    S = pd.DataFrame(subj)
    S = S.iloc[sorted(range(len(S)), key=lambda i: tuple(order[S[c][i]] for c in ('genotype', 'substrate', 'field')) + (S['date'][i],))]
    S.to_csv(os.path.join(out, 'experiments.csv'), index=False, lineterminator='\n')
    # the authors' own summary: directedness and orientation angle of each experiment
    p = xlrd.open_workbook(files['summary directedness angle.xls']).sheet_by_index(0)
    pub = []
    for r in range(p.nrows):
        for c in range(p.ncols):
            if str(p.cell_value(r, c)).strip() != 'directedness =':
                continue
            up = [str(p.cell_value(q, c)).strip() for q in range(r, -1, -1)]
            sub = next(v for v in up if v in ('2um', '2um grooves', 'flat quartz'))
            a = next(q for q in range(r, p.nrows) if str(p.cell_value(q, c)).strip() == 'angle =')
            block = [str(p.cell_value(q, j)) for q in range(r, -1, -1) for j in range(max(0, c - 2), min(p.ncols, c + 2))]
            wt = not any('Pax6' in str(p.cell_value(q, j)) for q in range(r) for j in range(p.ncols))
            on = next(b for b in block if 'EF' in b or '250' in b)
            day = next(b for b in block if re.search(r'\d+-\d+-\d+', b)) if not wt else ('exp 2-3-10', 'exp 25-2-10', 'exp 9-3-10')[c // 5]
            e = experiment(day.strip())
            pub.append(dict(genotype='wt' if wt else 'pax6', field='field' if '250' in on else 'no field', substrate='flat' if 'flat' in sub else 'grooves',
                            date=e['date'], directedness=p.cell_value(r + 1, c), orientation_angle_deg=p.cell_value(a + 1, c)))
    pd.DataFrame(pub).to_csv(os.path.join(out, 'published_summary.csv'), index=False, lineterminator='\n')
    return len(M), len(pub)


def filopodia(files, out):
    """Up to PER_MOVIE tracks of each movie, chosen by the hash of their identifier, with the values their authors published for them."""
    z = zipfile.ZipFile(files['CellTracksColab_result.zip']); P = 'CellTracksColab_result/'
    T = pd.read_csv(z.open(P + 'merged_Tracks.csv'), low_memory=False)
    T = T[T['NUMBER_SPOTS'] >= MIN_SPOTS].copy()
    T['h'] = [hashlib.sha256(v.encode()).hexdigest() for v in T['Unique_ID']]
    T = T.sort_values(['File_name', 'h'], kind='stable').groupby('File_name', sort=True).head(PER_MOVIE)
    S = pd.read_csv(z.open(P + 'merged_Spots.csv'), usecols=['Unique_ID', 'FRAME', 'POSITION_X', 'POSITION_Y', 'POSITION_T'])
    S = S[S['Unique_ID'].isin(T['Unique_ID'])]
    movies = {f: 'M%03d' % (i + 1) for i, f in enumerate(sorted(T['File_name'].unique()))}
    T['movie'] = T['File_name'].map(movies); T['track'] = ['%s_T%05d' % (m, i) for m, i in zip(T['movie'], T['TRACK_ID'])]
    S = S.merge(T[['Unique_ID', 'movie', 'track']], on='Unique_ID').sort_values(['track', 'FRAME'], kind='stable')
    late = S[S['FRAME'] > 0]
    dt = (late['POSITION_T'] / late['FRAME']).groupby(late['movie']).agg(['min', 'max'])
    if ((dt['max'] - dt['min']) > 1e-9).any():
        raise SystemExit('a movie without a constant frame interval')
    V = T.groupby('movie').agg(file=('File_name', 'first'), construct=('Condition', 'first'), repeat=('experiment_nb', 'first')).reset_index()
    V['frame_interval_s'] = V['movie'].map(dt['min'])
    V.to_csv(os.path.join(out, 'movies.csv'), index=False, lineterminator='\n')
    gz = dict(index=False, lineterminator='\n', compression={'method': 'gzip', 'mtime': 0})
    S.rename(columns={'FRAME': 'frame', 'POSITION_X': 'x_um', 'POSITION_Y': 'y_um'})[['movie', 'track', 'frame', 'x_um', 'y_um']].to_csv(os.path.join(out, 'spots.csv.gz'), **gz)
    keep = ['NUMBER_SPOTS', 'NUMBER_GAPS', 'TRACK_DISPLACEMENT', 'MAX_DISTANCE_TRAVELED', 'CONFINEMENT_RATIO', 'MEAN_STRAIGHT_LINE_SPEED', 'LINEARITY_OF_FORWARD_PROGRESSION',
            'MEAN_DIRECTIONAL_CHANGE_RATE', 'Track Duration', 'Mean Speed', 'Median Speed', 'Max Speed', 'Min Speed', 'Speed Standard Deviation', 'Total Distance Traveled',
            'Directionality', 'Tortuosity', 'Total Turning Angle', 'Spatial Coverage']
    T.sort_values('track', kind='stable')[['movie', 'track'] + keep].to_csv(os.path.join(out, 'published_metrics.csv.gz'), **gz)
    return len(S), len(T)


if __name__ == '__main__':
    F = find(sys.argv[1])
    D = os.path.join(HERE, 'data')
    print('electric field: %d marks, %d published values' % electric_field(F, os.path.join(D, 'electric_field')))
    print('filopodia: %d spots, %d tracks' % filopodia(F, os.path.join(D, 'filopodia')))
