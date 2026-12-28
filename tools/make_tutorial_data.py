#!/usr/bin/env python3
"""Write the files of the tutorials (examples/tutorial) from the demonstration data set: four subjects, two cells each, as the long table a
person would hand over (one row per mark), and nothing else. data_kind: in_silico. causal_use: demonstration only, as examples/demo_dataset.
Usage: python3 tools/make_tutorial_data.py"""
import os
import pandas as pd
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D = os.path.join(HERE, 'examples', 'demo_dataset'); OUT = os.path.join(HERE, 'examples', 'tutorial')


def main():
    o = pd.read_csv(os.path.join(D, 'observations.csv'), keep_default_na=False); t = pd.read_csv(os.path.join(D, 'tracks.csv'), keep_default_na=False).set_index('track_id')
    o['label'] = o['track_id'].map(t['label_original']); o = o[o['subject_id'].isin(['S1', 'S2', 'S4', 'S5'])]; les = o[o['unit_id'] == '']; rows = []
    for (s, u), g in o[o['unit_id'] != ''].groupby(['subject_id', 'unit_id'], sort=False):
        if u.endswith(('_C1', '_C2')):
            for d in (g, les[les['subject_id'] == s]):      # the lesion is marked in every cell of its subject, as in the workbooks
                rows.append(pd.DataFrame(dict(animal=s, cell=u.split('_')[1].replace('C', 'Cell'), point=d['label'], frame=d['frame'], x_um=d['x'].astype(float).round(3), y_um=d['y'].astype(float).round(3))))
    os.makedirs(OUT, exist_ok=True); m = pd.concat(rows); m.to_csv(os.path.join(OUT, 'marks.csv'), index=False, lineterminator='\n'); print('%d marks: %s' % (len(m), os.path.relpath(OUT, HERE)))


if __name__ == '__main__':
    main()
