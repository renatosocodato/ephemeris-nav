"""Where the files that the software reads are: the clone it runs from, or the directory share/ of the installed package."""
import os, shutil, sys

import pandas as pd

PACKAGE = os.path.dirname(os.path.abspath(__file__)); _CLONE = os.path.dirname(os.path.dirname(PACKAGE))
IN_CLONE = all(os.path.exists(os.path.join(_CLONE, *p)) for p in (('pyproject.toml',), ('spec', 'metrics.yaml'), ('python', 'ephemeris_nav', 'paths.py')))
ROOT = _CLONE if IN_CLONE else os.path.join(PACKAGE, 'share')
SHIPPED = os.path.join(ROOT, 'reference')
REFERENCE = os.environ.get('EPHEMERIS_NAV_REFERENCE') or SHIPPED          # tables of recovery and calibration, read by every run


def writable_reference():
    """The directory where the recomputed reference tables go. An installed package is never written to: the variable names a directory of the user,
    which starts as a copy of the shipped tables."""
    if REFERENCE == SHIPPED and not IN_CLONE:
        sys.exit('this command rewrites the reference tables, and those of an installed package are not touched: set EPHEMERIS_NAV_REFERENCE to a directory of yours')
    if not os.path.isdir(REFERENCE):
        shutil.copytree(SHIPPED, REFERENCE)
    return REFERENCE


def write_example(out):
    """The files of the tutorials, with the metadata template, under a directory of the user. Existing files are never replaced."""
    F = [('examples', 'tutorial', 'marks.csv'), ('examples', 'tutorial', 'metadata.yaml'), ('spec', 'acquisition_template.yaml')]
    there = [os.path.join(out, *f) for f in F if os.path.exists(os.path.join(out, *f))]
    if there:
        sys.exit('nothing was written: %s exists' % ', '.join(there))
    for f in F:
        q = os.path.join(out, *f); os.makedirs(os.path.dirname(q), exist_ok=True); shutil.copyfile(os.path.join(ROOT, *f), q)
    return [os.path.join(*f) for f in F]


# pandas 2 reads a decimal number to the nearest double only when asked to; pandas 3 always does, and no longer takes the argument
EXACT = {'float_precision': 'round_trip'} if int(pd.__version__.split('.')[0]) < 3 else {}
# identifiers and names are text, whatever they look like: 009 is not 9
TEXT = dict.fromkeys(('dataset_id', 'subject_id', 'unit_id', 'track_id', 'scope_id', 'reference_track_id', 'event_id', 'exclusion_id', 'target_id', 'group', 'contrast', 'epoch', 'reference',
                      'label_original', 'dataset', 'source_file', 'source_locator'), str)
