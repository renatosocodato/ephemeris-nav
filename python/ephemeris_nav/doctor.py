"""What this machine can run: the Python core, the figures (R), and the engines in R and Julia. Reads only."""
import importlib, os, shutil, subprocess, sys

from . import __version__
from .paths import ROOT as HERE
R_FIGURES = ['ggplot2', 'patchwork', 'scales', 'svglite', 'ragg', 'systemfonts', 'jsonlite', 'yaml', 'ggrepel', 'farver']


def _sh(*cmd):
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=600, encoding='utf-8', errors='replace')
        return r.returncode, (r.stdout + r.stderr).strip()
    except (OSError, subprocess.TimeoutExpired) as e:
        return 1, str(e)


def r_state():
    """Version of R, the packages that are absent, whether Arial is there, whether PDF can be written; None without a working R."""
    if not shutil.which('Rscript'):
        return None
    rc, out = _sh('Rscript', os.path.join(HERE, 'r', 'check_packages.R'), *R_FIGURES, 'nanoparquet')
    f = [x.strip() for x in out.split('@')[-1].split('|')]
    return (f[0], f[1].split(), f[2] == 'TRUE', f[3].startswith('TRUE')) if rc == 0 and len(f) == 4 else None


def check(julia=True):
    """Rows (part, ok, detail, remedy); the part 'core' is the only one that ingest, validate and run --no-figures need."""
    rows = []; v = sys.version_info
    rows.append(('core', v >= (3, 11), 'Python %d.%d.%d' % v[:3], 'install Python 3.11 or later'))
    miss, have = [], []
    for mod, name in (('numpy', 'numpy'), ('scipy', 'scipy'), ('pandas', 'pandas'), ('yaml', 'PyYAML'), ('openpyxl', 'openpyxl'), ('pyarrow', 'pyarrow')):
        try:
            have.append('%s %s' % (name, getattr(importlib.import_module(mod), '__version__', '')))
        except ImportError:
            miss.append(name)
    rows.append(('core', not miss, 'absent: ' + ', '.join(miss) if miss else ', '.join(have), 'python3 -m pip install --upgrade ephemeris-nav; in a clone, python3 -m pip install -e .'))
    st = r_state()
    if st:
        ver, absent, arial, cairo = st; fig = [p for p in absent if p in R_FIGURES]
        rows.append(('figures', not fig, 'R %s; %s' % (ver, 'absent: ' + ', '.join(fig) if fig else 'the packages of the figures'), 'in R: install.packages(c(%s))' % ', '.join('"%s"' % p for p in fig)))
        rows.append(('figures', cairo, 'PDF through cairo', 'on macOS install XQuartz (xquartz.org); on Linux an R built with cairo'))
        rows.append(('figures', arial, 'the font Arial', 'install Arial; without it R draws in another font'))
        rows.append(('engine in R', 'jsonlite' not in absent, 'R and jsonlite' + ('' if 'nanoparquet' not in absent else ' (nanoparquet absent: no Parquet from R)'), 'in R: install.packages(c("jsonlite", "nanoparquet"))'))
    elif shutil.which('Rscript'):
        rows.append(('figures', False, 'Rscript does not run', 'start Rscript in a terminal to see why'))
    else:
        rows.append(('figures', False, 'Rscript not found', 'install R (r-project.org); until then use run --no-figures'))
    if julia:
        if shutil.which('julia'):
            rc, out = _sh('julia', '--startup-file=no', '--project=' + os.path.join(HERE, 'julia', 'EphemerisNav'), '-e', 'using EphemerisNav; print("@", VERSION)')
            rows.append(('engine in Julia', rc == 0, 'Julia %s and the packages of the engine' % out.split('@')[-1] if rc == 0 else 'the engine does not load', "julia --project=" + os.path.join(HERE, 'julia', 'EphemerisNav') + " -e 'using Pkg; Pkg.instantiate()'"))
        else:
            rows.append(('engine in Julia', False, 'julia not found', 'install Julia 1.13 (optional)'))
    return rows


def main(julia=True):
    rows = check(julia); bad = False; print('ephemeris-nav %s\nfiles of the software: %s' % (__version__, HERE))
    for part in dict.fromkeys(r[0] for r in rows):
        rs = [r for r in rows if r[0] == part]; ok = all(r[1] for r in rs); bad |= part == 'core' and not ok
        print('%-16s %s' % (part, 'ready' if ok else 'not ready' + ('' if part == 'core' else ' (optional)')))
        for _, good, detail, remedy in rs:
            print('  %s %s%s' % ('ok     ' if good else 'missing', detail, '' if good else '\n          ' + remedy))
    return 1 if bad else 0
