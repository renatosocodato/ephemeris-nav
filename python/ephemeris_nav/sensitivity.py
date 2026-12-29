"""What the summaries of a data set say about the parameters of each model: python -m ephemeris_nav sensitivity

Reads the simulated draws of reference/sbi (parameters drawn from the prior, summaries of one data set each, at 1 min and marking error 0 or
0.3 um) and writes reference/sensitivity:
spectrum.csv      n14.identifiability_spectrum: eigenvalues of the Fisher information of the summaries at the centre of the prior, the parameters in
                  units of their prior standard deviation; an eigenvalue of 1 means that the data say as much as the prior. Each with the share of
                  every parameter in its direction, and the expected contraction of the variance, value / (1 + value).
indices.csv       n14.sensitivity_indices: first-order and total Sobol indices of every summary, from a polynomial chaos expansion (Legendre
                  polynomials up to total degree 3), as shares of the variance the parameters cause; `caused` is the share they cause at all.
fingerprint.csv   n14.perturbation_fingerprint: shift of every summary, in standard deviations of its scatter between data sets, when one parameter
                  moves by one prior standard deviation from the centre; and the overlap (cosine) of the fingerprints of two parameters.
"""
import itertools
import math
import os

import numpy as np
import pandas as pd

from . import sbi

from .paths import ROOT as HERE, model_dim, reference

REFERENCE = reference(model_dim() == 3); OUT = os.path.join(REFERENCE, 'sensitivity'); DEGREE = 3
LEG = (lambda u: np.ones_like(u), lambda u: math.sqrt(3) * u, lambda u: math.sqrt(5) * (3 * u ** 2 - 1) / 2, lambda u: math.sqrt(7) * (5 * u ** 3 - 3 * u) / 2)
DLEG = (0.0, math.sqrt(3), 0.0, -1.5 * math.sqrt(7))                                                                  # slopes at the centre


def expand(U, X):
    """Least-squares expansion of the summaries X (draws by summaries) in the parameters U scaled to (-1, 1)."""
    p = U.shape[1]; T = [a for a in itertools.product(range(DEGREE + 1), repeat=p) if sum(a) <= DEGREE]; F = np.array([np.prod([LEG[k](U[:, j]) for j, k in enumerate(a)], axis=0) for a in T]).T
    Q = np.linalg.inv(F.T @ F); B = Q @ F.T @ X; E = X - F @ B; S = E.T @ E / (len(X) - len(T)); return T, B, Q, S


def analyse(U, X):
    """Fisher spectrum, Sobol indices and fingerprints; every squared coefficient has the part that scatter alone gives subtracted."""
    T, B, Q, S = expand(U, X); p, m = U.shape[1], X.shape[1]; G = np.zeros((p, len(T)))
    for i, a in enumerate(T):                                                                                          # slope at the centre per prior standard deviation (1 / sqrt(3) on the scale of U)
        for j in range(p):
            G[j, i] = DLEG[a[j]] * np.prod([LEG[k](np.zeros(1))[0] for l, k in enumerate(a) if l != j]) / math.sqrt(3)
    J = G @ B; V = G @ Q @ G.T; s = np.sqrt(np.diag(S)); R = S / np.outer(s, s) + 1e-3 * np.eye(m); W = np.linalg.inv(R); D = J / s; eff = float(np.trace(W @ (S / np.outer(s, s)))); I = D @ W @ D.T - V * eff
    w, A = np.linalg.eigh(I); w, A = w[::-1], A[:, ::-1]; c2 = B ** 2 - np.outer(np.diag(Q), np.diag(S)); on = np.array([[k > 0 for k in a] for a in T]); tot = c2[1:].sum(axis=0)
    first = np.array([c2[on[:, j] & (on.sum(axis=1) == 1)].sum(axis=0) for j in range(p)]) / tot; total = np.array([c2[on[:, j]].sum(axis=0) for j in range(p)]) / tot
    n = np.sqrt((D ** 2).sum(axis=1)); return dict(spectrum=np.maximum(w, 0.0), directions=A ** 2, first=first, total=total, caused=np.clip(tot / (tot + np.diag(S)), 0, 1), shift=D, shift_se=np.sqrt(np.diag(V)), overlap=D @ D.T / np.outer(n, n))


def main():
    os.makedirs(OUT, exist_ok=True); P, N, F = [], [], []; lab = dict(data_kind='in_silico')
    for r, cfg in sorted(sbi.RUNGS.items()):
        d = pd.read_csv(os.path.join(REFERENCE, 'sbi', 'rung%d_reference.csv.gz' % r)); names = list(cfg['prior']); cause = 'conditional on the model: %s, its prior and the design of its simulated data sets' % cfg['name']
        for (dt, sg), z in d.groupby(['frame_interval', 'sigma']):
            U = np.array([2 * (((np.log(z['theta.' + k]) - math.log(a)) / math.log(b / a)) if sc == 'log' else (z['theta.' + k] - a) / (b - a)) - 1 for k, (a, b, sc) in cfg['prior'].items()]).T
            X = z[[c for c in z.columns if c.startswith('s.')]]; X = X.loc[:, X.notna().mean() >= 0.95]; X = X.fillna(X.median()); X = X.clip(X.quantile(0.005), X.quantile(0.995), axis=1); X = X.loc[:, X.nunique() >= 20]; X = X.loc[:, X.std() > 1e-9]; X = (X - X.mean()) / X.std()
            o = analyse(U, X.to_numpy()); key = dict(rung=r, frame_interval=dt, sigma=sg)
            for i, v in enumerate(o['spectrum']):
                P.append(dict(key, metric='n14.identifiability_spectrum', rank=i + 1, value=v, expected_contraction=v / (1 + v), direction='; '.join('%s %.2f' % (n, a) for n, a in zip(names, o['directions'][:, i])), n_summaries=X.shape[1], n_draws=len(X), unit='1', causal_use=cause, **lab))
            for j, n in enumerate(names):
                for i, c in enumerate(X.columns):
                    if o['caused'][i] >= 0.05:
                        N.append(dict(key, metric='n14.sensitivity_indices', summary=c[2:], parameter=n, first_order=o['first'][j, i], total=o['total'][j, i], caused=o['caused'][i], unit='1', causal_use=cause, **lab))
                    F.append(dict(key, metric='n14.perturbation_fingerprint', parameter=n, summary=c[2:], value=o['shift'][j, i], standard_error=o['shift_se'][j], unit='SD', causal_use=cause, **lab))
                for k in range(j + 1, len(names)):
                    F.append(dict(key, metric='n14.perturbation_fingerprint.overlap', parameter=n, summary='with ' + names[k], value=o['overlap'][j, k], standard_error=math.nan, unit='1', causal_use=cause, **lab))
    for n, t in (('spectrum', P), ('indices', N), ('fingerprint', F)):
        pd.DataFrame(t).round(6).to_csv(os.path.join(OUT, n + '.csv'), index=False, lineterminator='\n')
    return pd.DataFrame(P)


if __name__ == '__main__':
    main()
