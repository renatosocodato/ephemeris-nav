#!/usr/bin/env python3
"""The laws written on the cards, each tested against a simulation or a numerical solution written here, without the engines.

A citation says where a law comes from; this says that the law, as transcribed on the card, is right under its stated conditions. Fixed seed;
a simulated value must lie within five standard errors of the law. Needs numpy and scipy. About ten seconds."""
import math
import sys

import numpy as np
from scipy import special as sp, stats
from scipy.linalg import eigh_tridiagonal

R = np.random.default_rng(20261223); fail = []; done = set()


def ok(cards, name, good, detail=''):
    done.update(cards.split()); print('  %-104s %s' % (name, 'ok' if good else 'FAIL') + ('  ' + detail if detail else ''))
    if not good:
        fail.append(name)


def near(cards, name, sample, law):
    x = np.asarray(sample, float); m, e = x.mean(), x.std(ddof=1) / math.sqrt(len(x)); ok(cards, name, abs(m - law) <= 5 * e, 'law %.5g, simulated %.5g (SE %.1g)' % (law, m, e))


def walks(M, n):
    return np.concatenate([np.zeros((M, 1)), np.cumsum(R.normal(size=(M, n)), axis=1)], axis=1)


def hull(p):
    p = p[np.lexsort((p[:, 1], p[:, 0]))]

    def half(q):
        h = []
        for a in q:
            while len(h) > 1 and (h[-1][0] - h[-2][0]) * (a[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (a[0] - h[-2][0]) <= 0:
                h.pop()
            h.append(a)
        return h
    q = np.array(half(p)[:-1] + half(p[::-1])[:-1]); z = np.roll(q, -1, 0); return np.hypot(*(z - q).T).sum(), 0.5 * (q[:, 0] * z[:, 1] - z[:, 0] * q[:, 1]).sum()


def main():
    print('laws of the cards')
    d = np.hypot(*(R.normal(size=(2, 200000)) * 0.3 * math.sqrt(2))); near('n0.speed_noise_floor', 'mean apparent step of a still point, sigma * sqrt(pi)', d, 0.3 * math.sqrt(math.pi))
    near('n0.min_detectable_displacement', 'share of apparent steps above 2 sigma sqrt(-ln 0.05), 5%', d > 2 * 0.3 * math.sqrt(-math.log(0.05)), 0.05)
    n = 400; ph = R.vonmises(0, 1.5, (4000, n)); L = R.gamma(4, 0.25, (4000, n)); th = np.cumsum(ph, 1); E = (L * np.cos(th)).sum(1) ** 2 + (L * np.sin(th)).sum(1) ** 2
    c = sp.i1(1.5) / sp.i0(1.5); near('n2.sinuosity', 'correlated random walk: E[R^2] / path = 4 / S^2 with the S of the card (400 steps, end term added)', E / n, (1 + c) / (1 - c) + 0.25 - 2 * c * (1 - c ** n) / (n * (1 - c) ** 2))
    iv = R.exponential(size=(200000, 8)); r2 = iv.var(1) / iv.mean(1) ** 2; near('n3.burstiness', 'eight random intervals: E[r^2] = (n - 1) / (n + 1), the zero of the finite-n form, n the number of intervals', r2, 7 / 9)
    P, dt, N = 3.0, 0.05, 200; a = math.exp(-dt / P); v = np.empty((4000, N + 1, 2)); v[:, 0] = R.normal(size=(4000, 2)) / math.sqrt(2)
    for i in range(N):
        v[:, i + 1] = a * v[:, i] + math.sqrt((1 - a * a) / 2) * R.normal(size=(4000, 2))
    x = ((v[:, 1:] + v[:, :-1]) * dt / 2).sum(1); near('n5.persistence_time', 'persistent walk: MSD = 2 S^2 P (t - P (1 - exp(-t / P)))', (x ** 2).sum(1), 2 * P * (10 - P * (1 - math.exp(-10 / P))))
    g = (R.normal(size=(2, 400000)) ** 2).sum(0); near('n5.non_gaussian_parameter', 'Gaussian steps in two dimensions: <r^4> / (2 <r^2>^2) = 1', g ** 2 / 8, 1.0)
    q = [2 * (2 * p - 1) ** 2 for p in (0.55, 0.7, 0.9)]; s = [(2 * p - 1) * math.log(p / (1 - p)) for p in (0.55, 0.7, 0.9)]
    ok('n7.entropy_production_bound', 'continuous-time biased hopping: 2 J^2 / Var stays below the exact entropy production, close to it near balance', all(a <= b for a, b in zip(q, s)) and q[0] / s[0] > 0.98, 'share reached %s' % ', '.join('%.2f' % (a / b) for a, b in zip(q, s)))
    U = np.array([[0.6, 0.3], [-0.4, 0.5]]); C = [np.linalg.matrix_power(U, k)[0, 0] for k in range(8)]; H = []      # a velocity coupled to a hidden variable, equal-time correlation the identity
    for k in range(6):
        H.append((C[k + 1] - sum(H[j] * C[k - j] for j in range(k))) / C[0])
    ok('n7.memory_kernel', 'a velocity coupled to one hidden variable: the recursion returns its exact memory, b d^(k-1) c', np.allclose(H, [0.6] + [0.3 * 0.5 ** (k - 1) * -0.4 for k in range(1, 6)], atol=1e-12))
    e = 0.2; z = R.normal(size=(300000, 3)) * e; u = np.diff(z, axis=1); near('n7.memory_kernel', 'marking error adds 2 sigma^2 per axis to lag 0 of the step products', u[:, 0] ** 2, 2 * e * e); near('n7.memory_kernel', 'and takes sigma^2 per axis from lag 1', u[:, 0] * u[:, 1], -e * e)
    X = np.zeros(4000); Z = []; f = lambda y: -0.05 * (y - 2)
    for i in range(300):
        nw = X + f(X) * 1.0 + 0.3 * R.normal(size=4000); Z.append((X, nw - X)); X = nw
    b = np.polyfit(np.concatenate([a for a, _ in Z[50:]]), np.concatenate([b for _, b in Z[50:]]), 1); ok('n7.force_law', 'the mean step given the position returns the drift that made the walk', abs(b[0] + 0.05) < 1e-3 and abs(b[1] - 0.1) < 2e-3, 'slope %.4f, intercept %.4f' % tuple(b))
    k = R.poisson(30, 200000) * 2.7; near('n8.advance_quantum', 'one-way stepper: 2 D / v = Var / mean is the step', (k - 81) ** 2 / 81, 2.7)
    kT, dl, kon, kof = 4.1, 2.7, 11.6, 1.4; vel = lambda F, C: dl * (kon * C * math.exp(-F * dl / kT) - kof); Fs = kT / dl * math.log(10 / (kof / kon)); ok('n17.stall_force n8.ratchet_load', 'the ratchet velocity is zero at the stall force and falls by e for each kT / delta', abs(vel(Fs, 10)) < 1e-9 and abs((vel(kT / dl, 10) + dl * kof) * math.e - (vel(0, 10) + dl * kof)) < 1e-9, 'kT / delta %.2f pN' % (kT / dl))
    ok('n8.implied_monomer_concentration n8.subunit_addition_rate n8.atp_per_length', 'the concentration read back from the free velocity is the one put in', abs((vel(0, 7.0) / dl + kof) / kon - 7) < 1e-12 and abs(1000 / 2.7 - 370.4) < 0.1)
    r = np.linspace(0.2, 6, 300001); en = lambda f: math.pi * 1.3 / r + 2 * math.pi * r * 0.7 - f; f0 = en(0).min(); ok('n17.membrane_tension_load', 'least energy per length of a membrane tube: 2 pi sqrt(2 kappa sigma)', abs(f0 - 2 * math.pi * math.sqrt(2 * 1.3 * 0.7)) < 1e-6)
    m = 4000; h = 1 / m; di = np.full(m, 2.0); di[-1] = 1.0; w0 = eigh_tridiagonal(di, -np.ones(m - 1), select='i', select_range=(0, 0))[0][0] / h ** 2      # rod clamped at the base, free at the tip: slope 0 and moment 0
    ok('n17.buckling_length', 'clamped rod with a free tip buckles at pi^2 / 4 (units of k T L_p / L^2): prefactor pi / 2 of the length', abs(math.sqrt(w0) - math.pi / 2) < 1e-3)
    D, be, Ln = 2.0, 0.4, 30.0; y = np.linalg.solve([[1, 0], [-D / Ln, D / Ln + be]], [1, 0]); ok('n17.speed_length_law', 'steady diffusion along a process that consumes at its tip: supply falls as Lambda / (L + Lambda)', abs(y[1] - (D / be) / (Ln + D / be)) < 1e-12)
    vg, vs, fc, fr = 1.0, 1.5, 0.3, 0.2; T = 3000.0; pos = []
    for _ in range(600):
        g = R.exponential(1 / fc, 700); s_ = R.exponential(1 / fr, 700); t = np.cumsum(np.column_stack([g, s_]).ravel()); i = np.searchsorted(t, T); st = np.column_stack([vg * g, -vs * s_]).ravel(); pos.append((st[:i].sum() + (vg if i % 2 == 0 else -vs) * (T - (t[i - 1] if i else 0))) / T)
    near('n4.catastrophe_frequency n4.rescue_frequency', 'growth and shrinkage with catastrophe and rescue: mean speed (v_g f_r - v_s f_c) / (f_r + f_c)', pos, (vg * fr - vs * fc) / (fr + fc))
    M, D, kd = 1.0, 0.7, 0.2; cf = lambda r, t: M * (4 * math.pi * D * t) ** -1.5 * math.exp(-r * r / (4 * D * t) - kd * t); r, t, h = 1.7, 0.9, 1e-3; lap = ((r + h) * cf(r + h, t) - 2 * r * cf(r, t) + (r - h) * cf(r - h, t)) / (h * h * r); res = (cf(r, t + h) - cf(r, t - h)) / (2 * h) - D * lap + kd * cf(r, t)
    ok('n10.cue_effective_diffusivity', 'the cue profile solves diffusion with clearance', abs(res) < 1e-5 * cf(r, t) * 10)
    ka = 2.3; an = np.linspace(-math.pi, math.pi, 20001)[:-1]; pd = np.exp(ka * np.cos(an)) / (2 * math.pi * sp.i0(ka)); ok('n11.direction_fisher_information', 'von Mises bearing: Fisher information kappa I1 / I0', abs(((ka * np.sin(an)) ** 2 * pd).sum() * (an[1] - an[0]) - ka * sp.i1(ka) / sp.i0(ka)) < 1e-9)
    g0, va = 1.0, 0.8; gx = g0 + math.sqrt(va) * R.normal(size=300000); gy = math.sqrt(va) * R.normal(size=300000); y = g0 * g0 / (4 * va); near('n11.sensing_limit_ratio', 'direction of a gradient read with Gaussian error: mean cosine', gx / np.hypot(gx, gy), math.sqrt(math.pi * y / 2) * math.exp(-y) * (sp.i0(y) + sp.i1(y)))
    n = 50; W = walks(60000, n); mx = np.maximum.accumulate(W, 1); u = np.array([sp.comb(2 * j, j, exact=True) / 4 ** j for j in range(n + 1)])
    near('n15.record_count', '50 symmetric steps: records per side (2n + 1) C(2n, n) / 4^n, the start included', 1 + (np.diff(mx, axis=1) > 0).sum(1), (2 * n + 1) * u[n])
    occ = np.bincount((W[:, 1:] > 0).sum(1), minlength=n + 1) / len(W); law = u * u[::-1]; ok('n15.arcsine_occupation', 'occupation above the start: discrete arcsine law u_k u_(n-k)', stats.chisquare(occ * len(W), law * len(W) / law.sum()).pvalue > 1e-4)
    tm = np.bincount(W.argmax(1), minlength=n + 1) / len(W); ok('n15.time_of_maximum', 'index of the maximum: the same law', stats.chisquare(tm * len(W), law * len(W) / law.sum()).pvalue > 1e-4)
    near('n15.survival_no_return', 'never below nor above the start for n steps: 2 C(2n, n) / 4^n', (W[:, 1:] > 0).all(1) | (W[:, 1:] < 0).all(1), 2 * u[n]); near('n15.maximum_excursion', 'signed maximum: sum k^(-1/2) / sqrt(2 pi)', W.max(1), (np.arange(1, n + 1) ** -0.5).sum() / math.sqrt(2 * math.pi))
    n = 30; Hh = np.array([hull(np.column_stack([a, b])) for a, b in zip(walks(4000, n), walks(4000, n))]); near('n15.hull_perimeter_ratio', 'perimeter of the convex hull of 30 steps', Hh[:, 0], math.sqrt(2 * math.pi) * (np.arange(1, n + 1) ** -0.5).sum()); near('n15.hull_area_ratio', 'area of the convex hull of 30 steps', Hh[:, 1], 0.5 * sum((i * np.arange(1, n - i + 1)) ** -0.5 @ np.ones(n - i) for i in range(1, n)))
    kk, Tr = 0.6, 4.0; t1 = np.linspace(0.05, 20, 40001); best = t1[((t1 + Tr) * (1 + kk * t1) / (kk * t1)).argmin()]; ok('n18.optimal_pause_fraction', 'each pause at a new place: the search is soonest at the share 1 / (1 + sqrt(k T_run))', abs(best / (best + Tr) - 1 / (1 + math.sqrt(kk * Tr))) < 1e-3)
    tm2 = lambda a, b: (a + b) * (100 / (kk * a) + 100 + 100 ** 2 / (3 * b * b)); G = np.geomspace(0.3, 40, 700); Q = tm2(G[:, None], G[None]); i, j = np.unravel_index(Q.argmin(), Q.shape); r = G[j] / (2 * kk * G[i] ** 2); print('    one-dimensional search with both durations free (target 1 in 100): T_run / (2 k T_pause^2) = %.2f at its optimum' % r)
    print('    drift test with the effective sample size: share of p < 0.05 without drift (3000 walks each)')
    rate = {}
    for n in (30, 60, 120):
        for phi in (-0.3, 0.0, 0.3, 0.6):
            x = np.empty((3000, n)); x[:, 0] = R.normal(size=3000)
            for i in range(1, n):
                x[:, i] = phi * x[:, i - 1] + math.sqrt(1 - phi * phi) * R.normal(size=3000)
            y = x - x.mean(1, keepdims=True); r1 = (y[:, 1:] * y[:, :-1]).sum(1) / (y * y).sum(1); ne = np.clip(n * (1 - r1) / (1 + r1), 2, n); s = x.std(1, ddof=1); ad = 2 * stats.t.sf(abs(x.mean(1)) / (s / np.sqrt(ne)), ne - 1); pl = 2 * stats.t.sf(abs(x.mean(1)) / (s / math.sqrt(n)), n - 1); rate[n, phi] = (ad < 0.05).mean(), (pl < 0.05).mean()
        print('      %3d steps: %s' % (n, '; '.join('r %.1f: %.3f (plain t %.3f)' % (p, *rate[n, p]) for p in (-0.3, 0.0, 0.3, 0.6))))
    vr = (1 + 0.6) / (1 - 0.6); near('n15.adjusted_drift_test', 'variance of the mean of a series with lag-1 correlation 0.6: (1 + r) / (1 - r) times s^2 / n (120 steps, end term added)', x.mean(1) ** 2 * 120, vr - 2 * 0.6 * (1 - 0.6 ** 120) / (120 * 0.4 ** 2))
    ok('n15.adjusted_drift_test', 'with positive correlation the test errs far less than the plain t, and stays liberal in short tracks', all(rate[n, p][0] < 0.6 * rate[n, p][1] for n in (60, 120) for p in (0.3, 0.6)) and rate[120, 0.3][0] < 0.08)
    print('laws of the cards: %s, %d cards' % ('passed' if not fail else 'FAILED (%d)' % len(fail), len(done))); return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())
