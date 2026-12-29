"""Geometry of positions with z (n_dim: 3). Every definition is in spec/three_dimensions.yaml; r/ephemerisnav/R/space.R and
julia/EphemerisNav/src/space.jl hold the same definitions (conformance); the two
lengths at rest that belong to the noise pass are here only. Nothing here runs for a data set in the plane."""
import math

import numpy as np

NAN = float('nan')
BALL, LATTICE3 = 2.0, 0.25         # radius of the visited ball and side of the lattice that measures it
FLAT = 1e-9                        # a length at or below this share of the extent of the points counts as zero
PLANE_ONLY = ('n2.convex_hull_perimeter', 'n2.explored_area_rate', 'n15.hull_perimeter_ratio')      # no counterpart in space
MAX_CAP = 60                       # up to this many directions the largest empty cap is searched among all their triples


def n_dim(ds):
    return 3 if ds['acq'].get('n_dim') == 3 else 2


def axes(ds):
    """The coordinate columns of a data set."""
    return ['x', 'y', 'z'] if n_dim(ds) == 3 else ['x', 'y']


def norm(v):
    """Length of the vectors in the rows of v, in the plane or in space."""
    v = np.asarray(v, float)
    return np.hypot(v[..., 0], v[..., 1]) if v.shape[-1] == 2 else np.sqrt(v[..., 0] ** 2 + v[..., 1] ** 2 + v[..., 2] ** 2)


def cross(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.stack([a[..., 1] * b[..., 2] - a[..., 2] * b[..., 1], a[..., 2] * b[..., 0] - a[..., 0] * b[..., 2], a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]], axis=-1)


def dot(a, b):
    return a[..., 0] * b[..., 0] + a[..., 1] * b[..., 1] + a[..., 2] * b[..., 2]


def angle(a, b):
    """Angle between two vectors, 0 to pi; a reversal within 1e-9 is pi and a parallel pair within 1e-9 is 0."""
    w = math.atan2(float(norm(cross(a, b))), float(dot(a, b)))
    return math.pi if math.pi - w < 1e-9 else (0.0 if w < 1e-9 else w)


def torsion(a, b, c):
    """Signed angle between the plane of a, b and the plane of b, c; missing when three steps do not span two planes."""
    n1, n2 = cross(a, b), cross(b, c); la, lb, lc = float(norm(a)), float(norm(b)), float(norm(c))
    if float(norm(n1)) <= FLAT * la * lb or float(norm(n2)) <= FLAT * lb * lc:
        return NAN
    w = math.atan2(lb * float(dot(a, n2)), float(dot(n1, n2)))
    return math.pi if math.pi - abs(w) < 1e-9 else (0.0 if abs(w) < 1e-9 else w)


def handedness(acq):
    """1 when the recorded axes are right-handed, -1 when left-handed. x to the right and y down, as in an image, are completed by z into
    the sample; z_orientation (into_sample or out_of_sample) says how z was recorded and is read as right-handed when it is not declared."""
    z = acq.get('z_orientation')
    if z is None:
        return 1.0
    return 1.0 if (acq.get('axis_orientation') == 'y_down') == (z == 'into_sample') else -1.0


# ------------------------------------------------------------------ convex hull
def planar_hull(p):
    """Area and vertices of the convex hull of points in a plane (monotone chain); collinear points have none."""
    p = sorted(set((float(a), float(b)) for a, b in p)); out = []
    cr = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    for seq in (p, p[::-1]):
        h = []
        for q in seq:
            while len(h) >= 2 and cr(h[-2], h[-1], q) <= 0:
                h.pop()
            h.append(q)
        out += h[:-1]
    return abs(sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(out, out[1:] + out[:1]))) / 2.0 if len(out) > 2 else 0.0


def hull3(points):
    """Convex hull in space: dict of area (of its surface; a flat hull counts both faces), volume, and the outward unit normals N and
    offsets c of its faces (N . x <= c inside; None for a flat hull). Incremental: from a tetrahedron of extreme points, each point outside
    replaces the faces it sees by a fan on their outline. A point within FLAT of a face, relative to the extent, does not see it."""
    P = np.unique(np.asarray(points, float), axis=0); none = dict(area=0.0, volume=0.0, N=None, c=None)      # sorted by x, then y, then z
    if len(P) < 3:
        return none
    o = P[0]; Q = P - o; d = norm(Q); i1 = int(np.argmax(d)); ext = float(d[i1]); tol = FLAT * ext
    e1 = Q[i1] / ext; w = Q - np.outer(dot(Q, e1), e1); r = norm(w); i2 = int(np.argmax(r))
    if float(r[i2]) <= tol:
        return none
    e2 = w[i2] / r[i2]; n = cross(e1, e2); h = dot(Q, n); i3 = int(np.argmax(np.abs(h)))
    if abs(float(h[i3])) <= tol:
        return dict(none, area=2.0 * planar_hull(np.column_stack([dot(Q, e1), dot(Q, e2)])))
    mid = (Q[0] + Q[i1] + Q[i2] + Q[i3]) / 4.0; F, N, C = [], [], []

    def face(a, b, c):
        m = cross(Q[b] - Q[a], Q[c] - Q[a]); l = float(norm(m))
        if l <= 1e-3 * tol * ext:                   # three points in a line: no normal of its own, taken from the inside point
            m = np.zeros(3); l = 1.0
        m = m / l; F.append((a, b, c)); N.append(m); C.append(float(dot(m, Q[a])))
    for a, b, c in ((0, i1, i2), (0, i1, i3), (0, i2, i3), (i1, i2, i3)):
        m = cross(Q[b] - Q[a], Q[c] - Q[a])
        face(a, b, c) if float(dot(m, Q[a] - mid)) > 0 else face(a, c, b)
    F, N, C = list(F), list(N), list(C); left = np.ones(len(Q), bool); left[[0, i1, i2, i3]] = False
    An, Ac = np.array(N), np.array(C)
    while True:
        S = Q[left] @ An.T - Ac                     # the points still outside, and by how much
        at = np.flatnonzero(left); out = S.max(axis=1) > tol if len(at) else np.zeros(0, bool)
        left[at[~out]] = False
        if not out.any():
            break
        k = int(at[int(np.argmax(np.where(out, S.max(axis=1), -1.0)))]); left[k] = False                # the farthest one next
        see = An @ Q[k] - Ac > tol; edges = {}
        for j in np.flatnonzero(see):
            a, b, c = F[j]
            for e in ((a, b), (b, c), (c, a)):
                edges[e] = True
        rim = [e for e in edges if (e[1], e[0]) not in edges]
        keep = [j for j in range(len(F)) if not see[j]]; F, N, C = [F[j] for j in keep], [N[j] for j in keep], [C[j] for j in keep]
        for a, b in rim:
            face(a, b, k)
        An, Ac = np.array(N), np.array(C)
    area = vol = 0.0
    for a, b, c in F:
        m = cross(Q[b] - Q[a], Q[c] - Q[a]); area += float(norm(m)) / 2.0; vol += float(dot(Q[a] - mid, m)) / 6.0
    ok = norm(An) > 0.5
    return dict(area=area, volume=abs(vol), N=An[ok], c=Ac[ok] + An[ok] @ o)


# ------------------------------------------------------------------ directions
def largest_empty_cap(U):
    """Angular radius of the largest cap of the sphere that holds none of the unit vectors in the rows of U."""
    U = np.unique(np.round(np.asarray(U, float), 12), axis=0); n = len(U)
    if n == 1:
        return math.pi
    i, j = np.triu_indices(n, 1); C = [-(U[i] + U[j])]
    if n <= MAX_CAP:
        for a in range(n - 2):
            b, c = np.triu_indices(n - a - 1, 1); m = cross(U[a + 1 + b] - U[a], U[a + 1 + c] - U[a]); C += [m, -m]
    C = np.vstack(C); l = norm(C); C = C[l > 1e-9] / l[l > 1e-9][:, None]
    if not len(C):                                  # two opposite directions: any point of the circle between them
        return math.pi / 2
    return float(np.arccos(np.clip((C @ U.T).max(axis=1).min(), -1.0, 1.0)))


def octant(az, el):
    """Sector 0 to 7 of the sphere: the quadrant of the azimuth, and 4 more above the plane. A direction on an edge goes to the upper sector."""
    az, el = np.asarray(az, float), np.asarray(el, float)
    return ((np.mod(az, 2 * math.pi) + 1e-9) / (math.pi / 2)).astype(int) % 4 + 4 * (np.sin(el) >= -1e-9).astype(int)


def langevin(k):
    """Mean cosine of a von Mises-Fisher distribution of concentration k."""
    return k / 3.0 if k < 1e-4 else 1.0 / math.tanh(k) - 1.0 / k


def vmf_kappa(m):
    """Concentration of a von Mises-Fisher distribution whose mean cosine is m: 0 when m is not positive, missing when m is 1."""
    if m >= 1 - 1e-9:
        return NAN
    if m <= 1e-9:
        return 0.0
    lo, hi = 1e-9, 1.0 / (1.0 - m) + 1.0
    for _ in range(200):
        k = 0.5 * (lo + hi)
        lo, hi = (k, hi) if langevin(k) < m else (lo, k)
    return 0.5 * (lo + hi)


# ------------------------------------------------------------------ paths
def explored_volume(p):
    """Volume of the union of balls of radius BALL about the positions, by counting the centres of a lattice of side LATTICE3."""
    k = int(math.ceil(BALL / LATTICE3)) + 1; o = np.arange(-k, k + 1); out = []
    for x, y, z in np.unique(p, axis=0):
        i, j, l = math.floor(x / LATTICE3), math.floor(y / LATTICE3), math.floor(z / LATTICE3)
        dx, dy, dz = (i + o + 0.5) * LATTICE3 - x, (j + o + 0.5) * LATTICE3 - y, (l + o + 0.5) * LATTICE3 - z
        I, J, K = np.nonzero(dx[:, None, None] ** 2 + dy[None, :, None] ** 2 + dz[None, None, :] ** 2 <= BALL ** 2 + 1e-9)
        out.append(((i + o[I] + 65536) * 131072 + (j + o[J] + 65536)) * 131072 + (l + o[K] + 65536))      # below 2^53: exact in every language
    return len(np.unique(np.concatenate(out))) * LATTICE3 ** 3


def gyration_anisotropy(p):
    """1 - 3 (l1 l2 + l2 l3 + l3 l1) / (l1 + l2 + l3)^2 from the traces of the gyration tensor and of its square."""
    c = p - p.mean(axis=0); S = c.T @ c / len(c); t = float(np.trace(S))
    return (3.0 * float((S * S).sum()) - t * t) / (2.0 * t * t) if t > 1e-18 else NAN


def hull_ratios(h, s2, n):
    """Surface and volume of a hull over their expectations for n isotropic Gaussian steps of variance s2 per axis."""
    k = np.arange(1, n + 1); q = k ** -0.5; a = v = 0.0
    c2 = np.zeros(n + 1)                            # sums of (i j)^-1/2 over i + j = m
    for m in range(2, n + 1):
        c2[m] = float((q[:m - 1] * q[:m - 1][::-1]).sum())
    a = float(c2.sum()); Q = np.concatenate([[0.0], np.cumsum(q)])
    v = float(sum(c2[m] * Q[n - m] for m in range(2, n)))
    return h['area'] / (2.0 * s2 * a) if a > 0 else NAN, h['volume'] / (s2 ** 1.5 * 2.0 * math.sqrt(2.0 / math.pi) / 6.0 * v) if v > 0 else NAN


def winding(R, idx):
    """Turns of the radius vectors R[i] to R[i + 1], i in idx, about the axis of their mean angular momentum; missing without an axis."""
    M = cross(R[idx], R[idx + 1]).sum(axis=0); l = float(norm(M))
    if l <= 1e-9:
        return NAN
    w = M / l; t = 0.0
    for i in idx:
        a, b = R[i] - dot(R[i], w) * w, R[i + 1] - dot(R[i + 1], w) * w
        if float(norm(a)) > 1e-9 and float(norm(b)) > 1e-9:
            t += math.atan2(float(dot(w, cross(a, b))), float(dot(a, b)))
    return t / (2 * math.pi)


def chirality(R, idx):
    """Right-handed and left-handed triples of successive radius vectors, by the sign of r[i] . (r[i+1] x r[i+2])."""
    pos = neg = 0; follow = set(int(i) for i in idx)
    for i in idx:
        if int(i) + 1 in follow:
            v = float(dot(R[i], cross(R[i + 1], R[i + 2]))); s = 1e-9 * float(norm(R[i]) * norm(R[i + 1]) * norm(R[i + 2]))
            pos += v > s; neg += v < -s
    return pos, neg


def solve3(A, b):
    """x of A x = b for a symmetric 3 x 3 matrix by cofactors; None when its determinant is below 1e-9 of the product of its diagonal."""
    c0, c1, c2 = cross(A[1], A[2]), cross(A[2], A[0]), cross(A[0], A[1]); d = float(dot(A[0], c0)); s = A[0][0] * A[1][1] * A[2][2]
    if not (min(A[0][0], A[1][1], A[2][2]) > 1e-18 and d > 1e-9 * s):
        return None
    return (c0 * b[0] + c1 * b[1] + c2 * b[2]) / d


# ------------------------------------------------------------------ marking error
def rest_factor(s, c, t):
    """Length along direction cosine t of an error of SD s per axis in the plane and c along z."""
    return np.sqrt(s * s + (c * c - s * s) * t * t)


def mean_rest_step(s, c):
    """Mean length of a normal vector of SD s, s and c along the three axes."""
    if s == 0 or c == 0 or abs(c - s) < 1e-6 * max(s, c):
        h = c / 2 if s == 0 else (math.pi * s / 4 if c == 0 else (2 * s + c) / 3)
    else:
        q = math.sqrt(abs(c * c - s * s)); h = 0.5 * (c + s * s / q * (math.asinh(q / s) if c > s else math.asin(q / s)))
    return 2 * math.sqrt(2 / math.pi) * h


def rest_quantile(s, c, alpha):
    """Length that a normal vector of SD s, s and c exceeds with probability alpha (bisection on a Gauss-Legendre average)."""
    if max(s, c) == 0:
        return 0.0
    t, w = np.polynomial.legendre.leggauss(200); t, w = (t + 1) / 2, w / 2; h = np.maximum(rest_factor(s, c, t), 1e-300)

    def tail(x):
        z = x / h; return float((w * np.array([math.erfc(v / math.sqrt(2)) + math.sqrt(2 / math.pi) * v * math.exp(-min(v * v / 2, 700.0)) for v in z])).sum())
    lo, hi = 0.0, 10.0 * max(s, c)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if tail(m) > alpha else (lo, m)
    return 0.5 * (lo + hi)
