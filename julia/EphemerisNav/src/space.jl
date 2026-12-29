# Geometry of positions with z (n_dim: 3): port of python/ephemeris_nav/space.py. Every definition is in spec/three_dimensions.yaml
# (conformance). In the plane only len3 runs, as the length of (x, y). A point or a vector is a tuple of three numbers.
const V3 = NTuple{3,Float64}
const SPACE_BALL = 2.0; const SPACE_LATTICE = 0.25      # radius of the visited ball and side of the lattice that measures it
const SPACE_FLAT = 1e-9                                 # a length at or below this share of the extent of the points counts as zero
const PLANE_ONLY = ("n2.convex_hull_perimeter", "n2.explored_area_rate", "n15.hull_perimeter_ratio")      # no counterpart in space
const SPACE_MAX_CAP = 60                                # up to this many directions the largest empty cap is searched among all their triples

in_space(acq) = get(acq, "n_dim", 2) == 3
len3(d3::Bool, a, b, c) = d3 ? sqrt(a^2 + b^2 + c^2) : hypot(a, b)
norm3(a::V3) = sqrt(a[1]^2 + a[2]^2 + a[3]^2)
cross3(a::V3, b::V3) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
dot3(a::V3, b::V3) = a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
mean3(v) = (mean(a[1] for a in v), mean(a[2] for a in v), mean(a[3] for a in v))
sum3(v) = (sum(a[1] for a in v), sum(a[2] for a in v), sum(a[3] for a in v))

"Angle between two vectors, 0 to pi; a reversal within 1e-9 is pi and a parallel pair within 1e-9 is 0."
function angle3(a::V3, b::V3)
    w = atan(norm3(cross3(a, b)), dot3(a, b))
    return pi - w < 1e-9 ? Float64(pi) : (w < 1e-9 ? 0.0 : w)
end

"Signed angle between the plane of a, b and the plane of b, c; missing when three steps do not span two planes."
function torsion3(a::V3, b::V3, c::V3)
    n1 = cross3(a, b); n2 = cross3(b, c); la, lb, lc = norm3(a), norm3(b), norm3(c)
    (norm3(n1) <= SPACE_FLAT * la * lb || norm3(n2) <= SPACE_FLAT * lb * lc) && return NaN
    w = atan(lb * dot3(a, n2), dot3(n1, n2))
    return pi - abs(w) < 1e-9 ? Float64(pi) : (abs(w) < 1e-9 ? 0.0 : w)
end

"1 when the recorded axes are right-handed, -1 when left-handed. x to the right and y down are completed by z into the sample."
function handedness(acq)
    z = get(acq, "z_orientation", nothing)
    return z === nothing || (get(acq, "axis_orientation", nothing) == "y_down") == (z == "into_sample") ? 1.0 : -1.0
end

# ------------------------------------------------------------------ convex hull
"Convex hull in space: area of its surface (a flat hull counts both faces), volume, and the outward unit normals N and offsets c of its
faces (N . x <= c inside; nothing for a flat hull). Incremental, the farthest point next; a point within SPACE_FLAT of a face does not see it."
function hull3(points::Vector{V3})
    P = sort(unique([p .+ 0.0 for p in points])); none = (area=0.0, volume=0.0, N=nothing, c=nothing); length(P) < 3 && return none
    o = P[1]; Q = [p .- o for p in P]; d = norm3.(Q); i1 = argmax(d); ext = d[i1]; tol = SPACE_FLAT * ext
    e1 = Q[i1] ./ ext; w = [q .- dot3(q, e1) .* e1 for q in Q]; r = norm3.(w); i2 = argmax(r); r[i2] <= tol && return none
    e2 = w[i2] ./ r[i2]; n = cross3(e1, e2); h = [abs(dot3(q, n)) for q in Q]; i3 = argmax(h)
    h[i3] <= tol && return merge(none, (area=2.0 * hull([dot3(q, e1) for q in Q], [dot3(q, e2) for q in Q])[1],))
    mid = (Q[1] .+ Q[i1] .+ Q[i2] .+ Q[i3]) ./ 4.0; F = NTuple{3,Int}[]; N = V3[]; C = Float64[]
    function face(a, b, c)
        m = cross3(Q[b] .- Q[a], Q[c] .- Q[a]); l = norm3(m); m = l <= 1e-3 * tol * ext ? (0.0, 0.0, 0.0) : m ./ l      # three points in a line have no normal
        push!(F, (a, b, c)); push!(N, m); push!(C, dot3(m, Q[a]))
    end
    for (a, b, c) in ((1, i1, i2), (1, i1, i3), (1, i2, i3), (i1, i2, i3))
        dot3(cross3(Q[b] .- Q[a], Q[c] .- Q[a]), Q[a] .- mid) > 0 ? face(a, b, c) : face(a, c, b)
    end
    left = [i for i in eachindex(Q) if !(i in (1, i1, i2, i3))]
    while !isempty(left)
        s = [maximum(dot3(Q[i], N[j]) - C[j] for j in eachindex(N)) for i in left]; ok = s .> tol; left = left[ok]; s = s[ok]; isempty(left) && break
        k = left[argmax(s)]; filter!(!=(k), left); see = [dot3(N[j], Q[k]) - C[j] > tol for j in eachindex(N)]
        edges = NTuple{2,Int}[]
        for j in findall(see)
            a, b, c = F[j]; push!(edges, (a, b), (b, c), (c, a))
        end
        E = Set(edges); rim = [e for e in edges if !((e[2], e[1]) in E)]; F = F[.!see]; N = N[.!see]; C = C[.!see]
        for (a, b) in rim
            face(a, b, k)
        end
    end
    area = 0.0; vol = 0.0
    for (a, b, c) in F
        m = cross3(Q[b] .- Q[a], Q[c] .- Q[a]); area += norm3(m) / 2.0; vol += dot3(Q[a] .- mid, m) / 6.0
    end
    ok = [norm3(m) > 0.5 for m in N]
    return (area=area, volume=abs(vol), N=N[ok], c=C[ok] .+ [dot3(m, o) for m in N[ok]])
end
points3(x, y, z) = V3[(Float64(a), Float64(b), Float64(c)) for (a, b, c) in zip(x, y, z)]

# ------------------------------------------------------------------ directions
"Angular radius of the largest cap of the sphere that holds none of the unit vectors of U."
function largest_empty_cap(U::Vector{V3})
    U = sort(unique([round.(u, digits=12) .+ 0.0 for u in U])); n = length(U); n == 1 && return Float64(pi)
    best = Inf
    function try!(v)
        l = norm3(v); l > 1e-9 || return
        c = v ./ l; m = -Inf
        for u in U
            m = max(m, dot3(c, u)); m >= best && return
        end
        best = m; return
    end
    for i in 1:n, j in (i+1):n
        try!((-1.0) .* (U[i] .+ U[j]))
    end
    if n <= SPACE_MAX_CAP
        for a in 1:(n-2), b in (a+1):n, c in (b+1):n
            m = cross3(U[b] .- U[a], U[c] .- U[a]); try!(m); try!((-1.0) .* m)
        end
    end
    return isinf(best) ? pi / 2 : acos(clamp(best, -1.0, 1.0))      # two opposite directions: any point of the circle between them
end

"Sector 0 to 7 of the sphere: the quadrant of the azimuth, and 4 more above the plane. A direction on an edge goes to the upper sector."
octant(az, el) = mod(trunc(Int, (mod(az, 2pi) + 1e-9) / (pi / 2)), 4) + 4 * (sin(el) >= -1e-9)

"Mean cosine of a von Mises-Fisher distribution of concentration k."
langevin(k) = k < 1e-4 ? k / 3.0 : 1.0 / tanh(k) - 1.0 / k

"Concentration of a von Mises-Fisher distribution whose mean cosine is m: 0 when m is not positive, missing when m is 1."
function vmf_kappa(m)
    m >= 1 - 1e-9 && return NaN
    m <= 1e-9 && return 0.0
    lo = 1e-9; hi = 1.0 / (1.0 - m) + 1.0
    for _ in 1:200
        k = 0.5 * (lo + hi)
        langevin(k) < m ? (lo = k) : (hi = k)
    end
    return 0.5 * (lo + hi)
end

# ------------------------------------------------------------------ paths
"Volume of the union of balls about the positions, by counting the centres of a lattice."
function explored_volume(p::Vector{V3})
    h = SPACE_LATTICE; k = ceil(Int, SPACE_BALL / h) + 1; cells = Set{Int}()
    for (x, y, z) in unique([q .+ 0.0 for q in p])
        i = floor(Int, x / h); j = floor(Int, y / h); l = floor(Int, z / h)
        for u in -k:k, v in -k:k
            s = ((i + u + 0.5) * h - x)^2 + ((j + v + 0.5) * h - y)^2; s > SPACE_BALL^2 + 1e-9 && continue
            for w in -k:k
                s + ((l + w + 0.5) * h - z)^2 <= SPACE_BALL^2 + 1e-9 && push!(cells, ((i + u + 65536) * 131072 + (j + v + 65536)) * 131072 + (l + w + 65536))
            end
        end
    end
    return length(cells) * h^3
end

"1 - 3 (l1 l2 + l2 l3 + l3 l1) / (l1 + l2 + l3)^2 from the traces of the gyration tensor and of its square."
function gyration_anisotropy3(x, y, z)
    c = (x .- mean(x), y .- mean(y), z .- mean(z)); S = [mean(c[i] .* c[j]) for i in 1:3, j in 1:3]; t = S[1, 1] + S[2, 2] + S[3, 3]
    return t > 1e-18 ? (3.0 * sum(S .* S) - t * t) / (2.0 * t * t) : NaN
end

"Surface and volume of a hull over their expectations for n isotropic Gaussian steps of variance s2 per axis."
function hull_ratios3(h, s2, n)
    q = [k^-0.5 for k in 1:n]; c2 = zeros(n)                # c2[m]: sum of (i j)^-1/2 over i + j = m
    for m in 2:n
        c2[m] = sum(q[i] * q[m-i] for i in 1:(m-1))
    end
    Q = cumsum(q); a = sum(c2); v = sum(Float64[c2[m] * Q[n-m] for m in 2:(n-1)])
    return (a > 0 ? h.area / (2.0 * s2 * a) : NaN, v > 0 ? h.volume / (s2^1.5 * 2.0 * sqrt(2.0 / pi) / 6.0 * v) : NaN)
end

"Turns of the radius vectors R[i] to R[i + 1], i in idx, about the axis of their mean angular momentum; missing without an axis."
function winding3(R::Vector{V3}, idx)
    M = sum3([cross3(R[i], R[i+1]) for i in idx]); l = norm3(M); l <= 1e-9 && return NaN
    w = M ./ l; t = 0.0
    for i in idx
        a = R[i] .- dot3(R[i], w) .* w; b = R[i+1] .- dot3(R[i+1], w) .* w
        norm3(a) > 1e-9 && norm3(b) > 1e-9 && (t += atan(dot3(w, cross3(a, b)), dot3(a, b)))
    end
    return t / (2pi)
end

"Right-handed and left-handed triples of successive radius vectors, by the sign of r[i] . (r[i+1] x r[i+2])."
function chirality3(R::Vector{V3}, idx)
    pos = 0; neg = 0; follow = Set(idx)
    for i in idx
        (i + 1) in follow || continue
        v = dot3(R[i], cross3(R[i+1], R[i+2])); s = 1e-9 * (norm3(R[i]) * norm3(R[i+1]) * norm3(R[i+2])); pos += v > s; neg += v < -s
    end
    return pos, neg
end

"x of A x = b for a symmetric 3 x 3 matrix (rows A) by cofactors; nothing when its determinant is below 1e-9 of the product of its diagonal."
function solve3(A::NTuple{3,V3}, b::V3)
    c0, c1, c2 = cross3(A[2], A[3]), cross3(A[3], A[1]), cross3(A[1], A[2]); d = dot3(A[1], c0); s = A[1][1] * A[2][2] * A[3][3]
    (min(A[1][1], A[2][2], A[3][3]) > 1e-18 && d > 1e-9 * s) || return nothing
    return (c0 .* b[1] .+ c1 .* b[2] .+ c2 .* b[3]) ./ d
end
