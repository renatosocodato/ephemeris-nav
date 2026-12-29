# Track metrics computed from the tables alone: port of python/ephemeris_nav/cards.py (same definitions; conformance).
const CARD_SPECTRUM = 16; const CARD_DFA = 24; const CARD_CHANGE = 10; const CARD_PAIRS = 10; const CARD_QS = (1, 2, 4); const CARD_SMALL = 1e-18
card_slope(x, y) = (xc = x .- mean(x); sum(xc .* (y .- mean(y))) / sum(xc .* xc))
function card_longest(consec)
    best = 1:0; a = 1
    for j in 2:(length(consec)+1)
        if j > length(consec) || consec[j] != consec[j-1] + 1
            j - a > length(best) && (best = a:(j-1)); a = j
        end
    end
    return best
end
function card_spectral(s)
    n = length(s); x = s .- mean(s); tot = sum(x .* x)
    (n < CARD_SPECTRUM || tot / n <= CARD_SMALL) && return NaN
    ks = Float64[]; ps = Float64[]
    for k in 1:div(n - 1, 2)
        a = [2pi * mod(k * j, n) / n for j in 0:(n-1)]; p = sum(cos.(a) .* x)^2 + sum(sin.(a) .* x)^2
        p > 1e-12 * n * tot && (push!(ks, log(k)); push!(ps, log(p)))
    end
    return length(ks) >= 5 ? card_slope(ks, ps) : NaN
end
function card_dfa(s)
    n = length(s); n < CARD_DFA && return NaN
    y = cumsum(s .- mean(s)); ws = 4:div(n, 4); f = Float64[]
    for w in ws
        t = collect(0:(w-1)) .- (w - 1) / 2; st = sum(t .* t); acc = 0.0; m = div(n, w)
        for q in 1:m
            v = y[((q-1)*w+1):(q*w)]; v = v .- mean(v); b = sum(v .* t) / st; acc += sum((v .- b .* t) .^ 2)
        end
        f2 = acc / (m * w); f2 <= CARD_SMALL && return NaN
        push!(f, 0.5 * log(f2))
    end
    return card_slope(log.(ws), f)
end
function card_changes(s)      # indices (from 1) of the first step of each new segment; nothing when the series is too short
    n = length(s); n < CARD_CHANGE && return nothing
    tol = 1e-9 * (1 + sum(s .* s)); sum((s .- mean(s)) .^ 2) <= tol && return Int[]
    d1 = mean(diff(s) .^ 2) / 2; d2 = mean((s[3:end] .- s[1:(end-2)]) .^ 2) / 2; r = min(max(d2 / d1 - 1, 0.0), 0.5); pen = 3 * log(n) * d1 * (1 + r) / (1 - r)^2
    c1 = vcat(0.0, cumsum(s)); c2 = vcat(0.0, cumsum(s .* s)); F = fill(Inf, n + 1); F[1] = -pen; prev = zeros(Int, n + 1)
    for t in 2:n
        v = [F[a+1] + (c2[t+1] - c2[a+1]) - (c1[t+1] - c1[a+1])^2 / (t - a) + pen for a in 0:(t-2)]
        j = findfirst(<=(minimum(v) + tol), v); F[t+1] = v[j]; prev[t+1] = j - 1
    end
    out = Int[]; t = n
    while prev[t+1] > 0
        t = prev[t+1]; pushfirst!(out, t + 1)
    end
    return out
end
function card_kinematic(x, y, z, d3, fr, consec, sp, dt, L, T)
    rows = Tuple{String,Float64,String,Int,Int}[]; n_obs = length(fr); ns = length(consec); v = NaN
    if n_obs >= 2
        cx = x .- mean(x); cy = y .- mean(y); sxx = mean(cx .^ 2); syy = mean(cy .^ 2); sxy = mean(cx .* cy)
        d3 ? (v = gyration_anisotropy3(x, y, z)) : sxx + syy > CARD_SMALL && (v = ((sxx - syy)^2 + 4sxy^2) / (sxx + syy)^2)
    end
    push!(rows, ("n2.gyration_anisotropy", v, "1", ns, 1))
    at = Dict(f => i for (i, f) in enumerate(fr)); mom = fill(NaN, 3, 4)
    for k in 1:4
        r2 = [(x[at[f+k]] - x[i])^2 + (y[at[f+k]] - y[i])^2 + (z[at[f+k]] - z[i])^2 for (i, f) in enumerate(fr) if haskey(at, f + k)]
        isempty(r2) || for q in 1:3
            mom[q, k] = mean(r2 .^ (CARD_QS[q] / 2))
        end
    end
    ok = all(m -> m > 0, mom[2, :]); lk = log.(1:4); K = NaN
    if ok
        al = card_slope(lk, log.(mom[2, :])); K = exp(mean(log.(mom[2, :])) - al * mean(lk .+ log(dt))) / (d3 ? 6 : 4)
    end
    push!(rows, ("n5.generalized_diffusion_coefficient", K, L * "^2/" * T * "^alpha", ns, 4))
    for q in 1:3
        push!(rows, ("n5.moment_scaling_spectrum.q$(CARD_QS[q])", ok ? card_slope(lk, log.(mom[q, :])) : NaN, "1", ns, 4))
    end
    ix = card_longest(consec); s = Float64.(sp[ix]); n = length(s)
    push!(rows, ("n3.spectral_slope", n > 0 ? card_spectral(s) : NaN, "1", n, CARD_SPECTRUM))
    push!(rows, ("n3.hurst_exponent", n > 0 ? card_dfa(s) : NaN, "1", n, CARD_DFA))
    cp = n > 0 ? card_changes(s) : nothing
    push!(rows, ("n3.change_points.count", cp === nothing ? NaN : Float64(length(cp)), "count", n, CARD_CHANGE))
    push!(rows, ("n3.change_points.first_time", (cp === nothing || isempty(cp)) ? NaN : (fr[consec[ix[cp[1]]]] - fr[1]) * dt, T, n, CARD_CHANGE))
    return rows
end
card_q(x) = x + exp(-x) * expm1(-x)
function card_persistence(m1, m2, m3, dt)      # P and S P from the mean squared displacements at 1, 2 and 3 steps
    (any(isnan, (m1, m2, m3)) || !(m2 - m1 > max(CARD_SMALL, 1e-12 * m1))) && return (NaN, NaN)
    R = (m3 - m2) / (m2 - m1); f(x) = (x + exp(-2x) * expm1(-x)) / card_q(x); lo = 1e-3; hi = 50.0
    R <= f(hi) && return (0.0, 0.0)
    R >= f(lo) && return (NaN, NaN)
    for _ in 1:60
        m = sqrt(lo * hi)
        f(m) > R ? (lo = m) : (hi = m)
    end
    x = sqrt(lo * hi); P = dt / x
    return (P, P * sqrt((m2 - m1) / (2P * P * card_q(x))))
end
const CARD_DISC = 2.0; const CARD_LATTICE = 0.2
function card_explored(x, y)
    h = CARD_LATTICE; k = Int(ceil(CARD_DISC / h)) + 1; cells = Set{Tuple{Int,Int}}()
    for (a, b) in unique(collect(zip(x, y)))
        i = floor(Int, a / h); j = floor(Int, b / h)
        for u in -k:k, w in -k:k
            ((i + u + 0.5) * h - a)^2 + ((j + w + 0.5) * h - b)^2 <= CARD_DISC^2 + 1e-9 && push!(cells, (i + u, j + w))
        end
    end
    return length(cells) * h^2
end
function card_kinematic2(x, y, z, d3, fr, consec, ln, turn, dt, L, T)
    ns = length(consec); at = Dict(f => i for (i, f) in enumerate(fr)); m1 = fill(NaN, 4); m2 = fill(NaN, 4)
    for k in 1:4
        r2 = [(x[at[f+k]] - x[i])^2 + (y[at[f+k]] - y[i])^2 + (z[at[f+k]] - z[i])^2 for (i, f) in enumerate(fr) if haskey(at, f + k)]
        isempty(r2) || (m1[k] = mean(sqrt.(r2)); m2[k] = mean(r2))
    end
    D = NaN
    if all(m -> m > 0, m1)
        b = card_slope(log.(1:4), log.(m1)); top = d3 ? 3.0 : 2.0; D = b > 1e-9 ? min(max(1 / b, 1.0), top) : top
    end
    dur = (fr[end] - fr[1]) * dt; P, SP = card_persistence(m2[1], m2[2], m2[3], dt); rg = sqrt(mean((x .- mean(x)) .^ 2 .+ (y .- mean(y)) .^ 2 .+ (z .- mean(z)) .^ 2))
    small = [!isnan(t) && cos(t) > 1e-9 for t in turn]; run = [small[j] || (j > 1 && small[j-1]) for j in 1:ns]
    c = [cos(t) for t in turn if !isnan(t)]; lp = NaN
    if !isempty(c)
        mc = mean(c); lp = mc <= 1e-9 ? 0.0 : (mc < 1 - 1e-9 ? -mean([v for v in ln if v > 0]) / ((d3 ? 1 : 2) * log(mc)) : NaN)
    end
    return Tuple{String,Float64,String,Int,Int}[("n2.path_fractal_dimension", D, "1", ns, 4), ("n2.explored_area_rate", dur > 0 && !d3 ? card_explored(x, y) / dur : NaN, L * "^2/" * T, ns, 1),
        ("n5.persistence_time", P, T, ns, 3), ("n5.persistence_length", SP, L, ns, 3), ("n20.persistence_number", rg > 1e-9 ? SP / rg : NaN, "1", ns, 3),
        ("n20.observation_deborah_number", dur > 0 ? P / dur : NaN, "1", ns, 3), ("n20.activity_ratio", ns > 0 ? sum(run) / ns : NaN, "1", ns, 2),
        ("n17.bundle_persistence_length", lp, L, ns, 2)]
end
function card_steps(dx, dy, dz, consec, turn, ln, dt)
    n = length(consec); ax = fill(NaN, n); ay = fill(NaN, n); jx = fill(NaN, n); jy = fill(NaN, n); az = fill(NaN, n); jz = fill(NaN, n); k = fill(NaN, n); nx = [j < n && consec[j+1] == consec[j] + 1 for j in 1:n]
    for j in 1:n
        nx[j] || continue
        ax[j] = (dx[j+1] - dx[j]) / dt^2; ay[j] = (dy[j+1] - dy[j]) / dt^2; az[j] = (dz[j+1] - dz[j]) / dt^2; isnan(turn[j]) || (k[j] = abs(turn[j]) / (0.5 * (ln[j] + ln[j+1])))
    end
    for j in 1:n
        nx[j] && (jx[j] = (ax[j+1] - ax[j]) / dt; jy[j] = (ay[j+1] - ay[j]) / dt; jz[j] = (az[j+1] - az[j]) / dt)
    end
    return ax, ay, az, jx, jy, jz, k
end
function card_drift(obs, dt, d3=false)
    v = Float64[]; net = Float64[]
    for g in groupby(sort(obs, [:subject_id, :track_id, :frame]), :subject_id; sort=true)
        S = Dict{Int,Vector{V3}}()
        for i in 1:(nrow(g)-1)
            g.track_id[i+1] == g.track_id[i] && g.frame[i+1] == g.frame[i] + 1 && push!(get!(S, g.frame[i], V3[]), (g.x[i+1] - g.x[i], g.y[i+1] - g.y[i], d3 ? g.z[i+1] - g.z[i] : 0.0))
        end
        m3(q) = (mean(getindex.(q, 1)), mean(getindex.(q, 2)), mean(getindex.(q, 3))); M = [m3(S[f]) for f in sort(collect(keys(S))) if length(S[f]) >= 3]; isempty(M) && continue
        append!(v, [(a^2 + b^2 + c^2) / dt^2 for (a, b, c) in M]); push!(net, len3(d3, m3(M)...) / dt)
    end
    return isempty(v) ? (NaN, NaN, 0) : (sqrt(mean(v)), mean(net), length(v))
end
function card_stationary(cnt)
    r = vec(sum(cnt, dims=2)); seen = [i for i in 1:3 if r[i] + sum(cnt[:, i]) > 0]
    (isempty(seen) || any(r[i] == 0 for i in seen)) && return fill(NaN, 3)
    P = cnt ./ max.(r, 1); w = zeros(3)
    if length(seen) == 1
        w[seen[1]] = 1
    elseif length(seen) == 2
        i, j = seen; w[i] = P[j, i]; w[j] = P[i, j]
    else
        for (i, j, k) in ((1, 2, 3), (2, 3, 1), (3, 1, 2))
            w[i] = P[j, i] * P[k, i] + P[j, i] * P[k, j] + P[j, k] * P[k, i]
        end
    end
    return sum(w) > 0 ? w ./ sum(w) : fill(NaN, 3)
end
function card_radial(cls, chain, kappa, nr, d3=false)
    code(v) = 2 - Int(v); cnt = zeros(3, 3); at_risk = zeros(3, 2); left = zeros(3, 2); age = 0
    for j in 1:nr
        if chain[j]
            age = 0
        elseif cls[j] != cls[j-1]
            age = 1
        elseif age > 0
            age += 1
        end
        if j < nr && !chain[j+1]
            a = code(cls[j]); b = code(cls[j+1]); cnt[a, b] += 1
            if age > 0
                g = age > 1 ? 2 : 1; at_risk[a, g] += 1; left[a, g] += a != b
            end
        end
    end
    rows = Tuple{String,Float64,String,Int,Int}[]; p = card_stationary(cnt)
    for (i, lab) in enumerate(("outward", "zero", "inward"))
        push!(rows, ("n4.stationary_distribution." * lab, p[i], "1", nr, 2))
    end
    num = 0.0; den = 0.0
    for i in 1:3
        n1, n2 = at_risk[i, 1], at_risk[i, 2]
        if n1 > 0 && n2 > 0
            w = n1 * n2 / (n1 + n2); den += w; num += w * (left[i, 2] / n2 - left[i, 1] / n1)
        end
    end
    push!(rows, ("n4.semi_markov_memory", den > 0 ? num / den : NaN, "1", nr, 2))
    n = sum(cnt)
    H(c) = (c = c[c .> 0]; q = c ./ n; -sum(q .* log.(q)) + (length(c) - 1) / (2n))
    push!(rows, ("n11.predictive_information", n >= CARD_PAIRS ? (H(vec(sum(cnt, dims=2))) + H(vec(sum(cnt, dims=1))) - H(vec(cnt))) / log(2) : NaN, "bits", nr, CARD_PAIRS + 1))
    push!(rows, ("n11.direction_fisher_information", isnan(kappa) ? NaN : d3 ? kappa * langevin(kappa) : kappa * besselix(1, kappa) / besselix(0, kappa), "1/rad^2", nr, 3))
    return rows
end
