"""
NAVIGATOR-Ephemeris, Julia implementation. Written from spec/metrics.yaml; standard mode.
Canonical tables in; step tables and track metrics out.
"""
module EphemerisNav

using CSV, DataFrames, JSON, LinearAlgebra, Statistics, SpecialFunctions

export read_dataset, compute, write_tables, twin, write_twin, simulate, simulate_two_centre, write_simulation, landscape, sbc_tether, simulate_protrusion, simulate_signalling, simulate_pool, simulate_tissue, simulate_filaments, invariants, mechanics, signalling, pool, tissue, filaments, ensemble, physical, declared, fits, systems, noise_quality, attach_noise, run_dataset

const EPS_ZERO = 1e-9   # numerical zero of a range rate, in data units
const EPS2 = EPS_ZERO^2  # a second moment at or below this counts as zero
const GRID = 2.0         # side of a grid cell, in length units
const MAX_LAG = 20       # largest lag of the curves, in frames
const HALF = 0.5         # coverage fraction of the surveillance time
const BIN_L = 0.5        # bin width of the distributions of lengths, in length units
const BIN_A = pi / 12    # bin width of the distributions of angles
const DIST_LAGS = (1, 5, 10)
const RNG_SEED = 12345.0 # seed of the generator of the sign-flip null
const NULL_B = 999       # sign patterns of the Monte Carlo null
const EXACT_MAX = 10     # up to this many increments the null enumerates every sign pattern
const MRG_NORM = 2.328306549295727688e-10

"L'Ecuyer's combined multiple recursive generator in exact double arithmetic: the integer in (0, m1] of each of n draws."
function mrg32k3a(seed::NTuple{6,Float64}, n::Int)
    m1 = 4294967087.0; m2 = 4294944443.0
    s10, s11, s12, s20, s21, s22 = seed
    out = Vector{Float64}(undef, n)
    for i in 1:n
        p1 = 1403580.0 * s11 - 810728.0 * s10
        p1 -= trunc(p1 / m1) * m1
        p1 < 0 && (p1 += m1)
        s10, s11, s12 = s11, s12, p1
        p2 = 527612.0 * s22 - 1370589.0 * s20
        p2 -= trunc(p2 / m2) * m2
        p2 < 0 && (p2 += m2)
        s20, s21, s22 = s21, s22, p2
        out[i] = p1 > p2 ? p1 - p2 : p1 - p2 + m1
    end
    return out
end

const SIGNS = Dict{Int,Matrix{Float64}}()
"Sign patterns of the null: all 2^n when n <= EXACT_MAX, else NULL_B patterns from bits 8 to 31 of successive draws, row by row."
function sign_patterns(n::Int)
    get!(SIGNS, n) do
        if n <= EXACT_MAX
            [((k >> j) & 1) == 1 ? 1.0 : -1.0 for k in 0:(2^n-1), j in 0:(n-1)]
        else
            D = mrg32k3a((RNG_SEED + n, RNG_SEED, RNG_SEED, RNG_SEED, RNG_SEED + n, RNG_SEED), 20 + cld(NULL_B * n, 24))[21:end]
            [floor(D[div((b - 1) * n + (j - 1), 24)+1] / 2.0^(8 + mod((b - 1) * n + (j - 1), 24))) % 2 == 1 ? 1.0 : -1.0 for b in 1:NULL_B, j in 1:n]
        end
    end
end

"Record count, record asymmetry and maximum of the walks made by flipping the signs of the increments."
function signflip_null(inc::Vector{Float64}, eps::Float64)
    S = sign_patterns(length(inc)); B = size(S, 1)
    y = zeros(B); mx = zeros(B); mn = zeros(B); rmax = ones(B); rmin = ones(B)
    for j in 1:length(inc)
        y .= y .+ view(S, :, j) .* inc[j]
        rmax .+= (y .> mx .+ eps); rmin .+= (y .< mn .- eps)
        mx .= max.(mx, y); mn .= min.(mn, y)
    end
    return rmax .+ rmin, rmin .- rmax, mx
end

"Convex hull by the monotone chain: (area, perimeter); a segment counts twice in the perimeter."
function hull(x::Vector{Float64}, y::Vector{Float64})
    pts = sort(unique(collect(zip(x, y))))
    length(pts) == 1 && return (0.0, 0.0)
    cr(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1])
    function chain(ps)
        h = Tuple{Float64,Float64}[]
        for q in ps
            while length(h) >= 2 && cr(h[end-1], h[end], q) <= 0
                pop!(h)
            end
            push!(h, q)
        end
        return h
    end
    lo = chain(pts); up = chain(reverse(pts))
    h = vcat(lo[1:end-1], up[1:end-1])
    length(h) == 2 && return (0.0, 2.0 * hypot(h[2][1] - h[1][1], h[2][2] - h[1][2]))
    area = 0.0; per = 0.0; m = length(h)
    for i in 1:m
        a = h[i]; b = h[i == m ? 1 : i + 1]
        area += a[1] * b[2] - a[2] * b[1]; per += hypot(b[1] - a[1], b[2] - a[2])
    end
    return (abs(area) / 2.0, per)
end

"Lengths of maximal runs of equal values; a run also ends where chain_start is true."
function run_lengths(flags::Vector, chain_start::Vector{Bool})
    out = Dict{Any,Vector{Int}}()
    i = 1; n = length(flags)
    while i <= n
        j = i
        while j + 1 <= n && flags[j+1] == flags[i] && !chain_start[j+1]
            j += 1
        end
        push!(get!(out, flags[i], Int[]), j - i + 1)
        i = j + 1
    end
    return out
end

include("space.jl")

const NEEDED = ("observations" => ("subject_id", "unit_id", "track_id", "role", "frame", "x", "y"), "tracks" => ("track_id", "unit_id", "subject_id", "role", "scope"),
                "subjects" => ("subject_id",), "events" => ("scope", "scope_id", "frame", "reference_track_id", "boundary_policy"))

# What would give a wrong number without a word stops here, with the same message in Python, R and Julia. `ephemeris-nav validate` says much more.
function stop_on_faults(T, acq)
    no(cond, text) = cond && error(text)
    for k in ("frame_interval", "time_unit", "length_unit", "n_dim", "axis_orientation")
        no(get(acq, k, nothing) === nothing, "acquisition.json lacks $k: nothing is guessed")
    end
    dt = acq["frame_interval"]
    no(!(dt isa Real) || dt isa Bool || !isfinite(dt) || dt <= 0, "acquisition.json: frame_interval must be a positive number")
    no(acq["time_unit"] != "min", "acquisition.json: time_unit must be min")
    no(acq["length_unit"] != "um", "acquisition.json: length_unit must be um")
    for (t, cols) in NEEDED, c in cols
        no(ncol(T[t]) > 0 && !(c in names(T[t])), "$t.csv lacks the column $c")
    end
    O, K, S = T["observations"], T["tracks"], T["subjects"]
    no(nrow(O) == 0, "observations.csv has no rows")
    for t in ("observations", "events")
        no(nrow(T[t]) > 0 && !all(occursin.(r"^-?[0-9]+$", T[t].frame)), "$t.csv: a frame is not an integer")
    end
    d3 = acq["n_dim"] == 3; hasz = "z" in names(O)
    no(!(acq["n_dim"] in (2, 3)), "acquisition.json: n_dim must be 2 or 3")
    no(d3 && !hasz, "observations.csv lacks the column z, and n_dim is 3")
    no(!d3 && hasz && any(!=(""), O.z), "observations.csv holds z and n_dim is 2: declare n_dim 3, or leave z out")
    for c in (d3 ? ("x", "y", "z") : ("x", "y"))
        no(!all(v -> (z = tryparse(Float64, v); z !== nothing && isfinite(z)), O[!, c]), "observations.csv: a value of $c is not a finite number")
    end
    no(!allunique(zip(O.track_id, O.frame)), "duplicate key (track_id, frame) in observations")
    no(!allunique(K.track_id), "duplicate track_id in tracks")
    no(!allunique(S.subject_id), "duplicate subject_id in subjects")
    ts, ss = Set(K.track_id), Set(S.subject_id)
    no(!all(in(ts), O.track_id), "a track_id of observations is absent from tracks")
    no(!all(in(ss), O.subject_id) || !all(in(ss), K.subject_id), "a subject_id is absent from subjects")
end

function read_dataset(path::AbstractString)
    isdir(path) || error("no such directory: $path")
    rd(f) = coalesce.(CSV.read(joinpath(path, f), DataFrame; types=String, missingstring=nothing, stringtype=String), "")     # an empty cell is empty text
    obs = rd("observations.csv")
    tracks = rd("tracks.csv"); subjects = rd("subjects.csv")
    evp = joinpath(path, "events.csv")
    events = isfile(evp) ? rd("events.csv") : DataFrame()
    acq = JSON.parsefile(joinpath(path, "acquisition.json"))
    stop_on_faults(Dict("observations" => obs, "tracks" => tracks, "subjects" => subjects, "events" => events), acq)
    obs.x = parse.(Float64, obs.x); obs.y = parse.(Float64, obs.y); obs.frame = parse.(Int, obs.frame)
    in_space(acq) && (obs.z = parse.(Float64, obs.z))
    if nrow(events) > 0
        events.frame = parse.(Int, events.frame)
    end
    return (obs=obs, tracks=tracks, subjects=subjects, events=events, acq=acq)
end

function wrap_angle(a::Float64)
    w = atan(sin(a), cos(a))
    return abs(abs(w) - pi) < 1e-9 ? Float64(pi) : w   # a reversal has no sign: report +pi
end

function sign_test_p(k::Int, n::Int)
    n == 0 && return NaN
    pmf = [binomial(big(n), j) * big(0.5)^n for j in 0:n]
    return Float64(min(big(1.0), sum(p for p in pmf if p <= pmf[k+1] * (1 + 1e-7))))
end

function epochs_for(ds, subject_id::String)
    lo, hi = minimum(ds.obs.frame), maximum(ds.obs.frame)
    ev = ds.events
    if nrow(ev) > 0
        hit = ev[((ev.scope .== "subject") .& (ev.scope_id .== subject_id)) .| (ev.scope .== "dataset"), :]
        if nrow(hit) > 0
            e = hit.frame[1]
            return [("baseline", lo, e - 1), ("post", e, hi)]
        end
    end
    return [("all", lo, hi)]
end

const HELD_MARGIN = 0.1   # a reference whose steps are zero this much more often than chance explains was not marked anew in every frame

"Share of zero steps expected of a point marked anew in every frame, with steps of this root mean square and marks rounded to a lattice q."
function chance_unmoved(rms, q)
    (rms > 0 && q > 0) || return NaN
    v = 0.5 * (rms / q)^2
    p = v < 0.28 ? 1 - v : (s = sqrt(v - 1 / 6); erf(1 / (s * sqrt(2))) - s * sqrt(2 / pi) * (1 - exp(-0.5 / (s * s))))
    return p * p
end

on_lattice(v, q) = isfinite(q) && q > 0 && !isempty(v) && mean(abs(x / q - round(x / q)) < 1e-6 for x in v) >= 0.99
"The lattice of one recording: its own smallest increment when its coordinates sit on it, else that of the data set on the same condition, else 0."
recording_lattice(v, own, whole) = on_lattice(v, own) ? (abs(own - whole) <= 1e-6 * whole ? whole : own) : on_lattice(v, whole) ? whole : 0.0
recording_lattices(Q, quantity="n0.recording_lattice") = Dict(string(r.reference) => Float64(r.value) for r in eachrow(Q) if r.quantity == quantity)

function compute(ds; eps::Float64=EPS_ZERO, summaries::Bool=true)
    obs, tracks = ds.obs, ds.tracks
    dt = Float64(ds.acq["frame_interval"])
    L, T = ds.acq["length_unit"], ds.acq["time_unit"]
    LT = L * "/" * T
    d3 = in_space(ds.acq); nd = d3 ? 3 : 2; IS = "not_defined_in_space"; hand = d3 ? handedness(ds.acq) : 1.0; into = get(ds.acq, "z_orientation", nothing) == "out_of_sample" ? -1.0 : 1.0      # in the plane every z below is 0
    dsid = get(ds.acq, "dataset_id", "")
    pos = Dict{String,DataFrame}()
    for g in groupby(obs, :track_id)
        pos[g.track_id[1]] = sort(DataFrame(g), :frame)
    end
    refs = tracks[startswith.(tracks.role, "reference:"), :]
    steps = NamedTuple[]; sref = NamedTuple[]; met = NamedTuple[]
    store = Dict{Tuple{String,String,String,Int,Int},Vector{Any}}()
    curves = NamedTuple[]; nshare = Dict{String,Tuple{Vector{Float64},Vector{Float64}}}()
    dcount = Dict{Tuple{String,String,String,String,Int},Int}(); dkind = Dict{Tuple{String,String,String,String,Int},String}()
    function dadd!(subject, epoch, ref, name, b, kind)
        key = (String(subject), String(epoch), String(ref), String(name), Int(b))
        dcount[key] = get(dcount, key, 0) + 1; dkind[key] = String(kind)
    end
    abin(a) = min(23, Int(floor((a + pi + 1e-9) / BIN_A)))
    pv(v) = mean((v .- mean(v)) .^ 2)      # population variance

    function add!(tid, row, epoch, ref, metric, value, unit, n; reason="")
        v = Float64(value)
        if isnan(v) && reason == ""
            reason = "too_few_steps"
        end
        push!(met, (dataset_id=dsid, subject_id=row.subject_id, unit_id=row.unit_id, track_id=tid, epoch=epoch, reference=ref, metric=metric,
                    value=v, unit=unit, n_steps=Int(n), noise_floor=NaN, recoverable="unknown", na_reason=isnan(v) ? reason : "", mode="standard",
                    data_kind=row.data_kind))
    end

    function add2!(tid, row, epoch, ref, metric, value, unit, n; need=1)
        d3 && metric in PLANE_ONLY && return add!(tid, row, epoch, ref, metric, NaN, unit, n; reason=IS)
        v = Float64(value)
        add!(tid, row, epoch, ref, metric, v, unit, n; reason=!isnan(v) ? "" : (n < need ? "too_few_steps" : "not_defined_for_epoch"))
    end

    tips = sort(tracks[tracks.role .== "tip", :], :track_id)
    for tr in eachrow(tips)
        tid = tr.track_id
        haskey(pos, tid) || continue
        g = pos[tid]
        row = (subject_id=tr.subject_id, unit_id=tr.unit_id, data_kind=g.data_kind[1])
        mine = refs[((refs.scope .== "unit") .& (refs.unit_id .== tr.unit_id)) .| ((refs.scope .== "subject") .& (refs.subject_id .== tr.subject_id)) .| (refs.scope .== "dataset"), :]
        mine = sort(mine, :track_id)
        for (epoch, f_lo, f_hi) in epochs_for(ds, tr.subject_id)
            e = g[(g.frame .>= f_lo) .& (g.frame .<= f_hi), :]
            n_obs = nrow(e)
            n_obs == 0 && continue
            fr, x, y = e.frame, e.x, e.y; z = d3 ? e.z : zeros(n_obs)
            consec = [i for i in 1:(n_obs-1) if fr[i+1] - fr[i] == 1]
            ns = length(consec)
            dx = [x[i+1] - x[i] for i in consec]; dy = [y[i+1] - y[i] for i in consec]; dz = [z[i+1] - z[i] for i in consec]
            ln = len3.(d3, dx, dy, dz); sp = ln ./ dt
            hd = [ln[j] > 0 ? atan(dy[j], dx[j]) : NaN for j in 1:ns]
            turn = fill(NaN, ns)
            for j in 1:(ns-1)
                if consec[j+1] == consec[j] + 1 && ln[j] > 0 && ln[j+1] > 0
                    turn[j] = d3 ? angle3((dx[j], dy[j], dz[j]), (dx[j+1], dy[j+1], dz[j+1])) : wrap_angle(hd[j+1] - hd[j])
                end
            end
            acx, acy, acz, jkx, jky, jkz, kpa = card_steps(dx, dy, dz, consec, turn, ln, dt)
            for j in 1:ns
                sr = (track_id=tid, epoch=epoch, frame0=fr[consec[j]], dx=dx[j], dy=dy[j], planar_speed=sp[j], heading=hd[j], turning_angle=turn[j],
                              acceleration_x=acx[j], acceleration_y=acy[j], jerk_x=jkx[j], jerk_y=jky[j], path_curvature=kpa[j], data_kind=row.data_kind)
                push!(steps, d3 ? merge(sr, (dz=dz[j], elevation=ln[j] > 0 ? atan(dz[j], hypot(dx[j], dy[j])) : NaN, acceleration_z=acz[j], jerk_z=jkz[j])) : sr)
            end
            span = fr[end] - fr[1] + 1
            has_gap = n_obs >= 2 && span != n_obs
            add!(tid, row, epoch, "", "n0.gap_fraction", (span - n_obs) / span, "1", ns)
            add!(tid, row, epoch, "", "n0.track_completeness", n_obs / (f_hi - f_lo + 1), "1", ns)
            path = ns > 0 ? sum(ln) : NaN
            net = n_obs >= 2 ? len3(d3, x[end] - x[1], y[end] - y[1], z[end] - z[1]) : NaN
            add!(tid, row, epoch, "", "n2.path_length", path, L, ns)
            add!(tid, row, epoch, "", "n2.net_displacement", net, L, ns)
            add!(tid, row, epoch, "", "n2.global_velocity", n_obs >= 2 ? net / ((fr[end] - fr[1]) * dt) : NaN, LT, ns)
            if has_gap
                add!(tid, row, epoch, "", "n2.straightness", NaN, "1", ns; reason="gap_policy")
            else
                add!(tid, row, epoch, "", "n2.straightness", (ns > 0 && path > 0) ? net / path : NaN, "1", ns)
            end
            dmax = NaN; rg = NaN
            if n_obs >= 2
                dmax = 0.0
                for a in 1:(n_obs-1), b in (a+1):n_obs
                    dmax = max(dmax, len3(d3, x[b] - x[a], y[b] - y[a], z[b] - z[a]))
                end
                mx, my, mz = mean(x), mean(y), mean(z)
                rg = sqrt(mean((x .- mx) .^ 2 .+ (y .- my) .^ 2 .+ (z .- mz) .^ 2)); rg = rg > EPS_ZERO ? rg : 0.0      # a point that never moves has none
            end
            add!(tid, row, epoch, "", "n2.amplitude", dmax, L, ns)
            add!(tid, row, epoch, "", "n2.radius_of_gyration", rg, L, ns)
            add!(tid, row, epoch, "", "n3.mean_speed", ns > 0 ? mean(sp) : NaN, LT, ns)
            add!(tid, row, epoch, "", "n3.median_speed", ns > 0 ? median(sp) : NaN, LT, ns)
            add!(tid, row, epoch, "", "n3.speed_cv", (ns >= 2 && mean(sp) > 0) ? std(sp) / mean(sp) : NaN, "1", ns)
            add!(tid, row, epoch, "", "n3.pause_fraction", ns > 0 ? mean(sp .== 0) : NaN, "1", ns)
            chain0 = Bool[j == 1 || consec[j] != consec[j-1] + 1 for j in 1:ns]
            pj = [j for j in 1:(ns-1) if consec[j+1] == consec[j] + 1]
            if has_gap
                add!(tid, row, epoch, "", "n2.tortuosity", NaN, "1", ns; reason="gap_policy")
            else
                add2!(tid, row, epoch, "", "n2.tortuosity", (ns > 0 && net > 0) ? path / net : NaN, "1", ns)
            end
            P3 = d3 ? points3(x, y, z) : V3[]; H3 = d3 && n_obs >= 2 ? hull3(P3) : nothing; ha, hp = H3 !== nothing ? (H3.area, NaN) : (n_obs >= 2 ? hull(x, y) : (NaN, NaN))
            add!(tid, row, epoch, "", "n2.convex_hull_area", ha, L * "^2", ns)
            add!(tid, row, epoch, "", "n2.convex_hull_perimeter", hp, L, ns; reason=d3 ? IS : "")
            if d3
                dur_ = (fr[end] - fr[1]) * dt
                add!(tid, row, epoch, "", "n2.convex_hull_volume", H3 !== nothing ? H3.volume : NaN, L * "^3", ns)
                add2!(tid, row, epoch, "", "n2.explored_volume_rate", dur_ > 0 ? explored_volume(P3) / dur_ : NaN, L * "^3/" * T, ns)
                add!(tid, row, epoch, "", "n21.tip_depth.mean", into * mean(z), L, ns)
                add2!(tid, row, epoch, "", "n21.tip_depth.rate", ns > 0 ? into * mean(dz) / dt : NaN, LT, ns)
            end
            add2!(tid, row, epoch, "", "n3.fano_factor", (ns >= 2 && mean(ln) > 0) ? var(ln) / mean(ln) : NaN, L, ns; need=2)
            add2!(tid, row, epoch, "", "n3.duty_cycle", ns > 0 ? mean(sp .> 0) : NaN, "1", ns)
            rl = ns > 0 ? run_lengths(collect(sp .> 0), chain0) : Dict{Any,Vector{Int}}()
            add2!(tid, row, epoch, "", "n3.run_durations.mean", haskey(rl, true) ? mean(rl[true]) * dt : NaN, T, ns)
            add2!(tid, row, epoch, "", "n3.pause_durations.mean", haskey(rl, false) ? mean(rl[false]) * dt : NaN, T, ns)
            tirr = NaN
            if !isempty(pj)
                dsp = [sp[j+1] - sp[j] for j in pj]; m2 = mean(dsp .^ 2)
                if m2 > EPS2
                    tirr = mean(dsp .^ 3) / m2^1.5
                end
            end
            add2!(tid, row, epoch, "", "n3.time_irreversibility", tirr, "1", ns; need=2)
            add2!(tid, row, epoch, "", "n5.drift_velocity", ns > 0 ? len3(d3, mean(dx), mean(dy), mean(dz)) / dt : NaN, LT, ns)
            at = Dict(fr[i] => i for i in 1:n_obs)
            msd = Float64[]
            for k in 1:4
                sq = [(x[at[fr[i]+k]] - x[i])^2 + (y[at[fr[i]+k]] - y[i])^2 + (z[at[fr[i]+k]] - z[i])^2 for i in 1:n_obs if haskey(at, fr[i] + k)]
                push!(msd, isempty(sq) ? NaN : mean(sq))
            end
            add2!(tid, row, epoch, "", "n5.msd.lag1", msd[1], L * "^2", ns)
            alpha = NaN
            if all(v -> !isnan(v) && v > 0, msd)
                lx = log.([1.0, 2.0, 3.0, 4.0]); ly = log.(msd)
                alpha = sum((lx .- mean(lx)) .* (ly .- mean(ly))) / sum((lx .- mean(lx)) .^ 2)
            end
            add2!(tid, row, epoch, "", "n5.anomalous_exponent", alpha, "1", ns)
            for (m_, v_, u_, n_, k_) in vcat(card_kinematic(x, y, z, d3, fr, consec, sp, dt, L, T), card_kinematic2(x, y, z, d3, fr, consec, ln, turn, dt, L, T))
                add2!(tid, row, epoch, "", m_, v_, u_, n_; need=k_)
            end
            den = ns > 0 ? mean(ln .^ 2) : 0.0
            add2!(tid, row, epoch, "", "n5.velocity_autocorrelation.lag1", (!isempty(pj) && den > 0) ? mean([dx[j] * dx[j+1] + dy[j] * dy[j+1] + dz[j] * dz[j+1] for j in pj]) / den : NaN, "1", ns; need=2)
            tn = filter(!isnan, turn)
            add2!(tid, row, epoch, "", "n5.turning_angle_distribution.mean_cosine", !isempty(tn) ? mean(cos.(tn)) : NaN, "1", ns; need=2)
            ngp = NaN
            if ns >= 2
                r2 = (dx .- mean(dx)) .^ 2 .+ (dy .- mean(dy)) .^ 2 .+ (dz .- mean(dz)) .^ 2
                if mean(r2) > EPS2
                    ngp = mean(r2 .^ 2) / ((d3 ? 5 / 3 : 2) * mean(r2)^2) - 1
                end
            end
            add2!(tid, row, epoch, "", "n5.non_gaussian_parameter", ngp, "1", ns; need=2)
            hh = filter(!isnan, hd)
            add2!(tid, row, epoch, "", "n16.rotational_isotropy.resultant_length", isempty(hh) ? NaN : d3 ? norm3(mean3([(dx[j], dy[j], dz[j]) ./ ln[j] for j in 1:ns if ln[j] > 0])) : hypot(mean(cos.(hh)), mean(sin.(hh))), "1", ns)
            skew = NaN; tm = tn
            if d3                                   # the signed angle of a path in space is its torsion
                tm = Float64[torsion3((dx[j], dy[j], dz[j]), (dx[j+1], dy[j+1], dz[j+1]), (dx[j+2], dy[j+2], dz[j+2])) for j in 1:(ns-2) if consec[j+2] == consec[j] + 2]
                tm = hand .* filter(!isnan, tm)
                length(tm) >= 3 && (tm = vcat(tm, [abs(v) >= Float64(pi) ? -v : v for v in tm]))      # half a turn has no sign: it counts half on each side
            end
            if length(tm) >= 3
                c0 = tm .- mean(tm); v2 = mean(c0 .^ 2)
                if v2 > EPS2
                    skew = mean(c0 .^ 3) / v2^1.5
                end
            end
            add2!(tid, row, epoch, "", "n16.mirror_asymmetry", skew, "1", ns; need=3)
            mv = ln[ln .> 0]; sinu = NaN
            if length(mv) >= 2 && length(tn) >= 1
                pbar = mean(mv); bcv = std(mv) / pbar; cbar = mean(cos.(tn))
                if 1 - cbar > 1e-9
                    den_s = pbar * ((1 + cbar) / (1 - cbar) + bcv^2)
                    den_s > EPS2 && (sinu = 2.0 / sqrt(den_s))
                end
            end
            add2!(tid, row, epoch, "", "n2.sinuosity", sinu, L * "^-0.5", ns; need=2)
            chain_id = cumsum(chain0); evs = findall(>(0), sp)
            iv = Float64[]; ia = Float64[]; ib = Float64[]; prevc = -1
            for e2 in 2:length(evs)
                a = evs[e2-1]; b = evs[e2]
                if chain_id[a] == chain_id[b]
                    push!(iv, Float64(fr[consec[b]] - fr[consec[a]]))
                    if length(iv) >= 2 && prevc == chain_id[a]
                        push!(ia, iv[end-1]); push!(ib, iv[end])
                    end
                    prevc = chain_id[a]
                else
                    prevc = -1
                end
            end
            burst = NaN
            if length(iv) >= 2
                nn = length(iv); rr = sqrt(pv(iv)) / mean(iv); den_b = (sqrt(nn + 1) - 2) * rr + sqrt(nn - 1)
                if den_b > 1e-12
                    burst = (sqrt(nn + 1) * rr - sqrt(nn - 1)) / den_b
                end
            end
            add2!(tid, row, epoch, "", "n3.burstiness", burst, "1", ns; need=3)
            memc = NaN
            if length(ia) >= 2 && pv(ia) > EPS2 && pv(ib) > EPS2
                memc = mean((ia .- mean(ia)) .* (ib .- mean(ib))) / sqrt(pv(ia) * pv(ib))
            end
            add2!(tid, row, epoch, "", "n3.memory_coefficient", memc, "1", ns; need=4)
            act = NaN
            if ns >= 3 && pv(sp) > EPS2
                f0 = Dict(fr[consec[j]] => j for j in 1:ns); m_s = mean(sp); v_s = pv(sp); act = 0.0
                for k in 1:(min(ns, 31)-1)
                    pr = [(j, f0[f+k]) for (f, j) in f0 if haskey(f0, f + k)]
                    isempty(pr) && break
                    ac = mean([(sp[a] - m_s) * (sp[b] - m_s) for (a, b) in pr]) / v_s
                    ac <= 0 && break
                    act += ac * dt
                end
            end
            add2!(tid, row, epoch, "", "n3.autocorrelation_time", act, T, ns; need=3)
            pat = Dict{NTuple{3,Int},Int}()
            for j in 1:(ns-2)
                if consec[j+1] == consec[j] + 1 && consec[j+2] == consec[j] + 2
                    v3 = (sp[j], sp[j+1], sp[j+2])
                    code = ntuple(a -> count(b -> v3[b] < v3[a] - eps, 1:3) + count(b -> abs(v3[b] - v3[a]) <= eps, 1:(a-1)), 3)
                    pat[code] = get(pat, code, 0) + 1
                end
            end
            pent = NaN
            if !isempty(pat)
                tot = sum(values(pat)); pent = -sum(c / tot * log(c / tot) for c in values(pat)) / log(6.0)
            end
            add2!(tid, row, epoch, "", "n3.permutation_entropy", pent, "1", ns; need=3)
            if has_gap
                add!(tid, row, epoch, "", "n15.hull_perimeter_ratio", NaN, "1", ns; reason=d3 ? IS : "gap_policy")
                add!(tid, row, epoch, "", "n15.hull_area_ratio", NaN, "1", ns; reason="gap_policy")
                d3 && add!(tid, row, epoch, "", "n15.hull_volume_ratio", NaN, "1", ns; reason="gap_policy")
            else
                hpr = NaN; har = NaN; hvr = NaN
                if ns >= 2
                    s2v = mean(ln .^ 2) / nd
                    if d3 && s2v > EPS2
                        har, hvr = hull_ratios3(H3, s2v, ns)
                    elseif s2v > EPS2
                        hpr = hp / (sqrt(2pi) * sqrt(s2v) * sum(k^-0.5 for k in 1:ns))
                        dsum = 0.0
                        for i in 1:ns, j in 1:(ns-i)
                            dsum += 1.0 / sqrt(i * j)
                        end
                        har = ha / (s2v / 2.0 * dsum)
                    end
                end
                add2!(tid, row, epoch, "", "n15.hull_perimeter_ratio", hpr, "1", ns; need=2)
                add2!(tid, row, epoch, "", "n15.hull_area_ratio", har, "1", ns; need=2)
                d3 && add2!(tid, row, epoch, "", "n15.hull_volume_ratio", hvr, "1", ns; need=3)
            end
            cells = [(Int(floor(x[i] / GRID)), Int(floor(y[i] / GRID)), Int(floor(z[i] / GRID))) for i in 1:n_obs]; ul = d3 ? L * "^2" : L
            if has_gap
                add!(tid, row, epoch, "", "n18.search_efficiency", NaN, ul, ns; reason="gap_policy")
            else
                add2!(tid, row, epoch, "", "n18.search_efficiency", (ns > 0 && path > 0) ? length(Set(cells)) * GRID^nd / path : NaN, ul, ns)
            end
            seen4 = Set{NTuple{3,Int}}(); rev = 0
            for i in 1:n_obs
                if i > 1 && fr[i] - fr[i-1] == 1 && cells[i] in seen4
                    rev += 1
                end
                push!(seen4, cells[i])
            end
            add2!(tid, row, epoch, "", "n18.revisit_rate", ns > 0 ? rev / ns : NaN, "1", ns)
            at4 = Dict(fr[i] => i for i in 1:n_obs)
            for k in 1:MAX_LAG
                sq = [(x[at4[fr[i]+k]] - x[i])^2 + (y[at4[fr[i]+k]] - y[i])^2 + (z[at4[fr[i]+k]] - z[i])^2 for i in 1:n_obs if haskey(at4, fr[i] + k)]
                isempty(sq) || push!(curves, (track_id=tid, epoch=epoch, curve="n5.msd", lag=k, value=mean(sq), n_pairs=length(sq), unit=L * "^2", data_kind=row.data_kind))
            end
            sf4 = Dict(fr[consec[j]] => j for j in 1:ns)
            for k in 0:MAX_LAG
                pr4 = [(j, sf4[fr[consec[j]]+k]) for j in 1:ns if haskey(sf4, fr[consec[j]] + k)]
                isempty(pr4) || push!(curves, (track_id=tid, epoch=epoch, curve="n5.velocity_autocorrelation", lag=k,
                                               value=mean([dx[a] * dx[b] + dy[a] * dy[b] + dz[a] * dz[b] for (a, b) in pr4]) / dt^2, n_pairs=length(pr4), unit=L * "^2/" * T * "^2", data_kind=row.data_kind))
            end
            # ---- distributions of a track, counted per subject and epoch
            for k in DIST_LAGS, i in 1:n_obs
                if haskey(at4, fr[i] + k)
                    i2 = at4[fr[i]+k]
                    dadd!(row.subject_id, epoch, "", "n5.displacement_distribution.lag$k", floor((len3(d3, x[i2] - x[i], y[i2] - y[i], z[i2] - z[i]) + eps) / BIN_L), row.data_kind)
                end
            end
            for a in tn
                dadd!(row.subject_id, epoch, "", "n5.turning_angle_distribution", abin(a), row.data_kind)
            end
            for i in 2:n_obs
                fr[i] - fr[i-1] > 1 && dadd!(row.subject_id, epoch, "", "n0.gap_length_spectrum", fr[i] - fr[i-1] - 1, row.data_kind)
            end
            commit = Dict{String,Tuple{Float64,Float64,String}}()
            rser = Dict{String,Any}()

            for rf in eachrow(mine)
                haskey(pos, rf.track_id) || continue
                name = replace(rf.role, r"^reference:" => "")
                q = pos[rf.track_id]
                qi = Dict(q.frame[i] => i for i in 1:nrow(q))
                have = [haskey(qi, f) for f in fr]
                any(have) || continue
                qx = [have[i] ? q.x[qi[fr[i]]] : NaN for i in 1:n_obs]; qy = [have[i] ? q.y[qi[fr[i]]] : NaN for i in 1:n_obs]; qz = [!d3 ? 0.0 : have[i] ? q.z[qi[fr[i]]] : NaN for i in 1:n_obs]
                d = len3.(d3, x .- qx, y .- qy, z .- qz); rv = d3 ? points3(x .- qx, y .- qy, z .- qz) : V3[]
                keep = [j for j in 1:ns if have[consec[j]] && have[consec[j]+1]]
                idx = consec[keep]; nr = length(idx)
                rho = [(d[i+1] - d[i]) / dt for i in idx]
                tang = fill(NaN, nr); cosv = fill(NaN, nr); bear = fill(NaN, nr)
                cls = [r > eps ? 1 : (r < -eps ? -1 : 0) for r in rho]
                side = fill(NaN, n_obs)
                if nrow(mine) == 2 && !d3           # side of the axis from the first reference (alphabetical) to the second
                    pp = [Dict(pos[t].frame[k] => (pos[t].x[k], pos[t].y[k]) for k in 1:nrow(pos[t])) for t in mine.track_id[sortperm(mine.role)]]
                    for i in 1:n_obs
                        (haskey(pp[1], fr[i]) && haskey(pp[2], fr[i])) || continue
                        a1, a2 = pp[1][fr[i]], pp[2][fr[i]]; cr = (a2[1] - a1[1]) * (y[i] - a1[2]) - (a2[2] - a1[2]) * (x[i] - a1[1]); side[i] = (cr > eps) - (cr < -eps)
                    end
                end
                ns_ = get!(nshare, name, (Float64[], Float64[])); append!(ns_[1], rho)
                append!(ns_[2], [(d[i+1] - len3(d3, x[i+1] - qx[i], y[i+1] - qy[i], z[i+1] - qz[i])) / dt for i in idx])
                for j in 1:nr
                    i = idx[j]; ux, uy, uz, ll = dx[keep[j]], dy[keep[j]], dz[keep[j]], ln[keep[j]]; w3 = (qx[i] - x[i], qy[i] - y[i], qz[i] - z[i])
                    if d[i] > 0
                        erx, ery = (x[i] - qx[i]) / d[i], (y[i] - qy[i]) / d[i]
                        tang[j] = d3 ? norm3(cross3(rv[i] ./ d[i], (ux, uy, uz))) / dt : (erx * uy - ery * ux) / dt
                        if ll > 0
                            cosv[j] = (d3 ? ux * w3[1] + uy * w3[2] + uz * w3[3] : ux * w3[1] + uy * w3[2]) / (ll * d[i])
                            bear[j] = d3 ? angle3((ux, uy, uz), w3) : wrap_angle(atan(qy[i] - y[i], qx[i] - x[i]) - hd[keep[j]])
                        end
                    end
                    rr = (track_id=tid, epoch=epoch, reference=name, frame0=fr[i], range0=d[i], range1=d[i+1], range_rate=rho[j], tangential_rate=tang[j],
                                 directional_cosine=cosv[j], bearing=bear[j], radial_class=("inward", "zero", "outward")[cls[j]+2],
                                 relative_dx=ux - (qx[i+1] - qx[i]), relative_dy=uy - (qy[i+1] - qy[i]), radial_acceleration=(j < nr && idx[j+1] == i + 1) ? (rho[j+1] - rho[j]) / dt : NaN,
                                 angular_velocity=(d[i] > 0 && d[i+1] > 0) ? (d3 ? angle3(rv[i], rv[i+1]) : wrap_angle(atan(y[i+1] - qy[i+1], x[i+1] - qx[i+1]) - atan(y[i] - qy[i], x[i] - qx[i]))) / dt : NaN,
                                 axis_side=side[i], data_kind=row.data_kind)
                    push!(sref, d3 ? merge(rr, (relative_dz=uz - (qz[i+1] - qz[i]), target_azimuth=d[i] > 0 ? atan(w3[2], w3[1]) : NaN, target_elevation=d[i] > 0 ? atan(w3[3], hypot(w3[1], w3[2])) : NaN)) : rr)
                end
                pa = [a for a in 1:(nr-1) if idx[a+1] == idx[a] + 1]
                add!(tid, row, epoch, name, "n4.zero_rate_fraction", nr > 0 ? mean(cls .== 0) : NaN, "1", nr)
                add!(tid, row, epoch, name, "n4.radial_persistence", !isempty(pa) ? 1 - mean([cls[a] != cls[a+1] for a in pa]) : NaN, "1", nr)
                out = cls .== 1; inw = cls .== -1
                add!(tid, row, epoch, name, "n4.growth_velocity", any(out) ? mean(rho[out]) : NaN, LT, nr; reason=any(out) ? "" : "not_defined_for_epoch")
                add!(tid, row, epoch, name, "n4.shrink_velocity", any(inw) ? -mean(rho[inw]) : NaN, LT, nr; reason=any(inw) ? "" : "not_defined_for_epoch")
                add!(tid, row, epoch, name, "n6.approach_rate", nr > 0 ? -mean(rho) : NaN, LT, nr)
                wd = findall(have)
                if has_gap
                    add!(tid, row, epoch, name, "n6.chemotactic_index", NaN, "1", nr; reason="gap_policy")
                else
                    add!(tid, row, epoch, name, "n6.chemotactic_index", (ns > 0 && path > 0 && length(wd) >= 2) ? (d[wd[1]] - d[wd[end]]) / path : NaN, "1", nr)
                end
                cv = filter(!isnan, cosv)
                add!(tid, row, epoch, name, "n6.taxis_index", !isempty(cv) ? mean(cv) : NaN, "1", nr)
                nz = [r for r in rho if abs(r) > eps]
                add!(tid, row, epoch, name, "n15.sign_test_drift", sign_test_p(count(>(0), nz), length(nz)), "1", nr)
                r1 = NaN
                if nr >= 3 && !isempty(pa)
                    mu = mean(rho); den = sum((rho .- mu) .^ 2)
                    if den > 0
                        r1 = sum((rho[a] - mu) * (rho[a+1] - mu) for a in pa) / den
                    end
                end
                add!(tid, row, epoch, name, "n15.increment_autocorrelation", r1, "1", nr; reason=!isnan(r1) ? "" : (nr >= 3 ? "not_defined_for_epoch" : "too_few_steps"))
                dd = d[have]; m = length(dd)
                add2!(tid, row, epoch, name, "n2.outreach_ratio", mean(dd) > 0 ? maximum(dd) / mean(dd) : NaN, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n4.state_occupancy.outward", nr > 0 ? mean(cls .== 1) : NaN, "1", nr)
                add2!(tid, row, epoch, name, "n4.state_occupancy.inward", nr > 0 ? mean(cls .== -1) : NaN, "1", nr)
                rchain = Bool[j == 1 || idx[j] != idx[j-1] + 1 for j in 1:nr]
                cat_n = 0; res_n = 0; last = 0
                for j in 1:nr
                    rchain[j] && (last = 0)
                    (cls[j] == -1 && last == 1) && (cat_n += 1)
                    (cls[j] == 1 && last == -1) && (res_n += 1)
                    cls[j] != 0 && (last = cls[j])
                end
                n_out = count(==(1), cls); n_in = count(==(-1), cls)
                add2!(tid, row, epoch, name, "n4.catastrophe_frequency", n_out > 0 ? cat_n / (n_out * dt) : NaN, "1/" * T, nr)
                add2!(tid, row, epoch, name, "n4.rescue_frequency", n_in > 0 ? res_n / (n_in * dt) : NaN, "1/" * T, nr)
                dw = nr > 0 ? run_lengths(cls, rchain) : Dict{Any,Vector{Int}}()
                for (code, lab) in ((1, "outward"), (0, "zero"), (-1, "inward"))
                    add2!(tid, row, epoch, name, "n4.dwell_time_distribution.mean_" * lab, haskey(dw, code) ? mean(dw[code]) * dt : NaN, T, nr)
                end
                npair = length(pa); hrate = NaN; flux = NaN
                cnt = Dict((a, b) => 0 for a in (1, 0, -1), b in (1, 0, -1))
                for a in pa
                    cnt[(cls[a], cls[a+1])] += 1
                end
                if npair > 0
                    hrate = 0.0
                    for a in (1, 0, -1)
                        na = sum(cnt[(a, b)] for b in (1, 0, -1))
                        for b in (1, 0, -1)
                            c = cnt[(a, b)]
                            c > 0 && (hrate -= (na / npair) * (c / na) * log2(c / na))
                        end
                    end
                    flux = (cnt[(1, 0)] - cnt[(0, 1)] + cnt[(0, -1)] - cnt[(-1, 0)] + cnt[(-1, 1)] - cnt[(1, -1)]) / (3.0 * npair)
                end
                add2!(tid, row, epoch, name, "n4.entropy_rate", hrate, "bits/step", nr; need=2)
                add2!(tid, row, epoch, name, "n4.cycle_flux", flux, "1/step", nr; need=2)
                if has_gap
                    add!(tid, row, epoch, name, "n6.forward_migration_index", NaN, "1", nr; reason="gap_policy")
                else
                    fmi = NaN
                    if have[1] && ns > 0 && path > 0 && d[1] > 0
                        ex, ey, ez = (qx[1] - x[1]) / d[1], (qy[1] - y[1]) / d[1], (qz[1] - z[1]) / d[1]
                        fmi = sum(dx .* ex .+ dy .* ey .+ dz .* ez) / path
                    end
                    add2!(tid, row, epoch, name, "n6.forward_migration_index", fmi, "1", nr)
                end
                ortho = NaN
                if nr >= 3
                    xs = d[idx]; ys = sp[keep]; vx = sum((xs .- mean(xs)) .^ 2)
                    if vx > EPS2
                        ortho = sum((xs .- mean(xs)) .* (ys .- mean(ys))) / vx
                    end
                end
                add2!(tid, row, epoch, name, "n6.orthokinesis_index", ortho, "1/" * T, nr; need=3)
                rmax = NaN; rmin = NaN; exp_rec = NaN; occ = NaN; tmax = NaN; mexc = NaN
                if m >= 2
                    rmax = 1.0 + count(i -> dd[i] > maximum(dd[1:i-1]) + eps, 2:m); rmin = 1.0 + count(i -> dd[i] < minimum(dd[1:i-1]) - eps, 2:m)
                    uu = 1.0
                    for j in 1:(m-1)
                        uu *= (2j - 1) / (2j)
                    end
                    exp_rec = 2.0 * (2 * (m - 1) + 1) * uu
                    occ = mean(dd[2:end] .> dd[1] + eps); tmax = (findfirst(>=(maximum(dd) - eps), dd) - 1) / (m - 1)
                    inc = diff(dd); sg = sqrt(mean(inc .^ 2))
                    if sg > EPS_ZERO
                        mexc = maximum(dd .- dd[1]) / sg
                    end
                end
                add2!(tid, row, epoch, name, "n15.record_count", rmax + rmin, "count", nr; need=0)
                add2!(tid, row, epoch, name, "n15.record_asymmetry", rmin - rmax, "count", nr; need=0)
                add2!(tid, row, epoch, name, "n15.record_count.expected_continuous", exp_rec, "count", nr; need=0)
                add2!(tid, row, epoch, name, "n15.arcsine_occupation", occ, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.time_of_maximum", tmax, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.maximum_excursion", mexc, "1", nr)
                sgn = sign.(nz); n1 = count(>(0), sgn); n2 = count(<(0), sgn); zr = NaN
                if n1 > 0 && n2 > 0
                    rr = 1 + count(i -> sgn[i+1] != sgn[i], 1:(length(sgn)-1))
                    mu_r = 2.0 * n1 * n2 / (n1 + n2) + 1
                    var_r = 2.0 * n1 * n2 * (2.0 * n1 * n2 - n1 - n2) / ((n1 + n2)^2 * (n1 + n2 - 1.0))
                    if var_r > 0
                        zr = (rr - mu_r) / sqrt(var_r)
                    end
                end
                add2!(tid, row, epoch, name, "n15.sign_runs_test.z", zr, "1", nr; need=2)
                # ---- tests with a p-value, bearing, distributions by reference
                add2!(tid, row, epoch, name, "n15.sign_runs_test.p", isnan(zr) ? NaN : erfc(abs(zr) / sqrt(2.0)), "1", nr; need=2)
                tt = NaN; neff = NaN; ptt = NaN
                if nr >= 3 && !isnan(r1) && abs(r1) < 1 - 1e-9
                    sd_ = std(rho)
                    if sd_ > EPS_ZERO
                        neff = min(Float64(nr), max(2.0, nr * (1 - r1) / (1 + r1)))
                        tt = mean(rho) / (sd_ / sqrt(neff)); df_ = neff - 1
                        ptt = beta_inc(df_ / 2, 0.5, df_ / (df_ + tt^2))[1]
                    end
                end
                add2!(tid, row, epoch, name, "n15.adjusted_drift_test.t", tt, "1", nr; need=3)
                add2!(tid, row, epoch, name, "n15.adjusted_drift_test.n_eff", neff, "count", nr; need=3)
                add2!(tid, row, epoch, name, "n15.adjusted_drift_test.p", ptt, "1", nr; need=3)
                nsv = NaN; psv = NaN; prec = NaN; pasy = NaN; pmx = NaN; pfl = NaN
                if m >= 2
                    ex_ = dd .- dd[1]; side = 0; nsv = Float64(m - 1)
                    for j in 2:m
                        if side == 0
                            side = ex_[j] > eps ? 1 : (ex_[j] < -eps ? -1 : 0)
                        elseif ex_[j] * side < -eps
                            nsv = Float64(j - 2)
                            break
                        end
                    end
                    q_ = 1.0
                    for j in 1:Int(nsv)
                        q_ *= (2j - 1) / (2j)
                    end
                    psv = min(1.0, 2q_)
                    recs, asym, mxs = signflip_null(Float64.(diff(dd)), eps)
                    Bn = length(recs); exact = (m - 1) <= EXACT_MAX
                    pv_ = c -> exact ? c / Bn : (1 + c) / (Bn + 1)
                    prec = pv_(count(>=(rmax + rmin), recs)); pasy = pv_(count(a -> abs(a) >= abs(rmin - rmax), asym))
                    if !isnan(mexc)
                        mo = maximum(ex_)
                        pmx = min(1.0, 2 * min(pv_(count(>=(mo - eps), mxs)), pv_(count(<=(mo + eps), mxs))))
                    end
                    pfl = exact ? 1 / Bn : 1 / (Bn + 1)
                end
                add2!(tid, row, epoch, name, "n15.survival_no_return.steps", nsv, "count", nr; need=0)
                add2!(tid, row, epoch, name, "n15.survival_no_return", psv, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.record_count.p_signflip", prec, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.record_asymmetry.p_signflip", pasy, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.maximum_excursion.p_signflip", pmx, "1", nr; need=0)
                add2!(tid, row, epoch, name, "n15.record_count.p_floor", pfl, "1", nr; need=0)
                bb = filter(!isnan, bear); kap = NaN; rl = NaN; pvt = NaN
                if length(bb) >= 3
                    cb = mean(cos.(bb)); rl = hypot(cb, mean(sin.(bb)))
                    if rl < 0.53
                        kap = 2rl + rl^3 + 5rl^5 / 6
                    elseif rl < 0.85
                        kap = -0.4 + 1.39rl + 0.43 / (1 - rl)
                    elseif 1 - rl > 1e-9
                        kap = 1 / (rl^3 - 4rl^2 + 3rl)
                    end
                    pvt = 0.5 * erfc(cb * sqrt(length(bb)))
                    if d3                           # about the direction of the reference, in space
                        rl = abs(cb); kap = vmf_kappa(rl); pvt = 0.5 * erfc(cb * sqrt(1.5 * length(bb)))
                    end
                end
                add2!(tid, row, epoch, name, "n6.angular_concentration", kap, "1", nr; need=3)
                add2!(tid, row, epoch, name, "n6.angular_concentration.resultant_length", rl, "1", nr; need=3)
                add2!(tid, row, epoch, name, "n6.angular_concentration.v_test_p", pvt, "1", nr; need=3)
                for (m_, v_, u_, n_, k_) in card_radial(cls, rchain, kap, nr, d3)
                    add2!(tid, row, epoch, name, m_, v_, u_, n_; need=k_)
                end
                for i in idx
                    dadd!(row.subject_id, epoch, name, "n1.range_rate", floor((d[i+1] - d[i] + eps) / BIN_L), row.data_kind)
                end
                for b in bb
                    dadd!(row.subject_id, epoch, name, "n1.bearing_to_reference", abin(b), row.data_kind)
                end
                am = NaN; wn = NaN; sw = NaN
                if nr > 0 && d3
                    am = norm3(mean3([cross3(rv[idx[j]], (dx[keep[j]], dy[keep[j]], dz[keep[j]])) for j in 1:nr])) / dt; wn = winding3(rv, idx); sw = 0.5 * norm3(sum3([cross3(rv[i], rv[i+1]) for i in idx]))
                elseif nr > 0
                    am = mean([((x[idx[j]] - qx[idx[j]]) * dy[keep[j]] - (y[idx[j]] - qy[idx[j]]) * dx[keep[j]]) / dt for j in 1:nr])
                    wn = sum(wrap_angle(atan(y[i+1] - qy[i+1], x[i+1] - qx[i+1]) - atan(y[i] - qy[i], x[i] - qx[i])) for i in idx) / (2pi)
                    sw = 0.5 * sum((x[i] - qx[i]) * (y[i+1] - qy[i+1]) - (y[i] - qy[i]) * (x[i+1] - qx[i+1]) for i in idx)
                end
                add2!(tid, row, epoch, name, "n16.angular_momentum", am, L * "^2/" * T, nr)
                add2!(tid, row, epoch, name, "n16.winding_number", wn, "turns", nr)
                add2!(tid, row, epoch, name, "n16.signed_swept_area", sw, L * "^2", nr)
                tt = filter(!isnan, tang); npos = count(>(eps), tt); nneg = count(<(-eps), tt)
                if d3
                    npos, nneg = chirality3(rv, idx); hand > 0 || ((npos, nneg) = (nneg, npos))
                end
                add2!(tid, row, epoch, name, "n16.handedness_index", (npos + nneg) > 0 ? (npos - nneg) / (npos + nneg) : NaN, "1", nr)
                lab3 = Dict(1 => "outward", 0 => "zero", -1 => "inward")
                for a in (1, 0, -1)
                    na = sum(cnt[(a, b)] for b in (1, 0, -1))
                    for b in (1, 0, -1)
                        add2!(tid, row, epoch, name, "n4.transition_matrix." * lab3[a] * "_to_" * lab3[b], na > 0 ? cnt[(a, b)] / na : NaN, "1", nr; need=2)
                    end
                end
                trn = turn[keep]
                ap = [abs(trn[j]) for j in 1:nr if rho[j] < -eps && !isnan(trn[j])]
                rc = [abs(trn[j]) for j in 1:nr if rho[j] > eps && !isnan(trn[j])]
                add2!(tid, row, epoch, name, "n6.klinokinesis_index", (!isempty(ap) && !isempty(rc)) ? mean(ap) - mean(rc) : NaN, "rad", nr; need=3)
                ct = NaN
                if nr > 0
                    cum = cumsum(-rho .* dt)
                    if cum[end] > eps
                        jj = findfirst(>=(cum[end] / 2 - eps), cum)
                        ct = (fr[idx[jj]] + 1 - f_lo) * dt
                    end
                end
                add2!(tid, row, epoch, name, "n6.commitment_time", ct, T, nr)
                commit[name] = (Float64(ct), isempty(dd) ? NaN : Float64(dd[1]), String(rf.scope))
                pe = NaN
                if nr >= 3
                    d_r = var(rho) * dt / 2.0
                    if d_r > EPS2
                        pe = abs(mean(rho)) * mean(dd) / d_r
                    end
                end
                add2!(tid, row, epoch, name, "n20.peclet_number", pe, "1", nr; need=3)
                qmap = Dict(q.frame[i] => (q.x[i], q.y[i], d3 ? q.z[i] : 0.0) for i in 1:nrow(q) if f_lo <= q.frame[i] <= f_hi)
                rser[name] = (scope=rf.scope, have=have, qx=qx, qy=qy, qz=qz, d=d, rho=Dict(fr[idx[j]] => rho[j] for j in 1:nr),
                              cls=Dict(fr[idx[j]] => cls[j] for j in 1:nr), qmap=qmap)
            end
            # ---- two references: anchor of scope unit, target of wider scope
            anchors = sort([k for (k, v) in rser if v.scope == "unit"]); targets = sort([k for (k, v) in rser if v.scope != "unit"])
            for an in anchors, tg in targets
                A = rser[an]; B = rser[tg]; ys = Float64[]; zs = Float64[]; tw = Float64[]
                for i in consec
                    (A.have[i] && A.have[i+1] && B.have[i] && B.have[i+1]) || continue
                    axx = B.qx[i+1] - A.qx[i+1]; axy = B.qy[i+1] - A.qy[i+1]; axz = B.qz[i+1] - A.qz[i+1]; la = len3(d3, axx, axy, axz)
                    la == 0 && continue
                    ex = axx / la; ey = axy / la
                    wx = (x[i+1] - A.qx[i+1]) - (x[i] - A.qx[i]); wy = (y[i+1] - A.qy[i+1]) - (y[i] - A.qy[i])
                    if d3
                        ew = (ex, ey, axz / la); wv = (wx, wy, (z[i+1] - A.qz[i+1]) - (z[i] - A.qz[i])); push!(ys, dot3(wv, ew) / dt); push!(zs, norm3(cross3(ew, wv)) / dt)
                    else
                        push!(ys, (wx * ex + wy * ey) / dt); push!(zs, abs(ex * wy - ey * wx) / dt)
                    end
                    ra = (A.d[i+1] - A.d[i]) / dt; rb = (B.d[i+1] - B.d[i]) / dt
                    (abs(ra) + abs(rb) > eps) && push!(tw, (ra + rb) / (abs(ra) + abs(rb)))
                end
                lab = an * ">" * tg; n2r = length(ys)
                add2!(tid, row, epoch, lab, "n6.axis_projected_velocity", n2r > 0 ? mean(ys) : NaN, LT, n2r)
                add2!(tid, row, epoch, lab, "n6.off_axis_rate", n2r > 0 ? mean(zs) : NaN, LT, n2r)
                add2!(tid, row, epoch, lab, "n6.tug_of_war_index", !isempty(tw) ? mean(tw) : NaN, "1", n2r)
            end
            push!(get!(store, (tr.subject_id, tr.unit_id, epoch, f_lo, f_hi), Any[]),
                  (tid=tid, fr=fr, x=x, y=y, z=z, steps=Dict(fr[consec[j]] => (dx[j], dy[j], dz[j], sp[j]) for j in 1:ns), refs=rser, kind=row.data_kind,
                   cells=cells, ms=ns > 0 ? mean(sp) : NaN, commit=commit, sx=x[consec], sy=y[consec], sz=z[consec], sdx=dx, sdy=dy, sdz=dz, ssp=sp, sf=fr[consec]))
        end
    end
    # ------------------------------------------------------------ metrics of a unit (level N9)
    umet = NamedTuple[]
    function addu!(k, ref, metric, value, unit, n, kind; need=1)
        v = Float64(value)
        push!(umet, (dataset_id=dsid, subject_id=k[1], unit_id=k[2], epoch=k[3], reference=ref, metric=metric, value=v, unit=unit, n=Int(n),
                     na_reason=!isnan(v) ? "" : (n < need ? "too_few_steps" : "not_defined_for_epoch"), mode="standard", data_kind=kind))
    end
    for k in sort(collect(keys(store)))
        tl = sort(store[k], by=t -> t.tid); f_lo, f_hi = k[4], k[5]; kind = tl[1].kind
        FF = sort(unique(vcat([collect(keys(t.steps)) for t in tl]...)))
        addu!(k, "", "n9.active_protrusion_count", !isempty(FF) ? mean([count(t -> haskey(t.steps, f) && t.steps[f][4] > 0, tl) for f in FF]) : NaN, "count", length(FF), kind)
        dur = (f_hi - f_lo + 1) * dt
        addu!(k, "", "n9.protrusion_birth_rate", count(t -> t.fr[1] > f_lo, tl) / dur, "1/" * T, length(tl), kind)
        addu!(k, "", "n9.protrusion_death_rate", count(t -> t.fr[end] < f_hi, tl) / dur, "1/" * T, length(tl), kind)
        anchors = sort(unique([nm for t in tl for (nm, r) in t.refs if r.scope == "unit"]))
        for an in anchors
            geo = Dict{Int,Vector{NTuple{4,Float64}}}()
            for t in tl
                haskey(t.refs, an) || continue
                r = t.refs[an]
                for i in 1:length(t.fr)
                    if r.have[i] && r.d[i] > 0
                        push!(get!(geo, t.fr[i], NTuple{4,Float64}[]), (t.x[i] - r.qx[i], t.y[i] - r.qy[i], t.z[i] - r.qz[i], r.d[i]))
                    end
                end
            end
            pol = Float64[]; ord = Float64[]; cov = Float64[]
            for f in sort(collect(keys(geo)))
                g = geo[f]
                length(g) < 2 && continue
                if d3
                    push!(pol, norm3(sum3(g)) / sum(a[4] for a in g)); u3 = V3[(a[1], a[2], a[3]) ./ a[4] for a in g]
                    push!(ord, norm3(mean3(u3))); push!(cov, (1 + cos(largest_empty_cap(u3))) / 2)
                    continue
                end
                push!(pol, hypot(sum(a[1] for a in g), sum(a[2] for a in g)) / sum(a[4] for a in g))
                ang = sort([atan(a[2], a[1]) for a in g])
                push!(ord, hypot(mean(cos.(ang)), mean(sin.(ang))))
                gaps = vcat(diff(ang), 2pi - (ang[end] - ang[1]))
                push!(cov, 1 - maximum(gaps) / (2pi))
            end
            addu!(k, an, "n9.polarity_vector", !isempty(pol) ? mean(pol) : NaN, "1", length(pol), kind)
            addu!(k, an, "n9.polarization_order", !isempty(ord) ? mean(ord) : NaN, "1", length(ord), kind)
            addu!(k, an, "n9.angular_coverage", !isempty(cov) ? mean(cov) : NaN, "1", length(cov), kind)
            rs = [t.refs[an] for t in tl if haskey(t.refs, an) && !isempty(t.refs[an].rho)]
            cors = Float64[]; kap = Float64[]
            for a in 1:length(rs), b in (a+1):length(rs)
                cm = sort(collect(intersect(keys(rs[a].rho), keys(rs[b].rho))))
                length(cm) < 3 && continue
                va = [rs[a].rho[f] for f in cm]; vb = [rs[b].rho[f] for f in cm]
                if pv(va) > EPS2 && pv(vb) > EPS2
                    push!(cors, mean((va .- mean(va)) .* (vb .- mean(vb))) / sqrt(pv(va) * pv(vb)))
                end
                ca = [rs[a].cls[f] for f in cm]; cb = [rs[b].cls[f] for f in cm]
                po = mean(ca .== cb); pe = sum(mean(ca .== z) * mean(cb .== z) for z in (1, 0, -1))
                (1 - pe > 1e-9) && push!(kap, (po - pe) / (1 - pe))
            end
            addu!(k, an, "n9.tip_cross_correlation", !isempty(cors) ? mean(cors) : NaN, "1", length(cors), kind)
            addu!(k, an, "n9.synchrony_index", !isempty(kap) ? mean(kap) : NaN, "1", length(kap), kind)
            comp = NaN; ncm = 0
            if length(rs) >= 2
                cm = sort(collect(intersect([keys(r.rho) for r in rs]...))); ncm = length(cm)
                if ncm >= 3
                    den_c = sum(var([r.rho[f] for f in cm]) for r in rs)
                    if den_c > EPS2
                        comp = var([sum(r.rho[f] for r in rs) for f in cm]) / den_c
                    end
                end
            end
            addu!(k, an, "n9.extension_retraction_compensation", comp, "1", ncm, kind; need=3)
            qmap = first(t.refs[an].qmap for t in tl if haskey(t.refs, an))
            num = 0.0; den_s = 0.0; nf = 0
            for f in FF
                (haskey(qmap, f) && haskey(qmap, f + 1)) || continue
                st = [t.steps[f] for t in tl if haskey(t.steps, f)]
                mx = mean([a[1] for a in st]); my = mean([a[2] for a in st]); mz = mean([a[3] for a in st])
                num += (qmap[f+1][1] - qmap[f][1]) * mx + (qmap[f+1][2] - qmap[f][2]) * my + (qmap[f+1][3] - qmap[f][3]) * mz; den_s += mx^2 + my^2 + mz^2; nf += 1
            end
            addu!(k, an, "n9.soma_tip_coupling", (nf > 0 && den_s > EPS2) ? num / den_s : NaN, "1", nf, kind)
        end
    end
    # ------------------------------------------------------------ territory of a unit, field of a subject, response of a track
    fmet = NamedTuple[]
    function addf!(subject, epoch, ref, metric, value, unit, n, kind; need=1)
        v = Float64(value)
        push!(fmet, (dataset_id=dsid, subject_id=subject, epoch=epoch, reference=ref, metric=metric, value=v, unit=unit, n=Int(n),
                     na_reason=!isnan(v) ? "" : (n < need ? "too_few_steps" : "not_defined_for_epoch"), mode="standard", data_kind=kind))
    end
    fields = Dict{Tuple{String,String},Vector{Any}}()
    for k in sort(collect(keys(store)))
        tl = sort(store[k], by=t -> t.tid); kind = tl[1].kind
        byf = Dict{Int,Set{NTuple{3,Int}}}()
        for t in tl, i in 1:length(t.fr)
            push!(get!(byf, t.fr[i], Set{NTuple{3,Int}}()), t.cells[i])
        end
        allc = union(values(byf)...)
        px = vcat([t.x for t in tl]...); py = vcat([t.y for t in tl]...)
        ha_u = length(px) < 2 ? NaN : d3 ? hull3(points3(px, py, vcat([t.z for t in tl]...))).volume : hull(px, py)[1]
        addu!(k, "", "n10.territory_coverage", (!isnan(ha_u) && ha_u > EPS2) ? length(allc) * GRID^nd / ha_u : NaN, "1", length(px), kind)
        acc = Set{NTuple{3,Int}}(); tsv = NaN
        for f in sort(collect(keys(byf)))
            union!(acc, byf[f])
            if length(acc) >= HALF * length(allc) - 1e-12
                tsv = (f - k[4]) * dt
                break
            end
        end
        addu!(k, "", "n10.full_surveillance_time", tsv, T, length(allc), kind)
        push!(get!(fields, (k[1], k[3]), Any[]), (unit=k[2], allc=allc, tl=tl))
    end
    for fk in sort(collect(keys(fields)))
        us = sort(fields[fk], by=u -> u.unit); kind = us[1].tl[1].kind; subject, epoch = fk
        ov = Float64[length(intersect(us[a].allc, us[b].allc)) / length(union(us[a].allc, us[b].allc)) for a in 1:length(us) for b in (a+1):length(us)]
        addf!(subject, epoch, "", "n10.territory_overlap", isempty(ov) ? NaN : mean(ov), "1", length(ov), kind)
        tips_ = sort([t for u in us for t in u.tl], by=t -> t.tid)
        mt = [t for t in tips_ if !isnan(t.ms)]; mor = NaN
        if length(mt) >= 3
            z = Float64[t.ms for t in mt]; z = z .- mean(z); cx = Float64[mean(t.x) for t in mt]; cy = Float64[mean(t.y) for t in mt]; cz = Float64[mean(t.z) for t in mt]
            num = 0.0; w = 0.0
            for a in 1:length(mt), b in 1:length(mt)
                a == b && continue
                dist = len3(d3, cx[a] - cx[b], cy[a] - cy[b], cz[a] - cz[b])
                if dist > EPS_ZERO
                    num += z[a] * z[b] / dist; w += 1.0 / dist
                end
            end
            if sum(z .^ 2) > EPS2 && w > 0
                mor = (length(mt) / w) * num / sum(z .^ 2)
            end
        end
        addf!(subject, epoch, "", "n10.speed_spatial_autocorrelation", mor, "1", length(mt), kind; need=3)
        X = Float64[v for t in tips_ for v in t.sx]; Y = Float64[v for t in tips_ for v in t.sy]
        DX = Float64[v for t in tips_ for v in t.sdx]; DY = Float64[v for t in tips_ for v in t.sdy]; div = NaN
        if d3 && length(X) >= 4
            Pc = [X .- mean(X), Y .- mean(Y)]; Z = Float64[v for t in tips_ for v in t.sz]; push!(Pc, Z .- mean(Z)); DZ = Float64[v for t in tips_ for v in t.sdz]
            G3 = ntuple(i -> ntuple(j -> sum(Pc[i] .* Pc[j]), 3), 3); a3 = [solve3(G3, ntuple(i -> sum(Pc[i] .* W), 3)) for W in (DX, DY, DZ)]
            a3[1] === nothing || (div = (a3[1][1] + a3[2][2] + a3[3][3]) / dt)
        elseif !d3 && length(X) >= 3
            xc = X .- mean(X); yc = Y .- mean(Y); sxx = sum(xc .^ 2); syy = sum(yc .^ 2); sxy = sum(xc .* yc); det = sxx * syy - sxy^2
            if sxx > EPS2 && syy > EPS2 && det > 1e-9 * sxx * syy
                div = ((syy * sum(xc .* DX) - sxy * sum(yc .* DX)) / det + (sxx * sum(yc .* DY) - sxy * sum(xc .* DY)) / det) / dt
            end
        end
        addf!(subject, epoch, "", "n10.velocity_divergence", div, "1/" * T, length(X), kind; need=3)
        for rn in sort(unique(String[nm for t in tips_ for (nm, c) in t.commit if c[3] != "unit"]))
            pr = [t.commit[rn] for t in tips_ if haskey(t.commit, rn) && !isnan(t.commit[rn][1])]
            fs = NaN
            if length(pr) >= 3
                xs = Float64[c[1] for c in pr]; ys = Float64[c[2] for c in pr]; vx = sum((xs .- mean(xs)) .^ 2)
                if vx > EPS2
                    fs = sum((xs .- mean(xs)) .* (ys .- mean(ys))) / vx
                end
            end
            addf!(subject, epoch, rn, "n10.recruitment_front_speed", fs, LT, length(pr), kind; need=3)
        end
    end
    bytid = Dict{String,Dict{String,Any}}()
    for k in keys(store), t in store[k]
        get!(bytid, String(t.tid), Dict{String,Any}())[k[3]] = (k=k, t=t)
    end
    for tid in sort(collect(keys(bytid)))
        haskey(bytid[tid], "post") || continue
        bp = bytid[tid]["post"]; rowp = (subject_id=bp.k[1], unit_id=bp.k[2], data_kind=bp.t.kind)
        post = bp.t.ssp; pf = bp.t.sf
        base = haskey(bytid[tid], "baseline") ? bytid[tid]["baseline"].t.ssp : Float64[]
        gain = NaN; lat = NaN
        if !isempty(base) && !isempty(post)
            mb = mean(base)
            if mb > EPS_ZERO
                gain = mean(post) / mb - 1
            end
            blo = minimum(base); bhi = maximum(base)
            j = findfirst(v -> v > bhi + eps || v < blo - eps, post)
            if j !== nothing
                lat = (pf[j] - bp.k[4] + 1) * dt
            end
        end
        add2!(tid, rowp, "post", "", "n12.response_gain", gain, "1", length(post))
        add2!(tid, rowp, "post", "", "n12.response_latency", lat, T, length(post))
    end
    # ------------------------------------------------------------ metrology of the data set (level N0)
    od = sort(obs, [:track_id, :frame]); no = nrow(od)
    qv = Float64[]; jit = Dict{String,Vector{Float64}}(); jsub = Dict{String,Vector{String}}(); jitz = Dict{String,Vector{Float64}}(); qvz = Float64[]; ownz = Dict{String,Float64}(); own = Dict{String,Float64}()
    for i in 2:no
        (od.track_id[i] == od.track_id[i-1] && od.frame[i] - od.frame[i-1] == 1) || continue
        ax = abs(od.x[i] - od.x[i-1]); ay = abs(od.y[i] - od.y[i-1])
        ax > eps && push!(qv, ax); ay > eps && push!(qv, ay)
        sj = string(od.subject_id[i]); for w in (ax, ay); w > eps && (own[sj] = min(get(own, sj, Inf), w)); end
        if d3
            az = abs(od.z[i] - od.z[i-1]); az > eps && (push!(qvz, az); ownz[sj] = min(get(ownz, sj, Inf), az))
            startswith(od.role[i], "reference:") && push!(get!(jitz, replace(od.role[i], r"^reference:" => ""), Float64[]), az)
        end
        if startswith(od.role[i], "reference:")
            push!(get!(jit, replace(od.role[i], r"^reference:" => ""), Float64[]), hypot(ax, ay)); push!(get!(jsub, replace(od.role[i], r"^reference:" => ""), String[]), sj)
        end
    end
    mrow = NamedTuple[(quantity="n0.quantization_step", reference="", value=isempty(qv) ? NaN : minimum(qv), unit=L, n=length(qv))]
    q_ = isempty(qv) ? NaN : minimum(qv); lat = Dict{String,Float64}()
    for s in sort(unique(string.(od.subject_id)))
        at = string.(od.subject_id) .== s; v = vcat(od.x[at], od.y[at]); lat[s] = recording_lattice(v, get(own, s, NaN), q_)
        push!(mrow, (quantity="n0.recording_lattice", reference=s, value=lat[s], unit=L, n=length(v)))
    end
    qz_ = isempty(qvz) ? NaN : minimum(qvz); latz = Dict{String,Float64}()
    if d3                                           # the spacing of the planes is a lattice of its own
        push!(mrow, (quantity="n0.quantization_step.z", reference="", value=qz_, unit=L, n=length(qvz)))
        for s in sort(unique(string.(od.subject_id)))
            v = od.z[string.(od.subject_id) .== s]; latz[s] = recording_lattice(v, get(ownz, s, NaN), qz_)
            push!(mrow, (quantity="n0.recording_lattice.z", reference=s, value=latz[s], unit=L, n=length(v)))
        end
    end
    for nm in sort(collect(keys(jit)))
        st = jit[nm]; qs = [lat[s] > 0 ? lat[s] : q_ for s in jsub[nm]]; pc = [(count(==(u), qs), chance_unmoved(sqrt(mean(st[qs .== u] .^ 2)), u)) for u in sort(unique(filter(isfinite, qs)))]; good = [p for p in pc if !isnan(p[2])]
        chance = isempty(good) ? NaN : sum(k * c for (k, c) in good) / sum(first, pc)
        if d3
            sz = jitz[nm]; push!(mrow, (quantity="n0.reference_jitter.rms_step_plane", reference=nm, value=sqrt(mean(st .^ 2)), unit=L, n=length(st)))
            push!(mrow, (quantity="n0.reference_jitter.rms_step_z", reference=nm, value=sqrt(mean(sz .^ 2)), unit=L, n=length(st)))
            qsz = [latz[s] > 0 ? latz[s] : (isnan(qz_) ? 0.0 : qz_) for s in jsub[nm]]; kn = 0; pn = 0.0
            for (a, b) in sort(unique([(a, b) for (a, b) in zip(qs, qsz) if isfinite(a)]))      # plane and z are unmoved together
                at = (qs .== a) .& (qsz .== b); c1 = chance_unmoved(sqrt(mean(st[at] .^ 2)), a); rz = sqrt(mean(sz[at] .^ 2)); c2 = rz <= eps ? 1.0 : sqrt(chance_unmoved(rz * sqrt(2), b))
                kn += count(at); isnan(c1) || (pn += count(at) * c1 * c2)
            end
            chance = kn > 0 && !isnan(chance) ? pn / kn : NaN; st = sqrt.(st .^ 2 .+ sz .^ 2)
        end
        push!(mrow, (quantity="n0.reference_jitter.rms_step", reference=nm, value=sqrt(mean(st .^ 2)), unit=L, n=length(st)))
        push!(mrow, (quantity="n0.reference_jitter.share_of_steps_moved", reference=nm, value=mean(st .> eps), unit="1", n=length(st)))
        push!(mrow, (quantity="n0.reference_jitter.unmoved_by_chance", reference=nm, value=chance, unit="1", n=length(st)))
    end
    for nm in sort(collect(keys(nshare)))
        a_, b_ = nshare[nm]; push!(mrow, (quantity="n0.reference_noise_share.range_rate", reference=nm, value=length(a_) >= 2 && pv(a_) > EPS2 ? pv(b_) / pv(a_) : NaN, unit="1", n=length(a_)))
    end
    v1, v2, nf_ = card_drift(obs, dt, d3); tg = [od.frame[i] - od.frame[i-1] for i in 2:no if od.track_id[i] == od.track_id[i-1] && od.role[i] == "tip"]
    push!(mrow, (quantity="n0.field_drift.rms_speed", reference="", value=v1, unit=L * "/" * T, n=nf_)); push!(mrow, (quantity="n0.field_drift.net_speed", reference="", value=v2, unit=L * "/" * T, n=nf_))
    push!(mrow, (quantity="n0.effective_temporal_resolution", reference="", value=isempty(tg) ? NaN : 2dt * mean(tg), unit=T, n=length(tg)))
    S = isempty(steps) ? DataFrame() : sort(DataFrame(steps), [:track_id, :epoch, :frame0])
    R = isempty(sref) ? DataFrame() : sort(DataFrame(sref), [:track_id, :epoch, :reference, :frame0])
    M = sort(DataFrame(met), [:track_id, :epoch, :reference, :metric])
    U = isempty(umet) ? DataFrame() : sort(DataFrame(umet), [:unit_id, :epoch, :reference, :metric])
    Q = sort(DataFrame(mrow), [:quantity, :reference])
    Fd = isempty(fmet) ? DataFrame() : sort(DataFrame(fmet), [:subject_id, :epoch, :reference, :metric])
    Cv = isempty(curves) ? DataFrame() : sort(DataFrame(curves), [:track_id, :epoch, :curve, :lag])
    drow = NamedTuple[]
    for (key, c) in dcount
        sj, ep, rf_, nm, b = key
        if startswith(nm, "n5.displacement")
            lo, hi, un = b * BIN_L, (b + 1) * BIN_L, L
        elseif nm == "n1.range_rate"
            lo, hi, un = b * BIN_L / dt, (b + 1) * BIN_L / dt, LT
        elseif nm == "n0.gap_length_spectrum"
            lo, hi, un = Float64(b), Float64(b), "frame"
        else
            lo, hi, un = -pi + b * BIN_A, -pi + (b + 1) * BIN_A, "rad"
        end
        push!(drow, (dataset_id=dsid, subject_id=sj, epoch=ep, reference=rf_, distribution=nm, bin=b, lower=lo, upper=hi, count=c, unit=un, data_kind=dkind[key]))
    end
    Dd = isempty(drow) ? DataFrame() : sort(DataFrame(drow), [:subject_id, :epoch, :reference, :distribution, :bin])
    dr = mrg32k3a((RNG_SEED, RNG_SEED, RNG_SEED, RNG_SEED, RNG_SEED, RNG_SEED), 3) .* MRG_NORM
    St = sort(DataFrame(quantity=["mrg32k3a.draw1", "mrg32k3a.draw2", "mrg32k3a.draw3", "normal.two_sided.z1", "student_t.two_sided.t2_df2"],
                        value=[dr[1], dr[2], dr[3], erfc(1 / sqrt(2.0)), beta_inc(1.0, 0.5, 2.0 / 6.0)[1]]), :quantity)
    Sm, Ct = !summaries ? (DataFrame(), DataFrame()) : infer([(M, "track"), (U, "unit"), (Fd, "subject")], ds.subjects, get(ds.acq, "contrasts", nothing))
    return (summaries=Sm, contrasts=Ct, steps=S, steps_reference=R, track_metrics_long=M, unit_metrics_long=U, metrology=Q, field_metrics_long=Fd, curves=Cv, distributions=Dd, selftest=St)
end

# ------------------------------------------------------------------ summaries and contrasts between groups
const BOOT_B = 999; const PERM_B = 999; const PERM_EXACT_MAX = 10000
const IDX = Dict{Any,Matrix{Int}}()
function boot_indices(n::Int, stream::Int)
    get!(IDX, (:b, n, stream)) do
        s = RNG_SEED
        D = mrg32k3a((s, s + n, s + stream, s + 1, s, s + n), 20 + BOOT_B * n)[21:end]
        [Int(D[(b-1)*n+j] % n) + 1 for b in 1:BOOT_B, j in 1:n]
    end
end
function perm_indices(N::Int)
    get!(IDX, (:p, N)) do
        s = RNG_SEED
        D = mrg32k3a((s + 2, s, s + N, s + N, s, s), 20 + PERM_B * (N - 1))[21:end]
        P = zeros(Int, PERM_B, N); k = 0
        for b in 1:PERM_B
            p = collect(1:N)
            for i in (N-1):-1:1
                k += 1; j = Int(D[k] % (i + 1))
                p[i+1], p[j+1] = p[j+1], p[i+1]
            end
            P[b, :] = p
        end
        P
    end
end
function comb_indices(N::Int, k::Int)
    get!(IDX, (:c, N, k)) do
        out = Vector{Vector{Int}}(); c = collect(1:k)
        while true
            push!(out, copy(c)); i = k
            while i >= 1 && c[i] == N - k + i
                i -= 1
            end
            i == 0 && break
            c[i] += 1
            for j in (i+1):k
                c[j] = c[j-1] + 1
            end
        end
        permutedims(reduce(hcat, out))
    end
end
function qtl(s::AbstractVector{Float64}, p::Float64)
    h = (length(s) - 1) * p; lo = Int(floor(h)); hi = min(lo + 1, length(s) - 1)
    return s[lo+1] + (h - lo) * (s[hi+1] - s[lo+1])
end
rowmean(A) = vec(mean(A, dims=2))
rowvar(A) = vec(var(A, dims=2))
function boot_ci(v::Vector{Float64})
    length(v) < 3 && return (NaN, NaN)
    m = sort(rowmean(v[boot_indices(length(v), 0)]))
    return (qtl(m, 0.05), qtl(m, 0.95))
end

# index pairs (first, second) among the groups present; every pair with no declared contrasts, else the declared ones only
function contrast_pairs(gs, contrasts)
    contrasts === nothing || isempty(contrasts) || return [(findfirst(==(c["first"]), gs), findfirst(==(c["second"]), gs)) for c in contrasts if c["first"] in gs && c["second"] in gs]
    return [(ia, ib) for ia in 1:length(gs) for ib in (ia+1):length(gs)]
end
function check_contrasts(contrasts, groups)
    contrasts === nothing && return
    for c in contrasts
        (c["first"] in groups && c["second"] in groups && c["first"] != c["second"]) || error("declared contrast $(c["second"]) minus $(c["first"]) names a group that is absent or one group twice")
    end
end

function infer(tables, subjects, contrasts=nothing)
    gcol = [c for c in names(subjects) if !(c in ("dataset_id", "subject_id"))][1]
    grp = Dict(String(subjects.subject_id[i]) => string(subjects[i, gcol]) for i in 1:nrow(subjects))
    gorder = unique([string(subjects[i, gcol]) for i in 1:nrow(subjects)])   # order of the subjects table; a contrast is later minus earlier
    check_contrasts(contrasts, gorder)
    srow = NamedTuple[]; crow = NamedTuple[]
    for (T_, uname) in tables
        nrow(T_) == 0 && continue
        cells = Dict{Tuple{String,String,String},Any}()
        for r in eachrow(T_)
            haskey(grp, String(r.subject_id)) || continue
            c = get!(cells, (String(r.epoch), String(r.reference), String(r.metric))) do
                (unit=String(r.unit), kind=String(r.data_kind), g=Dict{String,Vector{Float64}}())
            end
            push!(get!(c.g, grp[String(r.subject_id)], Float64[]), r.value)
        end
        for ((ep, rf, met), c) in cells
            gs = [g for g in gorder if haskey(c.g, g)]; vv = Dict{String,Vector{Float64}}()
            for g in gs
                raw = c.g[g]; v = sort(filter(!isnan, raw)); vv[g] = v; n = length(v); lo, hi = boot_ci(v)
                push!(srow, (group=g, epoch=ep, reference=rf, metric=met, unit=c.unit, n_tracks=n, n_missing=length(raw) - n, mean=n > 0 ? mean(v) : NaN,
                             sd=n > 1 ? std(v) : NaN, median=n > 0 ? qtl(v, 0.5) : NaN, q25=n > 0 ? qtl(v, 0.25) : NaN, q75=n > 0 ? qtl(v, 0.75) : NaN,
                             ci90_low=lo, ci90_high=hi, unit_of_inference=uname, data_kind=c.kind))
            end
            for (ia, ib) in contrast_pairs(gs, contrasts)
                a = vv[gs[ia]]; b = vv[gs[ib]]; n1 = length(a); n2 = length(b)
                (n1 < 3 || n2 < 3) && continue
                pool = sort(vcat(a, b)); N = n1 + n2; tot = sum(pool); thr = 1e-9 * max(1.0, abs(tot / N)); J_ = 1 - 3 / (4 * (N - 2) - 1)
                d = mean(b) - mean(a); sp_ = sqrt(((n1 - 1) * var(a) + (n2 - 1) * var(b)) / (N - 2)); gh = sp_ > thr ? J_ * d / sp_ : NaN
                A = a[boot_indices(n1, 0)]; Bm = b[boot_indices(n2, 1)]
                db = rowmean(Bm) .- rowmean(A); sb = sqrt.(((n1 - 1) .* rowvar(A) .+ (n2 - 1) .* rowvar(Bm)) ./ (N - 2))
                gb = sort([J_ * db[i] / sb[i] for i in 1:BOOT_B if sb[i] > thr]); db = sort(db)
                tol = 1e-9 * max(1e-300, mean(abs.(pool))); ncomb = binomial(big(N), big(n1))
                if ncomb <= PERM_EXACT_MAX
                    sa = vec(sum(pool[comb_indices(N, n1)], dims=2)); kindn = "exact"; nrel = Int(ncomb)
                    cnt = count(x -> abs((tot - x) / n2 - x / n1) >= abs(d) - tol, sa); pp = cnt / nrel; fl = (n1 == n2 ? 2 : 1) / nrel
                else
                    sa = vec(sum(pool[perm_indices(N)[:, 1:n1]], dims=2)); kindn = "monte_carlo"; nrel = PERM_B
                    cnt = count(x -> abs((tot - x) / n2 - x / n1) >= abs(d) - tol, sa); pp = (1 + cnt) / (PERM_B + 1); fl = 1 / (PERM_B + 1)
                end
                w1 = 0.0
                for k in 1:(N-1)
                    w1 += abs(searchsortedlast(a, pool[k]) / n1 - searchsortedlast(b, pool[k]) / n2) * (pool[k+1] - pool[k])
                end
                push!(crow, (contrast=gs[ib] * " minus " * gs[ia], epoch=ep, reference=rf, metric=met, unit=c.unit, n_first=n1, n_second=n2, difference=d,
                             difference_ci90_low=qtl(db, 0.05), difference_ci90_high=qtl(db, 0.95), hedges_g=gh,
                             g_ci90_low=isempty(gb) ? NaN : qtl(gb, 0.05), g_ci90_high=isempty(gb) ? NaN : qtl(gb, 0.95),
                             median_difference=qtl(b, 0.5) - qtl(a, 0.5), wasserstein_1=w1, permutation_p=pp, p_floor=fl, relabellings=nrel, null_kind=kindn,
                             unit_of_inference=uname, data_kind=c.kind))
            end
        end
    end
    S = isempty(srow) ? DataFrame() : sort(DataFrame(srow), [:unit_of_inference, :group, :epoch, :reference, :metric])
    C = isempty(crow) ? DataFrame() : sort(DataFrame(crow), [:unit_of_inference, :contrast, :epoch, :reference, :metric])
    return S, C
end

function write_tables(res, out::AbstractString)
    mkpath(out)
    for k in keys(res)
        d = copy(res[k])
        if nrow(d) == 0
            write(joinpath(out, string(k) * ".csv"), "\n"); continue
        end
        for c in names(d)
            if eltype(d[!, c]) <: AbstractFloat
                d[!, c] = [isnan(v) ? missing : v for v in d[!, c]]
            end
        end
        CSV.write(joinpath(out, string(k) * ".csv"), d; missingstring="")
    end
end

# ------------------------------------------------------------------ the instrument twin (see python/ephemeris_nav/twin.py for the definition)
const TWIN_PARAMS = ("frame_step", "sigma", "sigma_reference", "quantum", "p_gap", "seed", "replicate"); const TWIN_PARAMS_Z = ("sigma_z", "sigma_z_reference", "quantum_z")
function twin(ds, params::AbstractDict)
    d3 = in_space(ds.acq); known = d3 ? (TWIN_PARAMS..., TWIN_PARAMS_Z...) : TWIN_PARAMS; odd = sort([string(k) for k in keys(params) if !(string(k) in known)])
    isempty(odd) || error("the instrument twin has no parameter $(join(odd, ", ")); it has $(join(known, ", "))")
    g_(k, d) = (haskey(params, k) && params[k] !== nothing) ? params[k] : d
    k = Int(g_("frame_step", 1)); s = Float64(g_("seed", 12345)); r = Float64(g_("replicate", 0))
    sig_t = Float64(g_("sigma", 0.0)); sig_r = Float64(g_("sigma_reference", sig_t)); qm = g_("quantum", 0.0); pg = Float64(g_("p_gap", 0.0))
    zt = Float64(g_("sigma_z", sig_t)); zr = Float64(g_("sigma_z_reference", g_("sigma_reference", nothing) === nothing ? zt : sig_r)); qmz = g_("quantum_z", 0.0); nu = d3 ? 5 : 3      # draws of a mark
    obs = ds.obs; f0 = minimum(obs.frame); parts = DataFrame[]
    ids = sort(unique(obs.track_id))
    for (i, tid) in enumerate(ids)
        g = sort(obs[obs.track_id .== tid, :], :frame); g = g[mod.(g.frame .- f0, k) .== 0, :]
        n = nrow(g); n == 0 && continue
        q = Float64(qm isa AbstractDict ? get(qm, string(g.subject_id[1]), 0.0) : qm)
        u = mrg32k3a((s + r, s + i, s, s + 7, s + r, s + i), 20 + nu * n)[21:end] .* MRG_NORM
        u1 = u[1:nu:end]; u2 = u[2:nu:end]; u3 = u[3:nu:end]
        rad = sqrt.(-2 .* log.(u1)); sd = [g.role[j] == "tip" ? sig_t : sig_r for j in 1:n]
        x = g.x .+ sd .* rad .* cos.(2pi .* u2); y = g.y .+ sd .* rad .* sin.(2pi .* u2)
        if q > 0
            x = q .* floor.(x ./ q .+ 0.5); y = q .* floor.(y ./ q .+ 0.5)
        end
        if d3
            qk = Float64(qmz isa AbstractDict ? get(qmz, string(g.subject_id[1]), 0.0) : qmz)
            z = g.z .+ [g.role[j] == "tip" ? zt : zr for j in 1:n] .* sqrt.(-2.0 .* log.(u[4:nu:end])) .* cos.(2.0 .* pi .* u[5:nu:end]); g.z = qk > 0 ? qk .* floor.(z ./ qk .+ 0.5) : z
        end
        g.x = x; g.y = y; g.frame = f0 .+ div.(g.frame .- f0, k); g.data_kind .= "in_silico"
        push!(parts, g[[!(g.role[j] == "tip" && u3[j] < pg) for j in 1:n], :])
    end
    o = isempty(parts) ? obs[1:0, :] : vcat(parts...)
    ev = copy(ds.events)
    if nrow(ev) > 0
        ev.frame = f0 .+ cld.(ev.frame .- f0, k)
    end
    acq = copy(ds.acq); acq["frame_interval"] = Float64(acq["frame_interval"]) * k; acq["data_kind"] = "in_silico"
    acq["causal_use"] = "the positions of $(get(ds.acq, "dataset_id", "a data set")) seen through the instrument twin; conditional on the twin and its parameters"
    acq["twin"] = Dict("frame_step" => k, "sigma" => sig_t, "sigma_reference" => sig_r, "quantum" => qm, "p_gap" => pg, "seed" => s, "replicate" => r)
    d3 && merge!(acq["twin"], Dict("sigma_z" => zt, "sigma_z_reference" => zr, "quantum_z" => qmz))
    return (obs=o, tracks=ds.tracks, subjects=ds.subjects, events=ev, acq=acq)
end

function write_twin(tw, out::AbstractString)
    mkpath(out)
    CSV.write(joinpath(out, "observations.csv"), tw.obs)
    CSV.write(joinpath(out, "tracks.csv"), tw.tracks); CSV.write(joinpath(out, "subjects.csv"), tw.subjects)
    nrow(tw.events) > 0 && CSV.write(joinpath(out, "events.csv"), tw.events)
    open(joinpath(out, "acquisition.json"), "w") do io
        JSON.print(io, tw.acq, 1)
    end
end

# ------------------------------------------------------------------ simulators, rung 1 of the model ladder: kinematic walks
# Every model emits canonical tables at a fine output step h (data_kind in_silico) that the instrument twin then subsamples and
# degrades. Random numbers: MRG32k3a, one stream per track (seed s, track index i from 1: (s, s + i, s + 11, s + 13, s, s + i)),
# 20 draws discarded; normal deviates by Box-Muller in pairs. Every model starts in its stationary state.
# Every simulator takes n_dim in its parameters: 2 (the default) or 3. With 3 the same model runs in space: noise and velocities have a
# third axis with the same diffusion D per axis, directions are uniform on the sphere, z is written, and acquisition.json says n_dim 3.
struct Stream
    u::Vector{Float64}
    pos::Base.RefValue{Int}
end
Stream(seed::NTuple{6,<:Real}, n::Integer) = Stream(mrg32k3a(Float64.(seed), 20 + n)[21:end] .* MRG_NORM, Ref(0))
function uniform!(st::Stream)
    st.pos[] += 1
    return st.u[st.pos[]]
end
function normal2!(st::Stream)
    u1 = uniform!(st); u2 = uniform!(st); r = sqrt(-2 * log(u1))
    return r * cos(2pi * u2), r * sin(2pi * u2)
end

"Three normal deviates (two pairs; the fourth is not used)."
function normal3!(st::Stream)
    a, b = normal2!(st); c, _ = normal2!(st)
    return (a, b, c)
end
"True for a simulation in space, from n_dim in the parameters."
function sim_space(p)
    n = get(p, "n_dim", 2); n in (2, 3) || error("n_dim must be 2 or 3")
    return n == 3
end
"A direction uniform on the sphere, or in the part j of n of equal area (azimuth first, then the height)."
function sphere_direction!(st::Stream, j=1, n=1)
    a = 2pi * uniform!(st); c = 1 - 2 * (j - 1 + uniform!(st)) / n; s = sqrt(max(1 - c^2, 0.0))
    return (s * cos(a), s * sin(a), c)
end
"Observations with the column z before data_kind, and the two fields of acquisition.json that say so; in the plane both stay as they are."
sim_obs(rows, Zs, d3) = (o = DataFrame(rows); d3 && insertcols!(o, :data_kind, :z => Zs); o)
sim_acq(acq, d3) = d3 ? merge(acq, Dict("n_dim" => 3, "z_orientation" => "into_sample")) : acq

"""The models of simulate_tip in space. persistent and biased: S^2 stays the mean square speed, now S^2/3 per axis. tether: D per axis, the
same on three axes. run_pause: run directions uniform on the sphere."""
function simulate_tip3(model::String, p::AbstractDict, n_out::Int, h::Float64, st::Stream)
    P3 = fill((0.0, 0.0, 0.0), n_out); x = (0.0, 0.0, 0.0)
    if model in ("persistent", "biased")
        S = Float64(p["S"]); P = Float64(p["P"]); u = (model == "biased" ? Float64(p["u"]) : 0.0, 0.0, 0.0); nsub = Int(get(p, "substeps", 25))
        hs = h / nsub; a = exp(-hs / P); b = S / sqrt(3) * sqrt(1 - a^2); v = (S / sqrt(3)) .* normal3!(st)
        for j in 2:n_out
            for _ in 1:nsub
                w = a .* v .+ b .* normal3!(st); x = x .+ (v .+ w) ./ 2 .* hs .+ u .* hs; v = w
            end
            P3[j] = x
        end
    elseif model == "tether"
        k = Float64(p["k"]); D = Float64(p["D"]); r0 = (Float64(p["r0"]), 0.0, 0.0); a = exp(-k * h); sd = sqrt(D / k * (1 - a^2))
        x = sqrt(D / k) .* normal3!(st); P3[1] = r0 .+ x
        for j in 2:n_out
            x = a .* x .+ sd .* normal3!(st); P3[j] = r0 .+ x
        end
    elseif model == "run_pause"
        v = Float64(p["v"]); tr = Float64(p["tau_run"]); tp = Float64(p["tau_pause"])
        moving = uniform!(st) >= tp / (tr + tp); t_next = -(moving ? tr : tp) * log(uniform!(st)); e = sphere_direction!(st); t = 0.0
        for j in 2:n_out
            t_end = (j - 1) * h
            while t < t_end
                dt_ = min(t_next, t_end) - t
                moving && (x = x .+ (v * dt_) .* e)
                t += dt_
                if t >= t_next
                    moving = !moving; t_next = t - (moving ? tr : tp) * log(uniform!(st))
                    moving && (e = sphere_direction!(st))
                end
            end
            P3[j] = x
        end
    else
        error("unknown model $model")
    end
    return P3
end

"""Positions of one tip at the output times 0, h, 2h, ... (n_out values), for one model."""
function simulate_tip(model::String, p::AbstractDict, n_out::Int, h::Float64, st::Stream)
    X = zeros(n_out); Y = zeros(n_out)
    if model in ("persistent", "biased")
        # Ornstein-Uhlenbeck velocity of mean square speed S^2 (S^2/2 per axis) and persistence time P, plus a drift u along +x
        # (toward a lesion far on the +x axis for "biased"); positions by the trapezoid rule on a sub-step of h / nsub.
        S = Float64(p["S"]); P = Float64(p["P"]); u = model == "biased" ? Float64(p["u"]) : 0.0; nsub = Int(get(p, "substeps", 25))
        hs = h / nsub; a = exp(-hs / P); b = S / sqrt(2) * sqrt(1 - a^2)
        vx, vy = (S / sqrt(2)) .* normal2!(st); x = 0.0; y = 0.0
        for j in 2:n_out
            for _ in 1:nsub
                zx, zy = normal2!(st); nvx = a * vx + b * zx; nvy = a * vy + b * zy
                x += (vx + nvx) / 2 * hs + u * hs; y += (vy + nvy) / 2 * hs; vx, vy = nvx, nvy
            end
            X[j] = x; Y[j] = y
        end
    elseif model == "tether"
        # A two-dimensional Ornstein-Uhlenbeck position about an anchor at distance r0 from the soma (on the +x axis), stiffness k,
        # diffusion D per axis; exact update over h.
        k = Float64(p["k"]); D = Float64(p["D"]); r0 = Float64(p["r0"]); a = exp(-k * h); sd = sqrt(D / k * (1 - a^2))
        zx, zy = normal2!(st); x = sqrt(D / k) * zx; y = sqrt(D / k) * zy
        X[1] = r0 + x; Y[1] = y
        for j in 2:n_out
            zx, zy = normal2!(st); x = a * x + sd * zx; y = a * y + sd * zy; X[j] = r0 + x; Y[j] = y
        end
    elseif model == "run_pause"
        # Runs at speed v in a uniform random direction, of exponential duration tau_run, alternating with pauses of exponential
        # duration tau_pause; the first state is a pause with probability tau_pause / (tau_run + tau_pause); positions sampled exactly.
        v = Float64(p["v"]); tr = Float64(p["tau_run"]); tp = Float64(p["tau_pause"])
        moving = uniform!(st) >= tp / (tr + tp); t_next = -(moving ? tr : tp) * log(uniform!(st)); th = 2pi * uniform!(st)
        t = 0.0; x = 0.0; y = 0.0
        for j in 2:n_out
            t_end = (j - 1) * h
            while t < t_end
                dt_ = min(t_next, t_end) - t
                if moving
                    x += v * cos(th) * dt_; y += v * sin(th) * dt_
                end
                t += dt_
                if t >= t_next
                    moving = !moving; t_next = t - (moving ? tr : tp) * log(uniform!(st))
                    moving && (th = 2pi * uniform!(st))
                end
            end
            X[j] = x; Y[j] = y
        end
    else
        error("unknown model $model")
    end
    return X, Y
end

"""A data set of n_tracks independent tips of one model, each in its own unit with a fixed soma, set 200 length units apart along
-x so that one lesion far on +x lies straight ahead of every tip."""
function simulate(model::String, p::AbstractDict, n_tracks::Int, n_out::Int, h::Float64, seed::Float64)
    rows = NamedTuple[]; trows = NamedTuple[]; d3 = sim_space(p); Zs = Float64[]
    for i in 1:n_tracks
        nsub = model in ("persistent", "biased") ? Int(get(p, "substeps", 25)) : 1
        st = Stream((seed, seed + i, seed + 11, seed + 13, seed, seed + i), 64 + (d3 ? 4 : 2) * n_out * (nsub + 1) + (model == "run_pause" ? 6 * n_out + 64 : 0))
        P3 = d3 ? simulate_tip3(model, p, n_out, h, st) : V3[]; X, Y = d3 ? ([q[1] for q in P3], [q[2] for q in P3]) : simulate_tip(model, p, n_out, h, st)
        tid = string("T", lpad(i, 4, '0')); uid = string("U", lpad(i, 4, '0')); off = 200.0 * i
        push!(trows, (dataset_id=model, track_id=tid, unit_id=uid, subject_id="S1", role="tip", scope="track", label_original=tid))
        push!(trows, (dataset_id=model, track_id=tid * "_soma", unit_id=uid, subject_id="S1", role="reference:soma", scope="unit", label_original="soma"))
        for j in 1:n_out
            push!(rows, (dataset_id=model, subject_id="S1", unit_id=uid, track_id=tid, role="tip", frame=j, x=X[j] - off, y=Y[j], data_kind="in_silico"))
            push!(rows, (dataset_id=model, subject_id="S1", unit_id=uid, track_id=tid * "_soma", role="reference:soma", frame=j, x=-off, y=0.0, data_kind="in_silico"))
            d3 && push!(Zs, P3[j][3], 0.0)
        end
    end
    push!(trows, (dataset_id=model, track_id="lesion", unit_id="", subject_id="S1", role="reference:lesion", scope="subject", label_original="lesion"))
    for j in 1:n_out
        push!(rows, (dataset_id=model, subject_id="S1", unit_id="", track_id="lesion", role="reference:lesion", frame=j, x=1.0e4, y=0.0, data_kind="in_silico")); d3 && push!(Zs, 0.0)
    end
    acq = Dict("dataset_id" => model, "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 1", "data_kind" => "in_silico", "causal_use" => "known truth for recovery curves; conditional on the model $model", "model" => model, "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame([(dataset_id=model, subject_id="S1", group="G")]), acq=sim_acq(acq, d3))
end

# ------------------------------------------------------------------ rung 2: overdamped Langevin dynamics in the two-centre landscape
# Each tip moves in the plane under a radial tether to its soma, -k (d1 - r0) e1, and, after the event, a pull toward the
# lesion, -f0 exp(-d2 / lambda) e2, with isotropic diffusion D per axis (Euler-Maruyama on nsub sub-steps of the output step h).
# e1 and e2 are the unit vectors from the soma and from the lesion to the tip; d1 and d2 the two ranges. By Ito's rule the ranges
# drift at a.e1 + D/d1 and a.e2 + D/d2, with a the force term above and e1.e2 = (d1^2 + d2^2 - L^2) / (2 d1 d2), L the soma-lesion
# distance (in space the tips move in three dimensions and the terms D/d1 and D/d2 count twice; the soma lies in a uniform direction
# from the lesion, and the tip in a uniform direction from its soma): the truth of the drift field in (d1, d2) is analytic (python/ephemeris_nav/landscape.py).
function simulate_two_centre(p::AbstractDict, n_subjects::Int, n_units::Int, n_out::Int, h::Float64, seed::Float64)
    k = Float64(p["k"]); r0 = Float64(p["r0"]); D = Float64(p["D"]); f0 = Float64(p["f0"]); lam = Float64(p["lambda"])
    Lmin = Float64(p["L_min"]); Lmax = Float64(p["L_max"]); ev = Int(p["event_frame"]); nsub = Int(get(p, "substeps", 25)); hs = h / nsub; sq = sqrt(2D * hs)
    d3 = sim_space(p); Zs = Float64[]; rows = NamedTuple[]; trows = NamedTuple[]; erows = NamedTuple[]; srows = NamedTuple[]
    for s_ in 1:n_subjects
        sid = string("S", s_); lx = 1000.0 * s_; ly = 0.0; lid = sid * "_lesion"
        push!(srows, (dataset_id="two_centre", subject_id=sid, group="G"))
        push!(trows, (dataset_id="two_centre", track_id=lid, unit_id="", subject_id=sid, role="reference:lesion", scope="subject", label_original="lesion"))
        push!(erows, (dataset_id="two_centre", event_id=sid * "_E1", name="lesion", scope="subject", scope_id=sid, frame=ev, reference_track_id=lid, boundary_policy="exclude_crossing_step"))
        for j in ev:n_out
            push!(rows, (dataset_id="two_centre", subject_id=sid, unit_id="", track_id=lid, role="reference:lesion", frame=j, x=lx, y=ly, data_kind="in_silico")); d3 && push!(Zs, 0.0)
        end
        for u_ in 1:n_units
            i = (s_ - 1) * n_units + u_
            st = Stream((seed, seed + i, seed + 17, seed + 19, seed, seed + i), 64 + (d3 ? 4 : 2) * n_out * nsub + 8)
            L = Lmin + (Lmax - Lmin) * uniform!(st); z = sz = 0.0
            if d3
                o = (lx, ly, 0.0) .+ L .* sphere_direction!(st); r = r0 + sqrt(D / k) * normal2!(st)[1]; sx, sy, sz = o; x, y, z = o .+ r .* sphere_direction!(st)
            else
                phi = 2pi * uniform!(st); sx = lx + L * cos(phi); sy = ly + L * sin(phi)
                z1, z2 = normal2!(st); th = 2pi * uniform!(st); r = r0 + sqrt(D / k) * z1
                x = sx + r * cos(th); y = sy + r * sin(th)
            end
            uid = string(sid, "_U", lpad(u_, 3, '0')); tid = uid * "_T"
            push!(trows, (dataset_id="two_centre", track_id=tid, unit_id=uid, subject_id=sid, role="tip", scope="track", label_original=tid))
            push!(trows, (dataset_id="two_centre", track_id=uid * "_soma", unit_id=uid, subject_id=sid, role="reference:soma", scope="unit", label_original="soma"))
            for j in 1:n_out
                if j > 1
                    for _ in 1:(d3 ? nsub : 0)
                        q = (x, y, z); e = q .- (sx, sy, sz); d1 = norm3(e); f = (-k * (d1 - r0) / d1) .* e
                        if j > ev
                            e = q .- (lx, ly, 0.0); d2 = norm3(e); f = f .- (f0 * exp(-d2 / lam) / d2) .* e
                        end
                        x, y, z = q .+ f .* hs .+ sq .* normal3!(st)
                    end
                    for _ in 1:(d3 ? 0 : nsub)
                        d1 = hypot(x - sx, y - sy); ax = -k * (d1 - r0) * (x - sx) / d1; ay = -k * (d1 - r0) * (y - sy) / d1
                        if j > ev
                            d2 = hypot(x - lx, y - ly); f = f0 * exp(-d2 / lam); ax -= f * (x - lx) / d2; ay -= f * (y - ly) / d2
                        end
                        zx, zy = normal2!(st); x += ax * hs + sq * zx; y += ay * hs + sq * zy
                    end
                end
                push!(rows, (dataset_id="two_centre", subject_id=sid, unit_id=uid, track_id=tid, role="tip", frame=j, x=x, y=y, data_kind="in_silico"))
                push!(rows, (dataset_id="two_centre", subject_id=sid, unit_id=uid, track_id=uid * "_soma", role="reference:soma", frame=j, x=sx, y=sy, data_kind="in_silico")); d3 && push!(Zs, z, sz)
            end
        end
    end
    acq = Dict("dataset_id" => "two_centre", "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 2", "data_kind" => "in_silico", "causal_use" => "known drift field for recovery; conditional on the two-centre Langevin model",
               "model" => "two_centre", "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame(srows), events=DataFrame(erows), acq=sim_acq(acq, d3))
end

function write_simulation(sim, out::AbstractString)
    mkpath(out)
    CSV.write(joinpath(out, "observations.csv"), sim.obs); CSV.write(joinpath(out, "tracks.csv"), sim.tracks); CSV.write(joinpath(out, "subjects.csv"), sim.subjects)
    hasproperty(sim, :events) && CSV.write(joinpath(out, "events.csv"), sim.events)
    open(joinpath(out, "acquisition.json"), "w") do io
        JSON.print(io, sim.acq, 1)
    end
end

# ------------------------------------------------------------------ the landscape (level N7) and the response radius
# Definitions in python/ephemeris_nav/landscape.py; the same bands, minimum counts, generator streams and quantiles.
const BIN_D2 = 10.0; const BIN_D1 = 2.0; const BIN_U = 1.0; const MIN_STEPS = 50; const A_MIN_SHARE = 0.10
function boot_mean_by_track(vals::Vector{Float64}, tracks::Vector{String})
    ut = sort(unique(tracks)); length(ut) < 3 && return (NaN, NaN)
    pos = Dict(t => i for (i, t) in enumerate(ut)); inv = [pos[t] for t in tracks]
    s = zeros(length(ut)); n = zeros(length(ut))
    for (j, i) in enumerate(inv)
        s[i] += vals[j]; n[i] += 1
    end
    B = boot_indices(length(ut), 2)
    m = sort(vec(sum(s[B], dims=2)) ./ vec(sum(n[B], dims=2)))
    return (qtl(m, 0.05), qtl(m, 0.95))
end

function landscape(ds, res)
    SR = res.steps_reference; dt = Float64(ds.acq["frame_interval"]); kind = get(ds.acq, "data_kind", "empirical")
    out = (landscape_fields=DataFrame(), landscape_potential=DataFrame(), landscape_tracks=DataFrame(), response_radius=DataFrame())
    nrow(SR) == 0 && return out
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    sgroup = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tips = ds.tracks[ds.tracks.role .== "tip", :]
    tinfo = Dict(String(tips.track_id[i]) => (String(tips.subject_id[i]), String(tips.unit_id[i])) for i in 1:nrow(tips))
    grp = Dict(t => sgroup[v[1]] for (t, v) in tinfo if haskey(sgroup, v[1]))
    X = SR[[haskey(grp, String(t)) for t in SR.track_id], :]; X.group = [grp[String(t)] for t in X.track_id]
    # fields
    frows = NamedTuple[]
    for key in sort(unique([(X.group[i], String(X.epoch[i]), String(X.reference[i])) for i in 1:nrow(X)]))
        z = X[(X.group .== key[1]) .& (X.epoch .== key[2]) .& (X.reference .== key[3]), :]
        w = key[3] == "lesion" ? BIN_D2 : BIN_D1
        b = Int.(floor.(z.range0 ./ w)); inc = z.range1 .- z.range0; trk = String.(z.track_id)
        for k in sort(unique(b))
            sel = b .== k; count(sel) < MIN_STEPS && continue
            v = inc[sel] ./ dt; Fm = mean(v); lo, hi = boot_mean_by_track(v, trk[sel])
            push!(frows, (group=key[1], epoch=key[2], reference=key[3], bin=k, range_low=k * w, range_high=(k + 1) * w, n_steps=count(sel), n_tracks=length(unique(trk[sel])),
                          drift=Fm, drift_ci90_low=lo, drift_ci90_high=hi, diffusion=mean((inc[sel] .- Fm * dt) .^ 2) / (2dt), data_kind=kind))
        end
    end
    F = isempty(frows) ? DataFrame() : DataFrame(frows)
    # potential
    prows = NamedTuple[]
    Z = X[X.reference .== "soma", :]
    for key in sort(unique([(Z.group[i], String(Z.epoch[i])) for i in 1:nrow(Z)]))
        z = Z[(Z.group .== key[1]) .& (Z.epoch .== key[2]), :]; b = Int.(floor.(z.range0 ./ BIN_U))
        u = sort(unique(b)); cnt = [count(==(x), b) for x in u]; keep = cnt .>= 20
        any(keep) || continue
        U = -log.(cnt[keep] ./ maximum(cnt[keep]))
        for (x, c, uu) in zip(u[keep], cnt[keep], U)
            push!(prows, (group=key[1], epoch=key[2], reference="soma", bin=x, range_low=x * BIN_U, range_high=(x + 1) * BIN_U, n_steps=c, potential=uu, data_kind=kind))
        end
    end
    P = isempty(prows) ? DataFrame() : DataFrame(prows)
    # tether, per track and epoch
    trows = NamedTuple[]; tu = ds.acq["time_unit"]
    Zs = sort(SR[SR.reference .== "soma", :], [:track_id, :epoch, :frame0])
    for key in sort(unique([(String(Zs.track_id[i]), String(Zs.epoch[i])) for i in 1:nrow(Zs)]))
        g = Zs[(Zs.track_id .== key[1]) .& (Zs.epoch .== key[2]), :]; n = nrow(g); k = NaN
        if n >= 10
            a = g.range0 .- mean(g.range0); b = g.range1 .- mean(g.range1); den = sqrt(sum(a .* a) * sum(b .* b))
            r1 = den > EPS2 ? sum(a .* b) / den : NaN
            rc = isnan(r1) ? NaN : r1 + (1 + 3r1) / n
            (!isnan(rc) && 0 < rc < 1) && (k = -log(rc) / dt)
        end
        sj, uj = get(tinfo, key[1], ("", ""))
        push!(trows, (track_id=key[1], epoch=key[2], reference="soma", metric="n7.tether_stiffness", value=k, unit="1/" * tu, n_steps=n, subject_id=sj, unit_id=uj,
                      dataset_id=get(ds.acq, "dataset_id", ""), data_kind=kind))
        push!(trows, (track_id=key[1], epoch=key[2], reference="soma", metric="n7.tether_relaxation_time", value=(!isnan(k) && k > 0) ? 1 / k : NaN, unit=tu, n_steps=n,
                      subject_id=sj, unit_id=uj, dataset_id=get(ds.acq, "dataset_id", ""), data_kind=kind))
    end
    Tt = isempty(trows) ? DataFrame() : DataFrame(trows)
    # minimum approach rate and response radius
    am = NaN
    if haskey(ds.acq, "response_min_rate") && ds.acq["response_min_rate"] !== nothing
        am = Float64(ds.acq["response_min_rate"])
    else
        M = res.track_metrics_long; v = M[(M.metric .== "n3.mean_speed") .& (M.reference .== ""), :]
        for ep in ("baseline", "all", "post")
            x = filter(!isnan, v.value[v.epoch .== ep])
            if !isempty(x)
                am = A_MIN_SHARE * median(x); break
            end
        end
    end
    R = DataFrame()
    if nrow(F) > 0 && !isnan(am)
        q = F[F.reference .== "lesion", :]; rrows = NamedTuple[]
        for key in sort(unique([(q.group[i], q.epoch[i]) for i in 1:nrow(q)]))
            z = q[(q.group .== key[1]) .& (q.epoch .== key[2]), :]; hit = z[z.drift_ci90_high .< -am, :]
            push!(rrows, (group=key[1], epoch=key[2], reference="lesion", response_radius=nrow(hit) > 0 ? maximum(hit.range_high) : NaN, a_min=am,
                          bins_reported=nrow(z), bins_approaching=nrow(hit)))
        end
        R = isempty(rrows) ? DataFrame() : DataFrame(rrows)
    end
    return (landscape_fields=F, landscape_potential=P, landscape_tracks=Tt, response_radius=R)
end

# ------------------------------------------------------------------ simulation-based calibration (level N14) on the rung-1 tether
# Model: each axis of a tip's position about its anchor is an Ornstein-Uhlenbeck process of stiffness k and diffusion D, sampled
# at interval dt (AR(1) with phi = exp(-k dt), stationary variance D / k), observed with Gaussian marking error of SD sigma.
# The likelihood of (k, D) given the marks is exact (scalar Kalman filter on each axis); the posterior is computed on a grid of
# log k and log D under a uniform prior on both logarithms. For each replicate: (k, D) drawn from the prior, n_tracks tips of
# n_frames simulated and seen with sigma_true, the posterior computed assuming sigma_assumed; the probability integral transform
# of the truth in each marginal posterior is recorded (uniform when the inference is calibrated), with the posterior mean, SD
# and contraction 1 - Var(posterior) / Var(prior).
function kalman_ll(z::AbstractVector{Float64}, phi::Float64, s2::Float64, sig2::Float64)
    q = s2 * (1 - phi^2); m = 0.0; P = s2; ll = 0.0
    for t in eachindex(z)
        if t > 1
            m = phi * m; P = phi^2 * P + q
        end
        S = P + sig2; v = z[t] - m; ll -= 0.5 * (log(2pi * S) + v^2 / S); K = P / S; m += K * v; P = (1 - K) * P
    end
    return ll
end

function pit(grid::Vector{Float64}, w::Vector{Float64}, x::Float64)
    # grid: cell centres, equally spaced; w: posterior mass of each cell; x: the truth (same scale as grid)
    h = grid[2] - grid[1]; u = 0.0
    for (g, wg) in zip(grid, w)
        lo = g - h / 2; hi = g + h / 2
        u += x >= hi ? wg : (x > lo ? wg * (x - lo) / h : 0.0)
    end
    return u
end

function sbc_tether(n_rep::Int, n_tracks::Int, n_frames::Int, dt::Float64, sigma_true::Float64, sigma_assumed::Float64, seed::Float64;
                    lk=(log(0.05), log(1.0)), lD=(log(0.05), log(1.0)), ngrid::Int=80, n_dim::Int=2)
    d3 = n_dim == 3                                   # a third axis with the same stiffness, diffusion and marking error
    gk = [lk[1] + (i - 0.5) * (lk[2] - lk[1]) / ngrid for i in 1:ngrid]; gD = [lD[1] + (i - 0.5) * (lD[2] - lD[1]) / ngrid for i in 1:ngrid]
    # prior variances on the natural scale (uniform on the logarithm): E[x] = (b - a) / (lb - la), E[x^2] = (b^2 - a^2) / (2 (lb - la))
    pv(l) = (exp(2l[2]) - exp(2l[1])) / (2 * (l[2] - l[1])) - ((exp(l[2]) - exp(l[1])) / (l[2] - l[1]))^2
    vk0 = pv(lk); vD0 = pv(lD)
    rows = NamedTuple[]
    for r in 1:n_rep
        st = Stream((seed, seed + r, seed + 23, seed + 29, seed, seed + r), 8 + (d3 ? 8 : 4) * n_tracks * n_frames)
        tk = lk[1] + (lk[2] - lk[1]) * uniform!(st); tD = lD[1] + (lD[2] - lD[1]) * uniform!(st)
        k = exp(tk); D = exp(tD); phi = exp(-k * dt); s2 = D / k; sd = sqrt(s2 * (1 - phi^2))
        series = Vector{Vector{Float64}}()
        for _ in 1:n_tracks
            zx, zy = normal2!(st); yx = sqrt(s2) * zx; yy = sqrt(s2) * zy; yz = d3 ? sqrt(s2) * normal2!(st)[1] : 0.0
            ox = zeros(n_frames); oy = zeros(n_frames); oz = zeros(n_frames)
            for t in 1:n_frames
                if t > 1
                    zx, zy = normal2!(st); yx = phi * yx + sd * zx; yy = phi * yy + sd * zy; d3 && (yz = phi * yz + sd * normal2!(st)[1])
                end
                ex, ey = normal2!(st); ox[t] = yx + sigma_true * ex; oy[t] = yy + sigma_true * ey; d3 && (oz[t] = yz + sigma_true * normal2!(st)[1])
            end
            push!(series, ox); push!(series, oy); d3 && push!(series, oz)
        end
        LL = zeros(ngrid, ngrid)
        for (i, a) in enumerate(gk), (j, b) in enumerate(gD)
            kk = exp(a); DD = exp(b); ph = exp(-kk * dt); ss = DD / kk
            LL[i, j] = sum(kalman_ll(z, ph, ss, sigma_assumed^2) for z in series)
        end
        W = exp.(LL .- maximum(LL)); W ./= sum(W)
        wk = vec(sum(W, dims=2)); wD = vec(sum(W, dims=1))
        mk = sum(wk .* exp.(gk)); vk = sum(wk .* exp.(gk) .^ 2) - mk^2; mD = sum(wD .* exp.(gD)); vD = sum(wD .* exp.(gD) .^ 2) - mD^2
        push!(rows, (replicate=r, k_true=k, D_true=D, u_k=pit(gk, wk, tk), u_D=pit(gD, wD, tD), k_post_mean=mk, k_post_sd=sqrt(max(vk, 0.0)),
                     D_post_mean=mD, D_post_sd=sqrt(max(vD, 0.0)), contraction_k=1 - vk / vk0, contraction_D=1 - vD / vD0))
    end
    return DataFrame(rows)
end

# ------------------------------------------------------------------ rung 3: the mechanochemical tip, three variants
# A protrusion of length L grows at v_g(L) and shrinks at a constant v_s, switching from growth to shrinkage at the catastrophe
# rate c(L) and back at the rescue rate r (and always at L = 0). Variants: "polymerisation" v_g = v0, c = c0; "supply" (monomer
# supplied by diffusion along the process, tip concentration falling as 1 / (1 + L / Lambda)) v_g = v0 / (1 + L / Lambda),
# c = c0 v0 / v_g; "load" (a restoring load growing with length on a Brownian ratchet) v_g = v0 exp(-L / l_F), c = c0. The tip
# lies at r_base + L from its soma, in a fixed random direction (in space, uniform on the sphere; the length L behaves alike); switching on sub-steps of h / nsub after a burn-in.
"""One sub-step of the protrusion: grow at vg(L) and switch at catr(L), or shrink at vs and switch at rr (always at L = 0)."""
function protrusion_step(L::Float64, grow::Bool, u::Float64, vg, catr, vs::Float64, rr::Float64, hs::Float64)
    if grow
        L += vg(L) * hs
        return L, !(u < catr(L) * hs)
    end
    L -= vs * hs
    L <= 0 && return 0.0, true
    return L, u < rr * hs
end

function simulate_protrusion(variant::String, p::AbstractDict, n_tracks::Int, n_out::Int, h::Float64, seed::Float64)
    v0 = Float64(p["v0"]); vs = Float64(p["v_s"]); c0 = Float64(p["c0"]); rr = Float64(p["rescue"]); Lam = Float64(p["Lambda"]); lF = Float64(p["l_F"])
    rb = Float64(p["r_base"]); burn = Float64(p["burn_in"]); nsub = Int(get(p, "substeps", 25)); hs = h / nsub
    vg = L -> variant == "polymerisation" ? v0 : (variant == "supply" ? v0 / (1 + L / Lam) : v0 * exp(-L / lF))
    catr = L -> variant == "supply" ? c0 * v0 / vg(L) : c0
    rows = NamedTuple[]; trows = NamedTuple[]; d3 = sim_space(p); Zs = Float64[]
    nb = Int(round(burn / hs))
    for i in 1:n_tracks
        st = Stream((seed, seed + i, seed + 31, seed + 37, seed, seed + i), 16 + nb + n_out * nsub)
        ex, ey, ez = d3 ? sphere_direction!(st) : (th = 2pi * uniform!(st); (cos(th), sin(th), 0.0)); L = 0.0; grow = true
        for _ in 1:nb
            L, grow = protrusion_step(L, grow, uniform!(st), vg, catr, vs, rr, hs)
        end
        tid = string("P", lpad(i, 4, '0')); uid = string("U", lpad(i, 4, '0')); sx = -300.0 * i
        push!(trows, (dataset_id=variant, track_id=tid, unit_id=uid, subject_id="S1", role="tip", scope="track", label_original=tid))
        push!(trows, (dataset_id=variant, track_id=tid * "_soma", unit_id=uid, subject_id="S1", role="reference:soma", scope="unit", label_original="soma"))
        for j in 1:n_out
            if j > 1
                for _ in 1:nsub
                    L, grow = protrusion_step(L, grow, uniform!(st), vg, catr, vs, rr, hs)
                end
            end
            push!(rows, (dataset_id=variant, subject_id="S1", unit_id=uid, track_id=tid, role="tip", frame=j, x=sx + (rb + L) * ex, y=(rb + L) * ey, data_kind="in_silico")); d3 && push!(Zs, (rb + L) * ez, 0.0)
            push!(rows, (dataset_id=variant, subject_id="S1", unit_id=uid, track_id=tid * "_soma", role="reference:soma", frame=j, x=sx, y=0.0, data_kind="in_silico"))
        end
    end
    acq = Dict("dataset_id" => variant, "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 3", "data_kind" => "in_silico", "causal_use" => "known variant of the mechanochemical tip; conditional on the rung-3 model",
               "model" => "protrusion_" * variant, "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame([(dataset_id=variant, subject_id="S1", group="G")]), acq=sim_acq(acq, d3))
end

# ------------------------------------------------------------------ rung 4: an adaptive signalling module at the tip
# At the event a cue is released at the lesion and diffuses in three dimensions: c(r, t) = M (4 pi Dc t)^(-3/2) exp(-r^2 / (4 Dc t)).
# The tip senses s = c / (c + K) with Gaussian sensor noise of SD eta per sub-step; an activator A and an inhibitor I follow s with
# time constants tauA < tauI, and the response R = max(A - I, 0) drives the tip toward the lesion at gain * R (um/min per unit R),
# on top of a persistent random walk (Ornstein-Uhlenbeck velocity, mean square speed S^2, persistence P). A step input gives a
# transient response that returns toward zero: the module adapts. Tips start at a distance r0 from the lesion drawn uniformly
# between r_min and r_max, in a uniform direction (of the plane or of space, where S^2 is still the mean square speed), one per unit, each with a fixed soma at its start; the lesion appears at event_frame.
function simulate_signalling(p::AbstractDict, n_subjects::Int, n_units::Int, n_out::Int, h::Float64, seed::Float64)
    Dc = Float64(p["Dc"]); M = Float64(p["M"]); K = Float64(p["K"]); eta = Float64(p["eta"]); tA = Float64(p["tauA"]); tI = Float64(p["tauI"])
    gain = Float64(p["gain"]); S = Float64(p["S"]); P = Float64(p["P"]); rmin = Float64(p["r_min"]); rmax = Float64(p["r_max"]); ev = Int(p["event_frame"])
    nsub = Int(get(p, "substeps", 25)); hs = h / nsub; d3 = sim_space(p); Zs = Float64[]; sa = S / sqrt(d3 ? 3 : 2); a = exp(-hs / P); b = sa * sqrt(1 - a^2)
    rows = NamedTuple[]; trows = NamedTuple[]; erows = NamedTuple[]; srows = NamedTuple[]
    for s_ in 1:n_subjects
        sid = string("S", s_); lx = 2000.0 * s_; ly = 0.0; lid = sid * "_lesion"
        push!(srows, (dataset_id="signalling", subject_id=sid, group="G"))
        push!(trows, (dataset_id="signalling", track_id=lid, unit_id="", subject_id=sid, role="reference:lesion", scope="subject", label_original="lesion"))
        push!(erows, (dataset_id="signalling", event_id=sid * "_E1", name="lesion", scope="subject", scope_id=sid, frame=ev, reference_track_id=lid, boundary_policy="exclude_crossing_step"))
        for j in ev:n_out
            push!(rows, (dataset_id="signalling", subject_id=sid, unit_id="", track_id=lid, role="reference:lesion", frame=j, x=lx, y=ly, data_kind="in_silico")); d3 && push!(Zs, 0.0)
        end
        for u_ in 1:n_units
            i = (s_ - 1) * n_units + u_
            st = Stream((seed, seed + i, seed + 41, seed + 43, seed, seed + i), 64 + 4 * n_out * nsub)
            r0 = rmin + (rmax - rmin) * uniform!(st); z = 0.0; vz = 0.0
            if d3
                x, y, z = (lx, ly, 0.0) .+ r0 .* sphere_direction!(st); vx, vy, vz = sa .* normal3!(st)
            else
                phi = 2pi * uniform!(st); x = lx + r0 * cos(phi); y = ly + r0 * sin(phi); vx, vy = sa .* normal2!(st)
            end
            sx, sy, sz = x, y, z; A = 0.0; I = 0.0
            uid = string(sid, "_U", lpad(u_, 3, '0')); tid = uid * "_T"
            push!(trows, (dataset_id="signalling", track_id=tid, unit_id=uid, subject_id=sid, role="tip", scope="track", label_original=tid))
            push!(trows, (dataset_id="signalling", track_id=uid * "_soma", unit_id=uid, subject_id=sid, role="reference:soma", scope="unit", label_original="soma"))
            for j in 1:n_out
                if j > 1
                    for q in 1:nsub
                        t = ((j - 2) * nsub + q) * hs - (ev - 1) * h                       # time since the event at the end of the sub-step
                        d = len3(d3, x - lx, y - ly, z); sval = 0.0
                        if t > 0
                            c = M * (4pi * Dc * t)^(-1.5) * exp(-d^2 / (4 * Dc * t)); sval = c / (c + K)
                        end
                        z1, z2 = normal2!(st); so = t > 0 ? clamp(sval + eta * z1, 0.0, 1.0) : 0.0
                        A += (so - A) * hs / tA; I += (so - I) * hs / tI; R = max(A - I, 0.0)
                        zx, zy = normal2!(st); nvx = a * vx + b * zx; nvy = a * vy + b * zy
                        ux, uy = d > 0 ? ((lx - x) / d, (ly - y) / d) : (0.0, 0.0)
                        x += (vx + nvx) / 2 * hs + gain * R * ux * hs; y += (vy + nvy) / 2 * hs + gain * R * uy * hs; vx, vy = nvx, nvy
                        if d3                       # the second deviate of the sensor's pair drives the third axis
                            nvz = a * vz + b * z2; z += (vz + nvz) / 2 * hs - (d > 0 ? gain * R * z / d * hs : 0.0); vz = nvz
                        end
                    end
                end
                push!(rows, (dataset_id="signalling", subject_id=sid, unit_id=uid, track_id=tid, role="tip", frame=j, x=x, y=y, data_kind="in_silico"))
                push!(rows, (dataset_id="signalling", subject_id=sid, unit_id=uid, track_id=uid * "_soma", role="reference:soma", frame=j, x=sx, y=sy, data_kind="in_silico")); d3 && push!(Zs, z, sz)
            end
        end
    end
    acq = Dict("dataset_id" => "signalling", "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 4", "data_kind" => "in_silico", "causal_use" => "known cue diffusivity and adaptive module; conditional on the rung-4 model",
               "model" => "signalling", "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame(srows), events=DataFrame(erows), acq=sim_acq(acq, d3))
end

# ------------------------------------------------------------------ rung 5: protrusions of one cell sharing a finite polymer pool
# Each cell holds n tips (drawn uniformly between n_min and n_max), each a protrusion as in rung 3 (growth, constant shrinkage,
# catastrophe and rescue) in its own fixed direction (in space, uniform within one of n parts of the sphere of equal area). All grow from one pool: the free polymer is F = pool - rho * sum(L), and each
# growing tip advances at v0 F / (F + K). A finite pool makes the tips compete: when some are long, the others grow slowly. With an
# unbounded pool (pool >= 1e8) the tips are independent.
function simulate_pool(p::AbstractDict, n_cells::Int, n_out::Int, h::Float64, seed::Float64)
    v0 = Float64(p["v0"]); vs = Float64(p["v_s"]); c0 = Float64(p["c0"]); rr = Float64(p["rescue"]); pool = Float64(p["pool"]); rho = Float64(p["rho"]); K = Float64(p["K"])
    rb = Float64(p["r_base"]); nmin = Int(p["n_min"]); nmax = Int(p["n_max"]); burn = Float64(p["burn_in"]); nsub = Int(get(p, "substeps", 25)); hs = h / nsub
    nb = Int(round(burn / hs)); rows = NamedTuple[]; trows = NamedTuple[]; d3 = sim_space(p); Zs = Float64[]
    for i in 1:n_cells
        st = Stream((seed, seed + i, seed + 47, seed + 53, seed, seed + i), 64 + (d3 ? nmax : 0) + (nb + n_out * nsub) * (nmax + 1))
        n = nmin + Int(floor((nmax - nmin + 1) * uniform!(st))); n = min(n, nmax)
        e = [d3 ? sphere_direction!(st, j, n) : (th = 2pi * (j - 1) / n + 0.5 * uniform!(st); (cos(th), sin(th), 0.0)) for j in 1:n]; L = zeros(n); grow = trues(n)
        vg = (Lv) -> begin F = max(pool - rho * sum(Lv), 0.0); pool >= 1e8 ? v0 : v0 * F / (F + K) end
        stepall!() = begin
            v = vg(L)
            for j in 1:n
                L[j], grow[j] = protrusion_step(L[j], grow[j], uniform!(st), _ -> v, _ -> c0, vs, rr, hs)
            end
        end
        for _ in 1:nb
            stepall!()
        end
        uid = string("C", lpad(i, 4, '0')); sx = -400.0 * i
        push!(trows, (dataset_id="pool", track_id=uid * "_soma", unit_id=uid, subject_id="S1", role="reference:soma", scope="unit", label_original="soma"))
        for j in 1:n
            push!(trows, (dataset_id="pool", track_id=string(uid, "_T", j), unit_id=uid, subject_id="S1", role="tip", scope="track", label_original=string(uid, "_T", j)))
        end
        for f in 1:n_out
            if f > 1
                for _ in 1:nsub
                    stepall!()
                end
            end
            push!(rows, (dataset_id="pool", subject_id="S1", unit_id=uid, track_id=uid * "_soma", role="reference:soma", frame=f, x=sx, y=0.0, data_kind="in_silico")); d3 && push!(Zs, 0.0)
            for j in 1:n
                push!(rows, (dataset_id="pool", subject_id="S1", unit_id=uid, track_id=string(uid, "_T", j), role="tip", frame=f, x=sx + (rb + L[j]) * e[j][1], y=(rb + L[j]) * e[j][2], data_kind="in_silico")); d3 && push!(Zs, (rb + L[j]) * e[j][3])
            end
        end
    end
    acq = Dict("dataset_id" => "pool", "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 5", "data_kind" => "in_silico", "causal_use" => "known shared or unbounded polymer pool; conditional on the rung-5 model",
               "model" => "pool", "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame([(dataset_id="pool", subject_id="S1", group="G")]), acq=sim_acq(acq, d3))
end

# ------------------------------------------------------------------ rung 6: a tissue of cells whose tips search their surroundings
# Each field is an m x m lattice of cells (spacing a), or m x m x m in space; each cell holds n tips. A tip is an Ornstein-Uhlenbeck position
# (stiffness k, diffusion D per axis) about its own anchor, set at r0 from the soma in a fixed direction. Tiling: two tips of different
# cells closer than r_c repel each other with force f_r (1 - d / r_c) along the line between them (contact inhibition), which keeps the
# territories apart; with f_r = 0 the cells are independent. Euler-Maruyama on nsub sub-steps of the output step h.
function simulate_tissue(p::AbstractDict, n_fields::Int, n_out::Int, h::Float64, seed::Float64)
    m = Int(p["m"]); a = Float64(p["spacing"]); n = Int(p["tips"]); k = Float64(p["k"]); D = Float64(p["D"]); r0 = Float64(p["r0"])
    fr = Float64(p["f_r"]); rc = Float64(p["r_c"]); nsub = Int(get(p, "substeps", 25)); hs = h / nsub; sq = sqrt(2D * hs); d3 = sim_space(p); Zs = Float64[]; ncell = d3 ? m^3 : m * m; nt = ncell * n
    rows = NamedTuple[]; trows = NamedTuple[]; srows = NamedTuple[]
    for fi in 1:n_fields
        st = Stream((seed, seed + fi, seed + 59, seed + 61, seed, seed + fi), 64 + nt * (d3 ? 8 : 4) + (d3 ? 4 : 2) * nt * n_out * nsub)
        sid = string("F", fi); ox = 5000.0 * fi
        push!(srows, (dataset_id="tissue", subject_id=sid, group="G"))
        somax = zeros(ncell); somay = zeros(ncell); ax = zeros(nt); ay = zeros(nt); cell = zeros(Int, nt); X = zeros(nt); Y = zeros(nt); somaz = zeros(ncell); az = zeros(nt); Z = zeros(nt)
        for c in 1:ncell
            somax[c] = ox + ((c - 1) % m) * a; somay[c] = (d3 ? ((c - 1) ÷ m) % m : (c - 1) ÷ m) * a; d3 && (somaz[c] = ((c - 1) ÷ m^2) * a)
            for j in 1:n
                t = (c - 1) * n + j
                if d3                               # one anchor in each of n parts of the sphere of equal area
                    ax[t], ay[t], az[t] = (somax[c], somay[c], somaz[c]) .+ r0 .* sphere_direction!(st, j, n); cell[t] = c
                    X[t], Y[t], Z[t] = (ax[t], ay[t], az[t]) .+ sqrt(D / k) .* normal3!(st); continue
                end
                th = 2pi * (j - 1) / n + 2pi * uniform!(st) / n
                ax[t] = somax[c] + r0 * cos(th); ay[t] = somay[c] + r0 * sin(th); cell[t] = c
                z1, z2 = normal2!(st); X[t] = ax[t] + sqrt(D / k) * z1; Y[t] = ay[t] + sqrt(D / k) * z2
            end
        end
        for c in 1:ncell
            uid = string(sid, "_C", lpad(c, 2, '0'))
            push!(trows, (dataset_id="tissue", track_id=uid * "_soma", unit_id=uid, subject_id=sid, role="reference:soma", scope="unit", label_original="soma"))
            for j in 1:n
                push!(trows, (dataset_id="tissue", track_id=string(uid, "_T", j), unit_id=uid, subject_id=sid, role="tip", scope="track", label_original=string(uid, "_T", j)))
            end
        end
        for f in 1:n_out
            if f > 1
                for _ in 1:nsub
                    FX = zeros(nt); FY = zeros(nt); FZ = zeros(nt)
                    if fr > 0
                        for t1 in 1:nt, t2 in (t1+1):nt
                            cell[t1] == cell[t2] && continue
                            dx = X[t1] - X[t2]; dy = Y[t1] - Y[t2]; dz = Z[t1] - Z[t2]; d = len3(d3, dx, dy, dz)
                            if 0 < d < rc
                                g = fr * (1 - d / rc) / d; FX[t1] += g * dx; FY[t1] += g * dy; FX[t2] -= g * dx; FY[t2] -= g * dy; FZ[t1] += g * dz; FZ[t2] -= g * dz
                            end
                        end
                    end
                    for t in 1:nt
                        z1, z2 = normal2!(st)
                        X[t] += (-k * (X[t] - ax[t]) + FX[t]) * hs + sq * z1; Y[t] += (-k * (Y[t] - ay[t]) + FY[t]) * hs + sq * z2
                        d3 && (Z[t] += (-k * (Z[t] - az[t]) + FZ[t]) * hs + sq * normal2!(st)[1])
                    end
                end
            end
            for c in 1:ncell
                uid = string(sid, "_C", lpad(c, 2, '0'))
                push!(rows, (dataset_id="tissue", subject_id=sid, unit_id=uid, track_id=uid * "_soma", role="reference:soma", frame=f, x=somax[c], y=somay[c], data_kind="in_silico")); d3 && push!(Zs, somaz[c])
                for j in 1:n
                    t = (c - 1) * n + j
                    push!(rows, (dataset_id="tissue", subject_id=sid, unit_id=uid, track_id=string(uid, "_T", j), role="tip", frame=f, x=X[t], y=Y[t], data_kind="in_silico")); d3 && push!(Zs, Z[t])
                end
            end
        end
    end
    acq = Dict("dataset_id" => "tissue", "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 6", "data_kind" => "in_silico", "causal_use" => "known tiling or independence of territories; conditional on the rung-6 model",
               "model" => "tissue", "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame(srows), acq=sim_acq(acq, d3))
end

# ------------------------------------------------------------------ rung 7: explicit filaments pushing the membrane of a tip
# Each tip carries a number N of growing (uncapped) filaments: a new one nucleates at rate nu, each is capped at rate kc. While N > 0
# the filaments push the membrane against a load F shared equally (Brownian ratchet): each adds subunits of size delta at rate
# kon exp(-F delta / (N kT)) and loses them at rate koff, so the membrane advances with drift delta (kon e^{-F delta/(N kT)} - koff)
# and diffusion delta^2 (kon e^{...} + koff) / (2 N) (the diffusion approximation of the subunit events on a sub-step). With N = 0 the
# membrane retracts at v_r down to the base of the process. Several parameter sets in one call: p["sets"] is a list of [nu, kc, F];
# each set is a subject, with n_tips tips, each in a fixed random direction from its soma (in space, uniform on the sphere).
function simulate_filaments(p::AbstractDict, n_out::Int, h::Float64, seed::Float64)
    delta = Float64(p["delta"]); kon = Float64(p["kon"]); koff = Float64(p["koff"]); kT = Float64(p["kT"]); vr = Float64(p["v_r"])
    rb = Float64(p["r_base"]); burn = Float64(p["burn_in"]); nsub = Int(get(p, "substeps", 25)); hs = h / nsub; nt = Int(p["n_tips"])
    d3 = sim_space(p); Zs = Float64[]; sets = p["sets"]; nb = Int(round(burn / hs)); rows = NamedTuple[]; trows = NamedTuple[]; srows = NamedTuple[]
    for (si, sv) in enumerate(sets)
        nu, kc, F = Float64(sv[1]), Float64(sv[2]), Float64(sv[3]); sid = string("P", lpad(si, 3, '0'))
        push!(srows, (dataset_id="filaments", subject_id=sid, group="G"))
        for i in 1:nt
            st = Stream((seed, seed + si, seed + i, seed + 67, seed + 71, seed + si * 1000 + i), 64 + 4 * (nb + n_out * nsub))
            ex, ey, ez = d3 ? sphere_direction!(st) : (th = 2pi * uniform!(st); (cos(th), sin(th), 0.0)); X = 0.0; N = 0
            step!() = begin
                u1 = uniform!(st); u2 = uniform!(st); z, _ = normal2!(st)
                if N > 0
                    ka = kon * exp(-F * delta * 1000 / (N * kT))     # F in pN, delta in um (x 1000 to nm), kT in pN nm
                    X += delta * (ka - koff) * hs + sqrt(delta^2 * (ka + koff) / N * hs) * z
                else
                    X -= vr * hs
                end
                X = max(X, 0.0)
                if u1 < nu * hs
                    N += 1
                end
                if N > 0 && u2 < N * kc * hs
                    N -= 1
                end
            end
            for _ in 1:nb
                step!()
            end
            uid = string(sid, "_U", lpad(i, 3, '0')); sx = -400.0 * i
            push!(trows, (dataset_id="filaments", track_id=uid * "_soma", unit_id=uid, subject_id=sid, role="reference:soma", scope="unit", label_original="soma"))
            push!(trows, (dataset_id="filaments", track_id=uid * "_T1", unit_id=uid, subject_id=sid, role="tip", scope="track", label_original=uid * "_T1"))
            for f in 1:n_out
                if f > 1
                    for _ in 1:nsub
                        step!()
                    end
                end
                push!(rows, (dataset_id="filaments", subject_id=sid, unit_id=uid, track_id=uid * "_soma", role="reference:soma", frame=f, x=sx, y=-400.0 * si, data_kind="in_silico"))
                push!(rows, (dataset_id="filaments", subject_id=sid, unit_id=uid, track_id=uid * "_T1", role="tip", frame=f, x=sx + (rb + X) * ex, y=-400.0 * si + (rb + X) * ey, data_kind="in_silico")); d3 && push!(Zs, 0.0, (rb + X) * ez)
            end
        end
    end
    acq = Dict("dataset_id" => "filaments", "frame_interval" => h, "time_unit" => "min", "length_unit" => "um", "n_dim" => 2, "axis_orientation" => "y_up",
               "tracking_method" => "simulated, rung 7", "data_kind" => "in_silico", "causal_use" => "known filament parameters; conditional on the rung-7 model",
               "model" => "filaments", "parameters" => p, "seed" => seed)
    return (obs=sim_obs(rows, Zs, d3), tracks=DataFrame(trows), subjects=DataFrame(srows), acq=sim_acq(acq, d3))
end

include("cards.jl")
include("invariants.jl")
include("mechanics.jl")
include("signalling.jl")
include("pool.jl")
include("tissue.jl")
include("filaments.jl")
include("ensemble.jl")
include("physical.jl")
include("declared.jl")
include("fits.jl")
include("systems.jl")
include("noise.jl")

const DATA = normpath(joinpath(@__DIR__, "..", "data"))   # copies of the constants, of the emulator of rung 7 and of a few fixtures, kept equal by tools/check_spec.py

"All tables of a data set, written to out. With noise = R (2 or more) every value also gets its noise floor and the flag recoverable, from R replicates of each family."
function run_dataset(path, out; noise::Int=0)
    ds = read_dataset(path); res = compute(ds)
    all_ = merge(res, landscape(ds, res), mechanics(ds, res), signalling(ds, res), pool(ds, res), tissue(ds, res), filaments(ds, res, joinpath(DATA, "rung7_emulator.json")), ensemble(ds, res),
        physical(ds, res, joinpath(DATA, "physics.json")), declared(ds, res), fits(ds, res), systems(ds, res))
    noise > 0 && (all_ = attach_noise(all_, noise_quality(ds, res; replicates=noise)))
    write_tables(all_, out)
end

# Compiled code of a run on small fixtures is kept with the package, so a start of Julia does not compile the engine again.
using PrecompileTools
@setup_workload begin
    @compile_workload begin
        for f in ("fits", "response", "memory", "crowd", "groups", "systems")
            d = joinpath(DATA, "fixtures", f)
            isdir(d) || continue
            try
                mktempdir(o -> run_dataset(d, o))
            catch e
                @warn "workload" f e
            end
        end
    end
end

end # module
