# Rung 7, filaments under the tip: port of python/ephemeris_nav/filaments.py (run: inversion of the emulator per group and epoch,
# with the bootstrap and the bootstrap-plus-residual intervals); the emulator is read from reference/recovery/rung7_emulator.json.
const FIL_BOUNDS = ((0.3, 6.0), (0.05, 2.0), (0.5, 12.0))
const FIL_PARAMS = ("nucleation_rate", "capping_rate", "load_force")
const FIL_MIN_HALF = 0.05

fil_features(L) = hcat(ones(size(L, 1)), L[:, 1], L[:, 2], L[:, 3], L[:, 1] .^ 2, L[:, 2] .^ 2, L[:, 3] .^ 2, L[:, 1] .* L[:, 2], L[:, 1] .* L[:, 3], L[:, 2] .* L[:, 3])
function fil_grid()   # the product of the three axes, the last varying fastest (itertools.product)
    g = [collect(range(log(lo), log(hi), length=41)) for (lo, hi) in FIL_BOUNDS]
    return reduce(vcat, [[a b c] for a in g[1] for b in g[2] for c in g[3]])
end
function fil_normals(seed, n)
    m = 2 * cld(n, 2); u = mrg32k3a((RNG_SEED, Float64(seed), RNG_SEED + 1, Float64(seed) + 1, RNG_SEED + 2, Float64(seed) + 2), 20 + m)[21:end] .* MRG_NORM
    out = Float64[]
    for i in 1:2:m
        rad = sqrt(-2 * log(u[i])); push!(out, rad * cos(2pi * u[i+1]), rad * sin(2pi * u[i+1]))
    end
    return out[1:n]
end
function fil_median(v)
    v = sort(v); n = length(v)
    return isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
end
function fil_summaries_of(V, idx, nk, floor_)
    out = Float64[]
    for j in 1:nk
        v = reduce(vcat, [V[i][j] for i in idx]; init=Float64[]); v = v[isfinite.(v)]
        push!(out, isempty(v) ? NaN : log(max(fil_median(v), 0.0) + floor_))
    end
    return out
end

function filaments(ds, res, emulator_path::AbstractString; sigma::Float64=0.0)
    empty = (filament_groups=DataFrame(),)
    isfile(emulator_path) || return empty
    EM = JSON.parsefile(emulator_path); dt = Float64(ds.acq["frame_interval"])
    des = EM["designs"]; fi = [Float64(e["frame_interval"]) for e in des]; sg = [Float64(e["sigma"]) for e in des]
    k0 = sortperm(collect(zip(abs.(fi .- dt), abs.(sg .- sigma))))[1]
    pool_ = [e for e in des if Float64(e["frame_interval"]) == fi[k0] && Float64(e["sigma"]) == sg[k0]]
    keyf(e) = (Float64(get(e, "calibration_width", 1.0)), get(e, "summary_set", "rates") != EM["default_summary_set"])
    em = pool_[sortperm([keyf(e) for e in pool_])[1]]
    set = get(em, "summary_set", "rates"); keys_ = String.(EM["summary_sets"][set])
    coef = reduce(vcat, [permutedims(Float64.(r)) for r in em["coef"]]); sc = Float64.(em["scale"]); floor_ = Float64(EM["floor"])
    G = fil_grid(); P = fil_features(G) * coef
    function invert(y)
        best = Inf; kb = 0
        for k in 1:size(P, 1)
            d = 0.0
            for j in eachindex(y)
                isfinite(y[j]) && (d += ((P[k, j] - y[j]) / sc[j])^2)
            end
            d < best && (best = d; kb = k)
        end
        return exp.(G[kb, :])
    end
    M = res.track_metrics_long
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    sgroup = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    keep = [(m in keys_) && (ismissing(r) || r in ("", "soma")) && haskey(sgroup, String(s)) for (m, r, s) in zip(M.metric, M.reference, M.subject_id)]
    T = M[keep, :]; nrow(T) == 0 && return empty
    T.group = [sgroup[String(s)] for s in T.subject_id]
    cal = get(em, "calibration", Dict()); rows = NamedTuple[]
    for (g, ep) in sort(unique(collect(zip(T.group, String.(T.epoch)))))
        z = T[(T.group .== g) .& (T.epoch .== ep), :]
        tids = sort(unique(String.(z.track_id))); nt = length(tids); nt < 5 && continue
        V = [[Float64.(z.value[(z.track_id .== t) .& (z.metric .== k)]) for k in keys_] for t in tids]
        est = invert(fil_summaries_of(V, 1:nt, length(keys_), floor_))
        B = boot_indices(nt, 7)[1:min(200, size(boot_indices(nt, 7), 1)), :]
        Z = permutedims(reshape(fil_normals(7007, size(B, 1) * length(sc)), length(sc), size(B, 1)))
        bs = zeros(size(B, 1), 3); br = zeros(size(B, 1), 3)
        for r in 1:size(B, 1)
            y = fil_summaries_of(V, B[r, :], length(keys_), floor_); bs[r, :] = invert(y); br[r, :] = invert(y .+ Z[r, :] .* sc)
        end
        bs = log.(bs); br = log.(br)
        vals = Pair{Symbol,Any}[:group => g, :epoch => ep, :n_tracks => nt, :emulator_frame_interval => Float64(em["frame_interval"]),
                                :emulator_sigma => Float64(em["sigma"]), :summary_set => set]
        for j in 1:3
            k = FIL_PARAMS[j]; a = sort(bs[:, j]); b = sort(br[:, j]); lo = qtl(b, 0.05); hi = qtl(b, 0.95)
            half = max((hi - lo) / 2, FIL_MIN_HALF); f = Float64(get(cal, k, 1.0))
            push!(vals, Symbol(k) => est[j], Symbol(k * "_ci90_low") => est[j] * exp(-f * half), Symbol(k * "_ci90_high") => est[j] * exp(f * half),
                  Symbol(k * "_calibration_factor") => f, Symbol(k * "_bootstrap_ci90_low") => exp(qtl(a, 0.05)), Symbol(k * "_bootstrap_ci90_high") => exp(qtl(a, 0.95)))
        end
        push!(vals, :data_kind => get(ds.acq, "data_kind", "empirical"),
              :causal_use => "filament parameters, conditional on the rung-7 model (Brownian ratchet, Poisson filament number) and its emulator; fixed kon, koff, delta, v_r")
        push!(rows, NamedTuple(vals))
    end
    return (filament_groups=DataFrame(rows),)
end
