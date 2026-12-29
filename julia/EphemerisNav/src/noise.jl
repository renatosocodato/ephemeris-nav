# Noise floor and recoverability of every value, through the instrument twin. The definition is in python/ephemeris_nav/noise.py; the same
# replicates of the same generator are drawn here, so the three languages give the same table.
const TAU = 0.25
const Z_FLOOR = 2.0
const PATH_LENGTH = "n2.path_length"
const BUILT_ON_PATH = Set(["n2.straightness", "n2.tortuosity", "n2.sinuosity", "n5.persistence_length", "n6.chemotactic_index", "n6.forward_migration_index", "n12.response_gain",
    "n15.maximum_excursion", "n15.hull_perimeter_ratio", "n15.hull_area_ratio", "n15.hull_volume_ratio", "n17.bundle_persistence_length", "n18.search_efficiency", "n20.persistence_number"])
const BOTH_EPOCHS = Set(["n12.response_gain"])
const ENTITY = (track_metrics_long=:track_id, unit_metrics_long=:unit_id, field_metrics_long=:subject_id)

"Per-axis SD of the marking error: declared, else half the root-mean-square step of the stillest reference marked anew in every frame, else nothing."
function marking_error(ds, Q)
    for k in ("localization_error", "marking_error")
        v = get(ds.acq, k, nothing); v !== nothing && return Float64(v)
    end
    g(q) = Dict(string(r.reference) => Float64(r.value) for r in eachrow(Q) if r.quantity == "n0.reference_jitter." * q)
    rms, moved, chance = g("rms_step"), g("share_of_steps_moved"), g("unmoved_by_chance")
    ok = [(v, r) for (r, v) in rms if v > 0 && 1 - moved[r] <= chance[r] + HELD_MARGIN]; isempty(ok) && return nothing
    v, r = minimum(ok)
    return (in_space(ds.acq) ? g("rms_step_plane")[r] : v) / 2      # with z, the steps of the reference in the plane alone
end

"SD of the marking error along z: declared, else the root-mean-square step along z of the stillest usable reference over sqrt(2), else that of the plane."
function marking_error_z(ds, Q, sigma)
    v = get(ds.acq, "localization_error_z", nothing); v !== nothing && return Float64(v)
    g(q) = Dict(string(r.reference) => Float64(r.value) for r in eachrow(Q) if r.quantity == "n0.reference_jitter." * q)
    rms, moved, chance, z = g("rms_step"), g("share_of_steps_moved"), g("unmoved_by_chance"), g("rms_step_z")
    ok = [(v, r) for (r, v) in rms if v > 0 && 1 - moved[r] <= chance[r] + HELD_MARGIN]
    return !isempty(ok) && get(z, minimum(ok)[2], 0.0) > 0 ? z[minimum(ok)[2]] / sqrt(2) : sigma
end

"Every tracked point held at its mean observed position."
function freeze(ds)
    o = copy(ds.obs); o.x = Float64.(o.x); o.y = Float64.(o.y); d3 = in_space(ds.acq)
    for g in groupby(o, :track_id)
        g.x .= mean(g.x); g.y .= mean(g.y); d3 && (g.z .= mean(g.z))
    end
    o.data_kind .= "in_silico"
    return merge(ds, (obs=o,))
end

entity_key(tab, d, i) = (tab, string(d[i, ENTITY[tab]]), string(d.epoch[i]), string(d.reference[i]), string(d.metric[i]))

"One row per value of the three metric tables: floor, second dose of the error, spread between units, the conditions and the flag."
function noise_quality(ds, res; replicates::Int=20, seed::Float64=RNG_SEED)
    s0 = marking_error(ds, res.metrology); known = s0 !== nothing; lat = recording_lattices(res.metrology); several = length(unique(values(lat))) > 1
    par = Dict{String,Any}("sigma" => known ? s0 : 0.0, "quantum" => several ? lat : maximum(values(lat); init=0.0), "seed" => seed)
    if in_space(ds.acq)
        lz = recording_lattices(res.metrology, "n0.recording_lattice.z"); par["sigma_z"] = known ? marking_error_z(ds, res.metrology, s0) : 0.0; par["quantum_z"] = length(unique(values(lz))) > 1 ? lz : maximum(values(lz); init=0.0)
    end
    still = freeze(ds)
    tabs = [t for t in keys(ENTITY) if nrow(res[t]) > 0]; ks = [entity_key(t, res[t], i) for t in tabs for i in 1:nrow(res[t])]; vs = Float64[res[t].value[i] for t in tabs for i in 1:nrow(res[t])]
    at = Dict(k => i for (i, k) in enumerate(ks)); n = length(ks); F = fill(NaN, n, replicates); D = fill(NaN, n, replicates)
    for r in 1:replicates, (base, X, first_) in ((still, F, 0), (ds, D, replicates))
        m = compute(twin(base, merge(par, Dict("replicate" => first_ + r - 1))); summaries=false)
        for t in tabs, i in 1:nrow(m[t])
            j = get(at, entity_key(t, m[t], i), 0); j > 0 && (X[j, r] = m[t].value[i])
        end
    end
    sd(x) = length(x) > 1 ? std(x) : NaN
    pools = Dict{NTuple{4,String},Vector{Float64}}(); pool_of(k) = (string(k[1]), k[3], k[4], k[5])
    for (k, v) in zip(ks, vs); isnan(v) || push!(get!(pools, pool_of(k), Float64[]), v); end
    spread = Dict(k => sd(v) for (k, v) in pools); rows = NamedTuple[]
    for (i, k) in enumerate(ks)
        v = vs[i]; f = filter(isfinite, F[i, :]); d = filter(isfinite, D[i, :]); fm = isempty(f) ? NaN : mean(f); fs = sd(f); rm = isempty(d) ? NaN : mean(d); rs = sd(d); sp = get(spread, pool_of(k), NaN); tol = 1e-9 * max(1.0, abs(v))
        dis = stab = und = missing; rec = "unknown"
        if known && isfinite(v) && length(f) >= 2 && length(d) >= 2
            if rs <= tol && abs(rm - v) <= tol
                dis = stab = und = true; rec = "yes"
            else
                dis = abs(v - fm) > (fs > tol ? Z_FLOOR * fs : 0.0) + tol
                if isfinite(sp) && sp > 0
                    stab = rs <= TAU * sp + tol; und = abs(rm - v) <= TAU * sp + tol; rec = dis && stab && und ? "yes" : "no"
                end
            end
        end
        push!(rows, (table=string(k[1]), entity=k[2], epoch=k[3], reference=k[4], metric=k[5], value=v, floor_mean=fm, floor_sd=fs, n_floor=length(f), renoise_mean=rm, renoise_sd=rs, n_renoise=length(d),
            between_sd=sp, distinguishable=dis, stable=stab, undrifted=und, recoverable=rec))
    end
    path = Dict((r.entity, r.epoch) => r.recoverable for r in rows if r.metric == PATH_LENGTH); via = Union{Missing,Bool}[]; out = String[]
    for r in rows
        if !(r.metric in BUILT_ON_PATH)
            push!(via, missing); push!(out, r.recoverable); continue
        end
        s = r.metric in BOTH_EPOCHS ? [v for (k, v) in path if k[1] == r.entity] : [get(path, (r.entity, r.epoch), "unknown")]
        p = "no" in s ? false : !isempty(s) && all(==("yes"), s) ? true : missing
        push!(via, p); push!(out, r.recoverable != "yes" || p === true ? r.recoverable : p === missing ? "unknown" : "no")
    end
    N = DataFrame(rows); N.recoverable = out; insertcols!(N, :recoverable, :path_recoverable => via)
    return N
end

"The metric tables with noise_floor and recoverable written in, and the table noise added."
function attach_noise(res, N)
    at = Dict((Symbol(r.table), r.entity, r.epoch, r.reference, r.metric) => (r.floor_mean, r.recoverable) for r in eachrow(N))
    new = map(collect(keys(ENTITY))) do t
        d = copy(res[t]); nrow(d) == 0 && return t => d
        q = [at[entity_key(t, d, i)] for i in 1:nrow(d)]; d.noise_floor = first.(q); d.recoverable = last.(q); t => d
    end
    return merge(res, NamedTuple(new), (noise=N,))
end
