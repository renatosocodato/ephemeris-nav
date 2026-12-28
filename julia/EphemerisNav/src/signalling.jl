# Rung 4, the response to the event: port of python/ephemeris_nav/signalling.py (same tables in, same rows out; conformance).
const SIG_HALF = 0.5; const SIG_A_MIN = 5.0; const SIG_WINDOW = 10.0; const SIG_D_NEAR = 15.0

function sig_per_track(SR, dt, d_near)
    z = SR[(SR.reference .== "lesion") .& (SR.epoch .== "post"), :]; z = sort(z, [:track_id, :frame0])
    rows = NamedTuple[]
    for g in groupby(z, :track_id; sort=true)
        f = vcat(Float64.(g.frame0), Float64(g.frame0[end] + 1)); d = vcat(g.range0, g.range1[end])
        length(d) < 5 && continue
        t = (f .- f[1]) .* dt; A = d[1] .- d; amax = maximum(A)
        onset = amax >= SIG_A_MIN ? t[findfirst(>=(SIG_HALF * amax), A)] : NaN
        rise = amax >= SIG_A_MIN ? t[findfirst(>=(0.9amax), A)] - t[findfirst(>=(0.1amax), A)] : NaN
        near = findall(<=(d_near), d); cut = isempty(near) ? length(d) : near[1]
        Af = A[1:cut]; tf = t[1:cut]; w = Int(round(SIG_WINDOW / dt))
        rate = length(Af) > w ? [(Af[i+w] - Af[i]) / (tf[i+w] - tf[i]) for i in 1:(length(Af)-w)] : Float64[]
        ai = (length(rate) >= 2 && maximum(rate) > 0) ? 1 - rate[end] / maximum(rate) : NaN
        push!(rows, (track_id=String(g.track_id[1]), r0=d[1], max_approach=amax, onset=onset, rise_time=rise, adaptation_index=ai, responsive=amax >= SIG_A_MIN,
                     reached_near_field=!isempty(near)))
    end
    return rows
end
function sig_fit(xx, yy)
    xc = xx .- mean(xx); s = sum(xc .* xc); b = s > 0 ? sum(xc .* (yy .- mean(yy))) / s : NaN
    return b, mean(yy) - b * mean(xx)
end
function sig_diffusivity(z)
    z = [r for r in z if r.responsive && !isnan(r.onset)]
    length(z) < 5 && return (n=length(z), D=NaN, lo=NaN, hi=NaN, delay=NaN, gamma=NaN)
    x = [r.r0^2 for r in z]; y = [r.onset for r in z]; b, a = sig_fit(x, y)
    gm, _ = sig_fit(log.([r.r0 for r in z]), log.(max.(y, 1e-9)))
    B = boot_indices(length(z), 3); Db = Float64[]
    for k in 1:size(B, 1)
        bb, _ = sig_fit(x[B[k, :]], y[B[k, :]])
        v = (!isnan(bb) && bb > 0) ? 1 / (6bb) : NaN; isfinite(v) && push!(Db, v)
    end
    sort!(Db)
    return (n=length(z), D=(!isnan(b) && b > 0) ? 1 / (6b) : NaN, lo=isempty(Db) ? NaN : qtl(Db, 0.05), hi=isempty(Db) ? NaN : qtl(Db, 0.95), delay=a, gamma=gm)
end
function sig_median(v)
    v = sort(filter(!isnan, v)); n = length(v)
    n == 0 && return NaN
    return isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
end

function signalling(ds, res)
    SR = res.steps_reference
    empty = (signalling_tracks=DataFrame(), signalling_groups=DataFrame(), signalling_long=DataFrame())
    (nrow(SR) == 0 || !any((SR.reference .== "lesion") .& (SR.epoch .== "post"))) && return empty
    dt = Float64(ds.acq["frame_interval"]); kind = get(ds.acq, "data_kind", "empirical"); did = get(ds.acq, "dataset_id", "")
    dn = haskey(ds.acq, "response_near_radius") && ds.acq["response_near_radius"] !== nothing ? Float64(ds.acq["response_near_radius"]) : SIG_D_NEAR
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    sgroup = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tips = ds.tracks[ds.tracks.role .== "tip", :]
    tinfo = Dict(String(tips.track_id[i]) => (String(tips.subject_id[i]), String(tips.unit_id[i])) for i in 1:nrow(tips))
    P = [r for r in sig_per_track(SR, dt, dn) if haskey(tinfo, r.track_id)]
    isempty(P) && return empty
    T = [merge(r, (subject_id=tinfo[r.track_id][1], unit_id=tinfo[r.track_id][2], group=get(sgroup, tinfo[r.track_id][1], ""), data_kind=kind)) for r in P]
    G = NamedTuple[]
    for g in sort(unique([r.group for r in T]))
        z = [r for r in T if r.group == g]; d = sig_diffusivity(z)
        push!(G, (group=g, epoch="post", reference="lesion", n_responsive=d.n, n_tips=length(z), D_cue=d.D, D_cue_ci90_low=d.lo, D_cue_ci90_high=d.hi,
                  delay=d.delay, onset_distance_exponent=d.gamma, median_adaptation_index=sig_median([r.adaptation_index for r in z]), data_kind=kind,
                  causal_use="effective cue diffusivity, conditional on onset tracking the arrival of a cue from a point source"))
    end
    L = NamedTuple[]
    for r in T, (m, v, u) in (("n12.onset_half_approach", r.onset, ds.acq["time_unit"]), ("n12.rise_time", r.rise_time, ds.acq["time_unit"]), ("n12.adaptation_index", r.adaptation_index, "1"),
                              ("n12.max_approach", r.max_approach, ds.acq["length_unit"]))
        push!(L, (dataset_id=did, subject_id=r.subject_id, unit_id=r.unit_id, track_id=r.track_id, epoch="post", reference="lesion", metric=m, value=v, unit=u,
                  n_steps=0, data_kind=kind))
    end
    return (signalling_tracks=DataFrame(T), signalling_groups=DataFrame(G), signalling_long=DataFrame(L))
end
