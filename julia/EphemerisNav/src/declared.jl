# Cards that need a target or a margin declared by the user: port of python/ephemeris_nav/declared.py (same tables in, same rows out).
function decl_km(t, e)
    s = 1.0
    for v in sort(unique(t[e]))
        s *= 1 - count(i -> e[i] && t[i] == v, eachindex(t)) / count(>=(v), t); s <= 0.5 + 1e-12 && return v
    end
    return NaN
end
function decl_hull(x, y)
    p = sort(unique(collect(zip(x, y)))); cr(o, a, b) = (a[1] - o[1]) * (b[2] - o[2]) - (a[2] - o[2]) * (b[1] - o[1]); out = eltype(p)[]
    for seq in (p, reverse(p))
        h = eltype(p)[]
        for q in seq
            while length(h) >= 2 && cr(h[end-1], h[end], q) <= 0
                pop!(h)
            end
            push!(h, q)
        end
        append!(out, h[1:end-1])
    end
    return out
end
function decl_detection(f, x, y, a, dt)
    V = decl_hull(x, y); h = a / 2; t = (f .- minimum(f)) .* dt; e = maximum(t); (length(V) < 3 || e <= 0) && return (NaN, NaN, 0)
    g(v) = [(i + 0.5) * h for i in floor(Int, minimum(v) / h):floor(Int, maximum(v) / h)]; m = length(V)
    T = [(X, Y) for X in g(x) for Y in g(y) if all((V[i%m+1][1] - V[i][1]) * (Y - V[i][2]) - (V[i%m+1][2] - V[i][2]) * (X - V[i][1]) >= -1e-9 for i in 1:m)]
    length(T) < 10 && return (NaN, NaN, length(T))
    best = [minimum((t[i] for i in eachindex(t) if (X - x[i])^2 + (Y - y[i])^2 <= a * a + 1e-9); init=Inf) for (X, Y) in T]
    return (mean(min.(best, e)), mean(isfinite.(best)), length(T))
end
"decl_detection in space: a cubic lattice of side a / 2 in the volume of the hull, and a target is found within a ball of radius a."
function decl_detection3(f, p::Vector{V3}, a, dt)
    H = hull3(p); h = a / 2; t = (f .- minimum(f)) .* dt; e = maximum(t); (H.N === nothing || e <= 0) && return (NaN, NaN, 0)
    g(k) = [(i + 0.5) * h for i in floor(Int, minimum(q[k] for q in p) / h):floor(Int, maximum(q[k] for q in p) / h)]; T = V3[]
    for X in g(1), Y in g(2), Z in g(3)
        q = (X, Y, Z); all(dot3(q, H.N[j]) - H.c[j] <= 1e-9 for j in eachindex(H.N)) && push!(T, q)
    end
    length(T) < 10 && return (NaN, NaN, length(T))
    best = [minimum((t[i] for i in eachindex(t) if (q[1] - p[i][1])^2 + (q[2] - p[i][2])^2 + (q[3] - p[i][3])^2 <= a * a + 1e-9); init=Inf) for q in T]
    return (mean(min.(best, e)), mean(isfinite.(best)), length(T))
end
function equivalence(C, acq)
    D = something(get(acq, "declared", nothing), Dict()); m = something(get(D, "equivalence_margin", nothing), Dict()); rows = NamedTuple[]
    (isempty(m) || nrow(C) == 0) && return DataFrame()
    for r in eachrow(C), (scale, mg, v, lo, hi) in (("hedges_g", get(m, "hedges_g", nothing), r.hedges_g, r.g_ci90_low, r.g_ci90_high), ("difference", get(m, r.metric, nothing), r.difference, r.difference_ci90_low, r.difference_ci90_high))
        (mg === nothing || isnan(v) || isnan(lo) || isnan(hi)) && continue
        i = lo > -mg && hi < mg; b = lo > mg || hi < -mg
        push!(rows, (contrast=r.contrast, epoch=r.epoch, reference=r.reference, metric=r.metric, unit_of_inference=r.unit_of_inference, scale=scale, margin=Float64(mg), estimate=v, ci90_low=lo, ci90_high=hi, inside=Int(i), beyond=Int(b),
                     reading=i ? "equivalent within the margin" : (b ? "beyond the margin" : "not separated at this size"), reason=string(something(get(D, "equivalence_reason", nothing), "no reason declared")), data_kind=r.data_kind))
    end
    return DataFrame(rows)
end
function declared(ds, res)
    A = ds.acq; D = something(get(A, "declared", nothing), Dict()); R = res.steps_reference; dt = Float64(A["frame_interval"]); Tm = A["time_unit"]; kind = get(A, "data_kind", "empirical")
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]; sg = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tp = ds.tracks[(ds.tracks.role .== "tip") .& [haskey(sg, s) for s in ds.tracks.subject_id], :]; ts = Dict(zip(tp.track_id, tp.subject_id)); tu = Dict(zip(tp.track_id, tp.unit_id)); G = NamedTuple[]; P = NamedTuple[]; U = NamedTuple[]
    grp(g, ep, ref, metric, v, ci, unit, n, of, what) = push!(G, (group=g, epoch=ep, reference=ref, metric=metric, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), n_of=of, data_kind=kind, causal_use="conditional on the declared " * what))
    rad = something(get(D, "target_radius", nothing), Dict())
    if !isempty(rad) && nrow(R) > 0
        for z in groupby(R[[haskey(rad, r) && haskey(ts, t) for (r, t) in zip(R.reference, R.track_id)], :], [:track_id, :epoch, :reference]; sort=true)
            r = Float64(rad[z.reference[1]]); d = Dict{Int,Float64}(z.frame0[i] => z.range0[i] for i in 1:nrow(z)); t = z.track_id[1]
            for i in 1:nrow(z)
                d[z.frame0[i]+1] = z.range1[i]
            end
            f = sort(collect(keys(d))); hit = [k for k in f if d[k] <= r + 1e-9]; st = !isempty(hit) && hit[1] == f[1] ? "inside at start" : (isempty(hit) ? "censored" : "captured")
            push!(P, (track_id=t, epoch=z.epoch[1], reference=z.reference[1], target_radius=r, first_passage_time=st == "captured" ? (hit[1] - f[1]) * dt : NaN, follow_up=(f[end] - f[1]) * dt, status=st, unit=Tm, group=sg[ts[t]], subject_id=ts[t], unit_id=tu[t], data_kind=kind))
        end
        for (g, ep, ref) in sort(unique([(p.group, p.epoch, p.reference) for p in P]))
            z = [p for p in P if (p.group, p.epoch, p.reference) == (g, ep, ref) && p.status != "inside at start"]; e = Bool[p.status == "captured" for p in z]; t = Float64[p.status == "captured" ? p.first_passage_time : p.follow_up for p in z]
            grp(g, ep, ref, "n6.capture_probability", isempty(e) ? NaN : mean(e), boot_ci(sort(Float64.(e))), "1", length(e), "tracks", "target radius"); grp(g, ep, ref, "n6.first_passage_time.median", decl_km(t, e), (NaN, NaN), Tm, length(e), "tracks", "target radius")
        end
    end
    if get(D, "detection_radius", nothing) !== nothing
        a = Float64(D["detection_radius"]); O = ds.obs[[haskey(ts, t) for t in ds.obs.track_id], :]
        for z in groupby(O, :unit_id; sort=true), (ep, lo, hi) in epochs_for(ds, String(z.subject_id[1]))
            q = z[(z.frame .>= lo) .& (z.frame .<= hi), :]; nrow(q) < 3 && continue; m, sh, n = in_space(A) ? decl_detection3(q.frame, points3(q.x, q.y, q.z), a, dt) : decl_detection(q.frame, Float64.(q.x), Float64.(q.y), a, dt); s = z.subject_id[1]
            push!(U, (unit_id=z.unit_id[1], epoch=ep, detection_radius=a, detection_time=m, share_found=sh, targets=n, follow_up=(maximum(q.frame) - minimum(q.frame)) * dt, unit=Tm, group=sg[s], subject_id=s, data_kind=kind))
        end
        for (g, ep) in sort(unique([(p.group, p.epoch) for p in U])), (m, c, un) in (("n18.detection_time.restricted_mean", :detection_time, Tm), ("n18.detection_time.share_found", :share_found, "1"))
            v = sort(Float64[p[c] for p in U if p.group == g && p.epoch == ep && !isnan(p[c])]); grp(g, ep, "", m, isempty(v) ? NaN : mean(v), boot_ci(v), un, length(v), "units", "detection radius")
        end
    end
    return (declared_tracks=DataFrame(P), declared_units=DataFrame(U), declared_groups=DataFrame(G), equivalence=equivalence(res.contrasts, A))
end
