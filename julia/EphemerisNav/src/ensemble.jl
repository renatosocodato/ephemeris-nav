# Cards of a group of tracks: port of python/ephemeris_nav/ensemble.py (same tables in, same rows out; conformance).
const ENS_FINGER = [("n3.mean_speed", ""), ("n3.speed_cv", ""), ("n3.pause_fraction", ""), ("n5.anomalous_exponent", ""), ("n2.radius_of_gyration", ""),
                    ("n4.radial_persistence", "soma"), ("n6.approach_rate", "soma"), ("n4.entropy_rate", "soma")]
const ENS_K = 8; const ENS_W = 10; const ENS_BR = 10.0; const ENS_BT = 10.0; const ENS_BG = 5.0; const ENS_RM = 50.0
const ENS_STATE = Dict("outward" => 0, "zero" => 1, "inward" => 2)
ens_ols(x, y) = isempty(x) ? NaN : (xc = x .- mean(x); s = sum(xc .* xc); s > EPS2 ? sum(xc .* (y .- mean(y))) / s : NaN)
function ens_boot(n, f; need=5)
    n < need && return (NaN, NaN)
    B = boot_indices(n, 9); v = [f(B[k, :]) for k in 1:size(B, 1)]; v = sort(v[isfinite.(v)])
    return isempty(v) ? (NaN, NaN) : (qtl(v, 0.05), qtl(v, 0.95))
end
function ens_runs(f, s, t)
    out = Float64[]; cur = 0.0; n = length(f)
    for j in 1:n
        s[j] > 0 && (cur += s[j])
        go = s[j] > 0 && j < n && f[j+1] == f[j] + 1 && !isnan(t[j]) && cos(t[j]) > 1e-9
        if !go && cur > 0
            push!(out, cur); cur = 0.0
        end
    end
    return out
end
function ens_transfer(y1, y0, x0)
    n = length(y1); H(v) = (p = [a / n for a in v if a > 0]; -sum(p .* log.(p)))
    function te(x)
        c = zeros(3, 3, 3)
        for i in 1:n
            c[y1[i]+1, y0[i]+1, x[i]+1] += 1
        end
        return H(vec(sum(c, dims=3))) + H(vec(sum(c, dims=1))) - H(vec(sum(c, dims=(1, 3)))) - H(vec(c))
    end
    return (te(x0) - mean([te(circshift(x0, -k * div(n, 10))) for k in 1:9])) / log(2)
end
function ens_composite(x)
    m = mean(x); a = 2 / m; b = 0.5 / m; w = 0.5; n = length(x)
    for _ in 1:200
        p = w .* a .* exp.(-a .* x); q = (1 - w) .* b .* exp.(-b .* x); r = p ./ (p .+ q); sr = sum(r); sa = sum(r .* x); sb = sum((1 .- r) .* x)
        (min(sr, n - sr) < 1e-9 || min(sa, sb) < 1e-9 * m) && break
        w = sr / n; a = sr / sa; b = (n - sr) / sb
    end
    return sum(log.(w .* a .* exp.(-a .* x) .+ (1 - w) .* b .* exp.(-b .* x)))
end
function ens_capacity(cnt)
    cnt = cnt[vec(sum(cnt, dims=2)) .> 0, vec(sum(cnt, dims=1)) .> 0]; P = cnt ./ sum(cnt, dims=2); k, m = size(P); p = fill(1 / k, k)
    Df(p) = (q = [sum(p .* P[:, j]) for j in 1:m]; [sum(P[i, j] > 0 ? P[i, j] * log(P[i, j] / q[j]) : 0.0 for j in 1:m) for i in 1:k])
    for _ in 1:300
        p = p .* exp.(Df(p)); p = p ./ sum(p)
    end
    return (sum(p .* Df(p)) - (k - 1) * (m - 1) / (2sum(cnt))) / log(2)
end
function ens_partition(y, keys_)
    n = length(y); code(k) = (d = Dict{eltype(k),Int}(); [get!(d, v, length(d) + 1) for v in k]); K = vcat([ones(Int, n)], [code(k) for k in keys_], [collect(1:n)]); m = length(K); A = zeros(m, m); T = zeros(m)
    count_(k) = (c = zeros(maximum(k)); foreach(i -> c[i] += 1, k); c)
    for g in 1:m
        ng = count_(K[g]); s = zeros(length(ng))
        for i in 1:n
            s[K[g][i]] += y[i]
        end
        T[g] = sum(s .^ 2 ./ ng); A[g, 1] = n
        for l in 2:m
            if l <= g
                A[g, l] = n
            else
                nl = count_(K[l]); par = zeros(Int, length(nl)); par[K[l]] = K[g]; A[g, l] = sum(nl .^ 2 ./ ng[par])
            end
        end
    end
    D = diff(A, dims=1)[:, 2:end]; t = diff(T); v = zeros(m - 1)
    for i in (m-1):-1:1
        abs(D[i, i]) < 1e-9 * n && return nothing
        v[i] = (t[i] - sum(Float64[D[i, j] * v[j] for j in (i+1):(m-1)])) / D[i, i]
    end
    v = max.(v, 0.0)
    return sum(v) > 0 ? v ./ sum(v) : nothing
end

function ensemble(ds, res)
    S, R, M = res.steps, res.steps_reference, res.track_metrics_long; empty = (ensemble_metrics=DataFrame(), ensemble_maps=DataFrame(), fingerprints=DataFrame())
    nrow(S) == 0 && return empty
    d3 = in_space(ds.acq)
    dt = Float64(ds.acq["frame_interval"]); L = ds.acq["length_unit"]; Tm = ds.acq["time_unit"]; kind = get(ds.acq, "data_kind", "empirical"); none = (NaN, NaN)
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]; sg = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tp = ds.tracks[ds.tracks.role .== "tip", :]; tg = Dict{String,String}(); tu = Dict{String,String}(); ts = Dict{String,String}()
    for r in eachrow(tp)
        haskey(sg, r.subject_id) && (tg[r.track_id] = sg[r.subject_id]; tu[r.track_id] = r.unit_id; ts[r.track_id] = r.subject_id)
    end
    S = S[[haskey(tg, t) for t in S.track_id], :]; S.group = [tg[t] for t in S.track_id]
    if nrow(R) > 0
        R = R[[haskey(tg, t) for t in R.track_id], :]; R.group = [tg[t] for t in R.track_id]
    end
    val = Dict((String(M.track_id[i]), String(M.epoch[i]), String(M.reference[i]), String(M.metric[i])) => Float64(M.value[i]) for i in 1:nrow(M) if !isnan(M.value[i]))
    rows = NamedTuple[]; maps = NamedTuple[]; fing = NamedTuple[]
    add(g, ep, ref, metric, v, ci, unit, n, of, cause="descriptive") = push!(rows, (group=g, epoch=ep, reference=ref, metric=metric, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), n_of=of, data_kind=kind, causal_use=cause))
    cell(metric, g, ep, ref, b1, w1, b2, w2, v, n, unit) = push!(maps, (metric=metric, group=g, epoch=ep, reference=ref, bin1=Int(b1), low1=b1 * w1, high1=(b1 + 1) * w1, bin2=Int(b2), low2=b2 * w2, high2=(b2 + 1) * w2, value=Float64(v), n=Int(n), unit=unit, data_kind=kind))
    ob = ds.obs; o_ = ob[[haskey(tg, t) for t in ob.track_id], :]; ev = Dict{String,Int}()
    for s in keys(sg)
        e = epochs_for(ds, s); length(e) > 1 && (ev[s] = e[2][2])
    end
    for z0 in groupby(S, [:group, :epoch]; sort=true)
        z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); ep = String(z.epoch[1]); tids = sort(unique(String.(z.track_id))); ti = Dict(t => i for (i, t) in enumerate(tids)); tc = [ti[t] for t in z.track_id]
        x = [val[(t, ep, "", "n5.msd.lag1")] for t in tids if haskey(val, (t, ep, "", "n5.msd.lag1"))]; eb(v) = (m = mean(v); m > EPS2 ? mean((v .- m) .^ 2) / m^2 : NaN)
        add(g, ep, "", "n5.ergodicity_breaking", length(x) >= 5 ? eb(x) : NaN, ens_boot(length(x), i -> eb(x[i])), "1", length(x), "tracks")
        l = z.planar_speed .* dt; mu = NaN; vz = NaN; ci = none; nt = 0
        if count(>(0), l) >= 40
            x0 = qtl(sort(l[l .> 0]), 0.75); up = l .>= x0 - 1e-9; q = log.(max.(l[up] ./ x0, 1.0)); nt = count(up); e = max.(l[up] .- x0, 0.0)
            if sum(q) > 1e-9
                mu = 1 + nt / sum(q); lam = 1 / mean(e); d = (log((mu - 1) / x0) .- mu .* q) .- (log(lam) .- lam .* e); sdv = sqrt(mean((d .- mean(d)) .^ 2)); sdv > 1e-12 && (vz = sum(d) / (sqrt(nt) * sdv))
                a = zeros(length(tids)); b = zeros(length(tids))
                for (k, w) in zip(tc[up], q)
                    a[k] += 1; b[k] += w
                end
                ci = ens_boot(length(tids), i -> sum(b[i]) > 1e-9 ? 1 + sum(a[i]) / sum(b[i]) : NaN)
            end
        end
        add(g, ep, "", "n5.step_tail_exponent.mu", mu, ci, "1", nt, "steps"); add(g, ep, "", "n5.step_tail_exponent.vuong_z", vz, none, "1", nt, "steps")
        rl = Float64[]
        for t in tids
            k = z.track_id .== t; append!(rl, ens_runs(z.frame0[k], z.planar_speed[k], z.turning_angle[k]) .* dt)
        end
        n = length(rl); w = fill(NaN, 3); mu = NaN
        if n >= 50 && maximum(rl) > minimum(rl) * (1 + 1e-9)
            x0 = minimum(rl); q = log.(rl ./ x0); e = rl .- x0; mu = 1 + n / sum(q)
            aic = [2 - 2 * (n * log((mu - 1) / x0) - mu * sum(q)), 2 - 2 * (-n * log(mean(e)) - n), 6 - 2 * ens_composite(e)]; w = exp.(-(aic .- minimum(aic)) ./ 2); w = w ./ sum(w)
        end
        for (nm, v) in zip(("weight_power_law", "weight_exponential", "weight_composite", "mu"), vcat(w, mu))
            add(g, ep, "", "n18.levy_foraging_test." * nm, v, none, "1", n, "runs", "conditional on the three candidate laws")
        end
        pt = nrow(z) >= 10 ? ens_partition(Float64.(z.planar_speed), [[ts[t] for t in z.track_id], [tu[t] for t in z.track_id], String.(z.track_id)]) : nothing
        for (i, nm) in enumerate(("subject", "unit", "track", "step"))
            add(g, ep, "", "n13.variance_partition." * nm, pt === nothing ? NaN : pt[i], none, "1", nrow(z), "steps")
        end
    end
    refs = nrow(R) > 0 ? sort(unique(String.(R.reference))) : String[]
    hs = Dict((String(S.track_id[i]), String(S.epoch[i]), S.frame0[i]) => (S.heading[i], S.planar_speed[i], d3 ? S.elevation[i] : 0.0) for i in 1:nrow(S))
    for z0 in (nrow(R) > 0 ? groupby(R, [:group, :epoch, :reference]; sort=true) : [])
        z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); ep = String(z.epoch[1]); rf = String(z.reference[1]); zt = Dict(String(q.track_id[1]) => q for q in groupby(z, :track_id)); tids = sort(collect(keys(zt)))
        st = zeros(length(tids), 10)
        for (i, t) in enumerate(tids)
            q = zt[t]; d = Dict{Int,Float64}()
            for j in 1:nrow(q)
                d[q.frame0[j]] = q.range0[j]
            end
            for j in 1:nrow(q)
                d[q.frame0[j]+1] = q.range1[j]
            end
            m = mean(q.range1 .- q.range0); st[i, 1] = m * nrow(q); st[i, 2] = nrow(q)
            for k in 1:4
                v = [d[a+k] - d[a] for a in sort(collect(keys(d))) if haskey(d, a + k)]; st[i, 1+2k] = sum(Float64[(a - k * m)^2 for a in v]); st[i, 2+2k] = length(v)
            end
        end
        ddl(ix) = (s = vec(sum(st[ix, :], dims=1)); v = s[1] / s[2]; (minimum(s[4:2:10]) == 0 || abs(v) <= EPS_ZERO) ? NaN : ens_ols([1.0, 2, 3, 4], s[3:2:9] ./ s[4:2:10]) / abs(v))
        add(g, ep, rf, "n20.drift_diffusion_length", ddl(1:length(tids)), ens_boot(length(tids), ddl), L, length(tids), "tracks")
        md(a) = a - 2pi * floor(a / (2pi)); sec(a) = mod(Int(floor((md(a + pi) + 1e-9) / (2pi / ENS_K))), ENS_K); cnt = zeros(ENS_K, ENS_K); nh = 0; cp = NaN
        for i in 1:nrow(z)
            a, s, el = hs[(String(z.track_id[i]), ep, z.frame0[i])]; (s > 0 && !isnan(z.bearing[i])) || continue
            nh += 1; d3 ? (cnt[octant(z.target_azimuth[i], z.target_elevation[i])+1, octant(a, el)+1] += 1) : (cnt[sec(md(a + z.bearing[i] + pi) - pi)+1, sec(a)+1] += 1)
        end
        nh >= 8 * ENS_K^2 && (cp = ens_capacity(cnt))
        add(g, ep, rf, "n11.gradient_sensing_capacity", cp, none, "bits/step", nh, "steps", "conditional on a memoryless channel")
        ct = Float64[]; er = Float64[]
        for t in tids
            b = filter(!isnan, zt[t].bearing); haskey(val, (t, ep, rf, "n6.commitment_time")) && !isempty(b) && (push!(ct, val[(t, ep, rf, "n6.commitment_time")]); push!(er, abs(b[end])))
        end
        add(g, ep, rf, "n11.speed_accuracy_tradeoff", length(ct) >= 5 ? ens_ols(ct, er) : NaN, ens_boot(length(ct), i -> ens_ols(ct[i], er[i])), "rad/" * Tm, length(ct), "tracks")
        if rf == "soma"
            us = sort(unique([tu[t] for t in tids])); a1 = Float64[]; a2 = Float64[]; te = Float64[]
            for u in us
                q = [t for t in tids if tu[t] == u && haskey(val, (t, ep, "", "n3.mean_speed"))]; isempty(q) && continue
                s = mean([val[(t, ep, "", "n3.mean_speed")] for t in q]); r = mean([mean(zt[t].range0) for t in q]); min(s, r) > 0 && (push!(a1, log(s)); push!(a2, log(r)))
            end
            add(g, ep, rf, "n20.speed_length_allometry", length(a1) >= 5 ? ens_ols(a2, a1) : NaN, ens_boot(length(a1), i -> ens_ols(a2[i], a1[i])), "1", length(a1), "units")
            seq = Dict(t => Dict(zt[t].frame0[i] => ENS_STATE[zt[t].radial_class[i]] for i in 1:nrow(zt[t])) for t in tids)
            for u in us
                q = [t for t in tids if tu[t] == u]; v = Float64[]
                for a in q, b in q
                    a == b && continue
                    X, Y = seq[a], seq[b]; f = [k for k in sort(collect(keys(Y))) if haskey(Y, k + 1) && haskey(X, k)]
                    length(f) >= 20 && push!(v, ens_transfer([Y[k+1] for k in f], [Y[k] for k in f], [X[k] for k in f]))
                end
                isempty(v) || push!(te, mean(v))
            end
            add(g, ep, rf, "n11.transfer_entropy", isempty(te) ? NaN : mean(te), ens_boot(length(te), i -> mean(te[i])), "bits/step", length(te), "units")
        end
        if rf == "lesion" && ep == "post"
            sm = Dict{Tuple{Int,Int},Float64}(); cn = Dict{Tuple{Int,Int},Int}()
            for i in 1:nrow(z)
                k = (floor(Int, z.range0[i] / ENS_BR), floor(Int, (z.frame0[i] - ev[ts[z.track_id[i]]]) * dt / ENS_BT + 1e-9)); sm[k] = get(sm, k, 0.0) - z.range_rate[i]; cn[k] = get(cn, k, 0) + 1
            end
            for (i, j) in sort(collect(keys(cn)))
                nb = [((2 - abs(a)) * (2 - abs(b)), (i + a, j + b)) for a in -1:1 for b in -1:1 if haskey(cn, (i + a, j + b))]
                cell("n10.response_surface", g, ep, rf, i, ENS_BR, j, ENS_BT, sum(w * sm[k] for (w, k) in nb) / sum(w * cn[k] for (w, k) in nb), cn[(i, j)], L * "/" * Tm)
            end
        end
    end
    if refs == ["lesion", "soma"]
        so = Dict((R.track_id[i], R.epoch[i], R.frame0[i]) => i for i in 1:nrow(R) if R.reference[i] == "soma"); C = Dict{Tuple{String,String},Dict{Tuple{Int,Int},Vector{Float64}}}(); N = Dict{Tuple{String,String},Int}()
        for i in 1:nrow(R)
            (R.reference[i] == "lesion" && haskey(so, (R.track_id[i], R.epoch[i], R.frame0[i]))) || continue
            j = so[(R.track_id[i], R.epoch[i], R.frame0[i])]; k = (String(R.group[i]), String(R.epoch[i])); N[k] = get(N, k, 0) + 1
            q = get!(get!(C, k, Dict{Tuple{Int,Int},Vector{Float64}}()), (floor(Int, (R.range0[i] + R.range1[i]) / 2 / ENS_BR), floor(Int, (R.range0[j] + R.range1[j]) / 2 / ENS_BR)), zeros(3))
            q[1] += R.range1[i] - R.range0[i]; q[2] += R.range1[j] - R.range0[j]; q[3] += 1
        end
        for k in sort(collect(keys(C))), b in sort(collect(keys(C[k])))
            q = C[k][b]; q[3] >= 10 || continue
            for (nm, v) in (("lesion", q[1]), ("soma", q[2]))
                cell("n7.probability_current." * nm, k[1], k[2], "lesion and soma", b[1], ENS_BR, b[2], ENS_BR, v / (N[k] * dt * ENS_BR^2), q[3], "1/($L*$Tm)")
            end
        end
    end
    for g in sort(unique(values(tg)))
        D = Float64[]; E = Bool[]
        for s in sort([k for k in keys(sg) if sg[k] == g])
            f = ob.frame[ob.subject_id .== s]; isempty(f) && continue
            for q in groupby(o_[o_.subject_id .== s, :], :track_id)
                push!(D, (maximum(q.frame) - minimum(q.frame) + 1) * dt); push!(E, minimum(q.frame) > minimum(f) && maximum(q.frame) < maximum(f))
            end
        end
        sv = 1.0; med = NaN; n = length(D)
        for t in sort(unique(D[E]))
            sv *= 1 - count(i -> E[i] && D[i] == t, 1:n) / count(>=(t), D); isnan(med) && sv <= 0.5 + 1e-12 && (med = t)
        end
        add(g, "all", "", "n9.protrusion_lifetime.median", med, none, Tm, n, "tracks"); add(g, "all", "", "n9.protrusion_lifetime.share_seen_whole", n > 0 ? sum(E) / n : NaN, none, "1", n, "tracks")
    end
    nb = Int(ENS_RM / ENS_BG); pc = Dict{Tuple{String,String},Tuple{Vector{Int},Vector{Float64}}}()
    for s in sort(unique(values(ts))), (ep, lo, hi) in epochs_for(ds, s)
        z = o_[(o_.subject_id .== s) .& (o_.frame .>= lo) .& (o_.frame .<= hi), :]; nrow(z) < 3 && continue
        A = d3 ? hull3(points3(z.x, z.y, z.z)).volume : hull(Float64.(z.x), Float64.(z.y))[1]; A <= EPS2 && continue
        c, e = get!(pc, (sg[s], ep), (zeros(Int, nb), [0.0]))
        for p in groupby(z, :frame)
            m = nrow(p)
            for i in 1:m, j in (i+1):m
                b = floor(Int, len3(d3, p.x[i] - p.x[j], p.y[i] - p.y[j], d3 ? p.z[i] - p.z[j] : 0.0) / ENS_BG); b < nb && (c[b+1] += 1)
            end
            e[1] += div(m * (m - 1), 2) / A
        end
    end
    for k in sort(collect(keys(pc))), b in 0:(nb-1)
        c, e = pc[k]; e[1] > 0 && cell("n10.tip_pair_correlation", k[1], k[2], "", b, ENS_BG, 0, 0.0, c[b+1] / (d3 ? e[1] * (4 / 3 * pi * ENS_BG^3 * ((b + 1)^3 - b^3)) : e[1] * pi * ENS_BG^2 * ((b + 1)^2 - b^2)), c[b+1], "1")
    end
    if "lesion" in refs && "soma" in refs
        so = Dict((ob.unit_id[i], ob.frame[i]) => (ob.x[i], ob.y[i], d3 ? ob.z[i] : 0.0) for i in 1:nrow(ob) if ob.role[i] == "reference:soma"); post = Dict{String,Int}(); at = Dict{String,Dict{Int,Vector{V3}}}(); out = Dict{String,Vector{Tuple{Float64,Float64}}}()
        for i in 1:nrow(R)
            R.reference[i] == "lesion" && R.epoch[i] == "post" && (post[R.track_id[i]] = min(get(post, R.track_id[i], typemax(Int)), R.frame0[i]))
        end
        for i in 1:nrow(o_)
            u = tu[o_.track_id[i]]; f = o_.frame[i]; (haskey(so, (u, f)) && f >= get(ev, ts[o_.track_id[i]], 10^9)) || continue
            q = so[(u, f)]; w = (o_.x[i] - q[1], o_.y[i] - q[2], d3 ? o_.z[i] - q[3] : 0.0); l = norm3(w); b = atan(w[2], w[1])
            push!(get!(get!(at, u, Dict{Int,Vector{V3}}()), f, V3[]), !d3 ? (cos(b), sin(b), 0.0) : l > 0 ? w ./ l : (0.0, 0.0, 0.0))
        end
        for u in sort(collect(keys(at)))
            q = sort([t for t in keys(tg) if tu[t] == u && haskey(post, t) && haskey(val, (t, "post", "lesion", "n6.commitment_time"))]); length(q) < 2 && continue
            fc = floor(Int, qtl(sort([post[t] + val[(t, "post", "lesion", "n6.commitment_time")] / dt for t in q]), 0.5) + 1e-9); O = Dict(f => len3(d3, mean3(b)...) for (f, b) in at[u] if length(b) >= 2); W = Tuple{Float64,Float64}[]; e = fc
            while all(haskey(O, f) for f in (e-ENS_W):(e-1))
                x = [O[f] for f in (e-ENS_W):(e-1)]; xc = x .- mean(x); v = mean(xc .^ 2); push!(W, (v, v > 1e-18 ? sum(xc[2:end] .* xc[1:(end-1)]) / sum(xc .^ 2) : 0.0)); e -= ENS_W
            end
            length(W) >= 3 && mean(first.(W[2:end])) > 1e-18 && push!(get!(out, tg[q[1]], Tuple{Float64,Float64}[]), (W[1][1] / mean(first.(W[2:end])), W[1][2] - mean(last.(W[2:end]))))
        end
        for g in sort(unique(values(tg)))
            v = get(out, g, Tuple{Float64,Float64}[])
            for (j, nm) in enumerate(("variance_ratio", "autocorrelation_change"))
                x = Float64[a[j] for a in v]; add(g, "post", "lesion", "n20.critical_fluctuation_peak." * nm, isempty(x) ? NaN : qtl(sort(x), 0.5), ens_boot(length(x), i -> qtl(sort(x[i]), 0.5)), "1", length(x), "units")
            end
        end
    end
    for ep in sort(unique(String.(S.epoch)))
        q = [t for t in sort(collect(keys(tg))) if all(haskey(val, (t, ep, r, m)) for (m, r) in ENS_FINGER)]; length(q) < 10 && continue
        X = [val[(t, ep, r, m)] for t in q, (m, r) in ENS_FINGER]; X = X .- mean(X, dims=1); sdv = sqrt.(mean(X .^ 2, dims=1)); any(sdv .<= EPS_ZERO) && continue
        Z = X ./ sdv; E = eigen(Symmetric(Z' * Z ./ length(q))); V = E.vectors[:, end:-1:end-1]; w = reverse(E.values); V = V .* [sum(V[:, j]) < 0 ? -1.0 : 1.0 for j in 1:2]'; P = Z * V
        for (i, t) in enumerate(q)
            push!(fing, (track_id=t, epoch=ep, group=tg[t], subject_id=ts[t], unit_id=tu[t], pc1=P[i, 1], pc2=P[i, 2], data_kind=kind))
        end
        for j in 1:2
            add("all groups", ep, "", "n13.kinematic_fingerprint.explained_pc$j", w[j] / sum(w), none, "1", length(q), "tracks")
        end
    end
    return (ensemble_metrics=DataFrame(rows), ensemble_maps=DataFrame(maps), fingerprints=DataFrame(fing))
end
