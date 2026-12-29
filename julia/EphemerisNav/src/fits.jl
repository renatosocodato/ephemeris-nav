# Cards that fit a model of their own to the tracks: port of python/ephemeris_nav/fits.py (same tables in, same rows out).
const FIT_LAGS = 10; const FIT_CLASSES = ("brownian", "directed", "confined", "fractional", "run_and_pause"); const FIT_HURST = [0.05 * i for i in 1:19]
const FIT_TERMS = [("constant", d -> ones(length(d))), ("inverse", d -> 1 ./ d), ("linear", d -> collect(float.(d))), ("exp20", d -> exp.(-d ./ 20)), ("exp50", d -> exp.(-d ./ 50))]
const FIT_CHOL = Dict{Tuple{Int,Float64},Matrix{Float64}}()
function fit_chains(f)
    out = UnitRange{Int}[]; a = 1
    for i in 2:(length(f)+1)
        if i > length(f) || f[i] != f[i-1] + 1
            push!(out, a:(i-1)); a = i
        end
    end
    return isempty(f) ? UnitRange{Int}[] : out
end
function fit_hmm(Y, K, iters=100)
    a = sort(reduce(vcat, Y)); vr = mean((a .- mean(a)) .^ 2); fl = 1e-3 * vr; mu = [qtl(a, (k - 0.5) / K) for k in 1:K]; v = fill(vr, K); P = fill(0.2 / max(K - 1, 1), K, K); p0 = fill(1 / K, K); ll = 0.0
    for k in 1:K
        P[k, k] = K > 1 ? 0.8 : 1.0
    end
    m = length(Y); g = [zeros(length(y), K) for y in Y]
    for it in 0:iters
        ll = 0.0; xi = zeros(K, K)
        for i in 1:m
            y = Y[i]; n = length(y); B = [exp(-(y[t] - mu[k])^2 / (2v[k])) / sqrt(2pi * v[k]) + 1e-300 for t in 1:n, k in 1:K]; al = zeros(n, K); c = zeros(n); be = ones(n, K)
            for t in 1:n
                for k in 1:K
                    al[t, k] = (t == 1 ? p0[k] : sum(al[t-1, j] * P[j, k] for j in 1:K)) * B[t, k]
                end
                c[t] = sum(@view al[t, :]); al[t, :] ./= c[t]; ll += log(c[t])
            end
            for t in (n-1):-1:1
                w = [B[t+1, k] * be[t+1, k] / c[t+1] for k in 1:K]
                for j in 1:K
                    be[t, j] = sum(w[k] * P[j, k] for k in 1:K)
                    for k in 1:K
                        xi[j, k] += al[t, j] * w[k] * P[j, k]
                    end
                end
            end
            g[i] = al .* be; g[i] = g[i] ./ sum(g[i], dims=2)
        end
        it == iters && break
        G = reduce(vcat, g); x = reduce(vcat, Y); N = vec(sum(G, dims=1)) .+ 1e-12; mu = [sum(G[:, k] .* x) for k in 1:K] ./ N; v = max.([sum(G[:, k] .* (x .- mu[k]) .^ 2) for k in 1:K] ./ N, fl)
        p0 = [mean(q[1, k] for q in g) for k in 1:K]; P = (xi .+ 1e-12) ./ sum(xi .+ 1e-12, dims=2)
    end
    return ll, mu, v, P, g
end
fit_fgn(n, H) = get!(FIT_CHOL, (n, round(H, digits=2))) do
    r = [0.5 * ((i + 1.0)^(2H) - 2 * float(i)^(2H) + abs(i - 1.0)^(2H)) for i in 0:n]; Matrix(cholesky(Symmetric([r[abs(i - j)+1] for i in 1:n, j in 1:n])).L)
end
function fit_walk(xy, quantum)      # one row per frame, one column per axis
    u = diff(xy, dims=1); n = size(u, 1); q_ = size(xy, 2); N = q_ * n; g(ss) = -0.5 * N * (log(2pi * ss / N) + 1); s0 = sum(u .^ 2); (n < 20 || s0 <= 1e-12) && return nothing
    ll = [g(s0), g(max(sum((u .- mean(u, dims=1)) .^ 2), 1e-12 * s0))]; a = xy[1:end-1, :]; b = xy[2:end, :]; a = a .- mean(a, dims=1); b = b .- mean(b, dims=1); phi = min(max(sum(a .* b) / sum(a .^ 2), 1e-6), 1 - 1e-6)
    push!(ll, g(max(sum((b .- phi .* a) .^ 2), 1e-12 * s0))); best = -Inf
    for H in FIT_HURST
        C = fit_fgn(n, H); z = LowerTriangular(C) \ u; best = max(best, g(sum(z .^ 2)) - q_ * sum(log.(diag(C))))
    end
    push!(ll, best); r2 = vec(sum(u .^ 2, dims=2)); m = s0 / N; lo = max(quantum^2 / 12, 1e-4 * m); v1 = max(0.05m, lo); v2 = 1.5m; w = 0.3; f(v) = exp.(-r2 ./ (2v)) ./ (q_ == 2 ? 2pi * v : (2pi * v)^(q_ / 2))
    for _ in 1:200
        p = w .* f(v1); q = (1 - w) .* f(v2); t = p ./ (p .+ q .+ 1e-300); st = sum(t); w = min(max(st / n, 1e-6), 1 - 1e-6); v1 = max(sum(t .* r2) / (q_ * st + 1e-12), lo); v2 = max(sum((1 .- t) .* r2) / (q_ * (n - st) + 1e-12), lo)
    end
    push!(ll, sum(log.(w .* f(v1) .+ (1 - w) .* f(v2) .+ 1e-300))); b = -2 .* ll .+ [1, 1 + q_, 2 + q_, 2, 3] .* log(N); w = exp.(-(b .- minimum(b)) ./ 2)
    return w ./ sum(w)
end
function fit_force(d, y)
    n = length(y); out = Tuple{String,Vector{Float64},Float64}[("none", Float64[], n * log(sum(y .^ 2) / n))]; X = [f(d) for (_, f) in FIT_TERMS]; q = length(X)
    for i in 1:q, j in i:q
        A = i == j ? reshape(X[i], n, 1) : hcat(X[i], X[j]); s = sqrt.(vec(sum(A .^ 2, dims=1))); all(s .> 0) || continue; Q = A ./ s'; G = Q' * Q; i != j && 1 - G[1, 2]^2 < 1e-8 && continue
        c = G \ (Q' * y); push!(out, (i == j ? FIT_TERMS[i][1] : FIT_TERMS[i][1] * " + " * FIT_TERMS[j][1], c ./ s, n * log(max(sum((y .- Q * c) .^ 2), 1e-12 * sum(y .^ 2)) / n) + (i == j ? 1 : 2) * log(n)))
    end
    b = [o[3] for o in out]; w = exp.(-(b .- minimum(b)) ./ 2); w = w ./ sum(w)
    return [(o[1], o[2], v) for (o, v) in zip(out, w)]
end
function fit_wald(t)
    bl = -Inf; best = (NaN, NaN, NaN)
    for k in 0:49
        s = 0.02 * k * minimum(t); x = t .- s; m = mean(x); i = mean(1 ./ x .- 1 / m); i <= 1e-12 && continue
        lam = 1 / i; ll = 0.5sum(log.(lam ./ (2pi .* x .^ 3))) - lam * sum((x .- m) .^ 2 ./ x) / (2m^2); ll > bl + 1e-9 && (bl = ll; best = (sqrt(lam) / m, sqrt(lam), s))
    end
    return best
end
function fit_mixture(Z, K, iters=200)
    n, p = size(Z); o = sortperm(Z[:, 1]); mu = Z[[o[floor(Int, (k - 0.5) * n / K)+1] for k in 1:K], :]; pv = vec(mean((Z .- mean(Z, dims=1)) .^ 2, dims=1)); V = repeat(pv', K, 1); fl = 0.05 .* pv; w = fill(1 / K, K); ll = 0.0; R = zeros(n, K)
    for it in 0:iters
        L = [log(w[k]) - 0.5sum(log(2pi * V[k, j]) + (Z[i, j] - mu[k, j])^2 / V[k, j] for j in 1:p) for i in 1:n, k in 1:K]; mx = maximum(L, dims=2); E = exp.(L .- mx); s = sum(E, dims=2); R = E ./ s; ll = sum(mx .+ log.(s)); it == iters && break
        N = vec(sum(R, dims=1)) .+ 1e-9; w = N ./ sum(N); mu = (R' * Z) ./ N; V = [max(sum(R[i, k] * (Z[i, j] - mu[k, j])^2 for i in 1:n) / N[k], fl[j]) for k in 1:K, j in 1:p]
    end
    return ll, w, mu, R
end
fit_root(S) = (e = eigen(Symmetric(Matrix(S))); (e.vectors .* sqrt.(max.(e.values, 0))') * e.vectors')
function fit_kalman(x, y, sig, dt)      # one axis alone goes in twice: the likelihood doubles and its maximum stays
    n = length(x); r = sig^2; ref = max((sum(diff(x) .^ 2) + sum(diff(y) .^ 2)) / (2 * (n - 1)), r) / dt^3; bl = -Inf; H = zeros(n, 14)
    for g in 0:24
        q = ref * 10^(-4 + 0.25g); X = [x[1], 0.0]; Y = [y[1], 0.0]; a = r; b = 0.0; d = 10ref * dt; ll = 0.0; h = zeros(n, 14); h[1, :] = [X; Y; a; b; d; X; Y; a; b; d]
        for i in 2:n
            Xp = [X[1] + dt * X[2], X[2]]; Yp = [Y[1] + dt * Y[2], Y[2]]; ap = a + 2dt * b + dt^2 * d + q * dt^3 / 3; bp = b + dt * d + q * dt^2 / 2; dp = d + q * dt; S = ap + r; k1 = ap / S; k2 = bp / S; ex = x[i] - Xp[1]; ey = y[i] - Yp[1]
            X = Xp .+ [k1, k2] .* ex; Y = Yp .+ [k1, k2] .* ey; a = ap - k1 * ap; b = bp - k1 * bp; d = dp - k2 * bp; ll += -log(S) - 0.5 * (ex^2 + ey^2) / S; h[i, :] = [X; Y; a; b; d; Xp; Yp; ap; bp; dp]
        end
        ll > bl + 1e-9 && (bl = ll; H = h)
    end
    out = zeros(n, 5); s = H[n, 1:7]; out[n, :] = s[[1, 3, 2, 4, 5]]
    for i in (n-1):-1:1
        f = H[i, 1:7]; p = H[i+1, 8:14]; CF = [f[5]+dt*f[6] f[6]; f[6]+dt*f[7] f[7]]; de = p[5] * p[7] - p[6]^2; J = CF * ([p[7] -p[6]; -p[6] p[5]] ./ de)
        X = f[1:2] .+ J * (s[1:2] .- p[1:2]); Y = f[3:4] .+ J * (s[3:4] .- p[3:4]); C = [f[5] f[6]; f[6] f[7]] .+ J * ([s[5]-p[5] s[6]-p[6]; s[6]-p[6] s[7]-p[7]]) * J'; s = [X; Y; C[1, 1]; C[1, 2]; C[2, 2]]; out[i, :] = s[[1, 3, 2, 4, 5]]
    end
    return out
end
function fits(ds, res)
    A = ds.acq; d3 = in_space(A); S, R, M, Qm = res.steps, res.steps_reference, res.track_metrics_long, res.metrology; nrow(S) == 0 && return (fit_groups=DataFrame(), fit_curves=DataFrame(), fit_tracks=DataFrame(), fit_steps=DataFrame())
    dt = Float64(A["frame_interval"]); L = A["length_unit"]; Tm = A["time_unit"]; kind = get(A, "data_kind", "empirical"); none = (NaN, NaN); le = get(A, "localization_error", nothing)
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]; sv = [string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects)]; sg = Dict(String(ds.subjects.subject_id[i]) => sv[i] for i in 1:nrow(ds.subjects))
    ts = Dict{String,String}(); tu = Dict{String,String}(); tg = Dict{String,String}()
    for r in eachrow(ds.tracks)
        r.role == "tip" && haskey(sg, r.subject_id) && (ts[r.track_id] = r.subject_id; tu[r.track_id] = r.unit_id; tg[r.track_id] = sg[r.subject_id])
    end
    all_ = sort(collect(keys(tg))); qz = Qm.value[findfirst(==("n0.quantization_step"), Qm.quantity)]; isnan(qz) && (qz = 0.0); qs(q) = (v = Qm.value[(Qm.quantity .== q) .& (Qm.reference .== "soma")]; isempty(v) ? NaN : v[1])
    sj = qs("n0.reference_jitter.rms_step"); told = sj > 0 && 1 - qs("n0.reference_jitter.share_of_steps_moved") <= qs("n0.reference_jitter.unmoved_by_chance") + HELD_MARGIN
    lat = recording_lattices(Qm); lp = [v for v in values(lat) if v > 0]; qr = length(unique(lp)) > 1 ? sqrt(mean(lp .^ 2)) : qz
    sig = le !== nothing ? Float64(le) : max(told ? (d3 ? qs("n0.reference_jitter.rms_step_plane") : sj) / 2 : 0.0, qr / sqrt(12), 1e-6); sgz = sig
    if d3                                           # along z: declared, else the steps of the soma, at least the lattice of the planes
        ez = get(A, "localization_error_z", nothing); qk = Qm.value[findfirst(==("n0.quantization_step.z"), Qm.quantity)]; jz = qs("n0.reference_jitter.rms_step_z")
        s_ = max(told && !isnan(jz) ? jz / sqrt(2) : 0.0, isnan(qk) ? 0.0 : qk / sqrt(12)); sgz = ez !== nothing ? Float64(ez) : s_ > 1e-6 ? s_ : sig
    end
    val = Dict((String(M.track_id[i]), String(M.epoch[i]), String(M.reference[i]), String(M.metric[i])) => Float64(M.value[i]) for i in 1:nrow(M) if !isnan(M.value[i])); G = NamedTuple[]; C = NamedTuple[]; K_ = NamedTuple[]; P_ = NamedTuple[]
    grp(g, ep, ref, m, v, ci, unit, n, of, cause) = push!(G, (group=g, epoch=ep, reference=ref, metric=m, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), n_of=of, data_kind=kind, causal_use="conditional on " * cause))
    trk(t, ep, ref, m, v, unit, cause) = push!(K_, (track_id=t, epoch=ep, reference=ref, metric=m, value=Float64(v), unit=unit, group=tg[t], subject_id=ts[t], unit_id=tu[t], data_kind=kind, causal_use="conditional on " * cause))
    crv(m, g, ep, co, lag, v, ci, unit, n, cause) = push!(C, (metric=m, group=g, epoch=ep, coordinate=co, lag=Int(lag), lag_time=lag * dt, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), data_kind=kind, causal_use="conditional on " * cause))
    st_(t, ep, f, q, x, y, vx, vy, sd, z=NaN, vz=NaN, sz=NaN) = (h = (track_id=t, epoch=ep, frame=Int(f), quantity=q, x=Float64(x), y=Float64(y), vx=Float64(vx), vy=Float64(vy), sd=Float64(sd)); push!(P_, d3 ? (; h..., z=Float64(z), vz=Float64(vz), sd_z=Float64(sz), data_kind=kind) : (; h..., data_kind=kind)))
    S = S[[haskey(tg, t) for t in S.track_id], :]; S.group = [tg[t] for t in S.track_id]; O = sort(ds.obs[[haskey(tg, t) for t in ds.obs.track_id], :], [:track_id, :frame]); pos = Dict(String(q.track_id[1]) => q for q in groupby(O, :track_id))
    for z0 in groupby(S, [:group, :epoch]; sort=true)
        z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); ep = String(z.epoch[1]); zt = Dict(String(q.track_id[1]) => q for q in groupby(z, :track_id)); tids = sort(collect(keys(zt))); Y = Vector{Float64}[]; key = Tuple{String,Vector{Int}}[]
        for t in tids, i in fit_chains(zt[t].frame0)
            length(i) >= 2 && (push!(Y, Float64.(zt[t].planar_speed[i])); push!(key, (t, Int.(zt[t].frame0[i]))))
        end
        a = isempty(Y) ? Float64[] : reduce(vcat, Y); n = length(a); hc = "a Gaussian hidden Markov model of the square root of speed"; nm = ("slow", "fast")
        if n >= 200 && sqrt(mean((a .- mean(a)) .^ 2)) > EPS_ZERO
            F = [fit_hmm([sqrt.(y) for y in Y], k) for k in 1:3]; b = [-2F[k][1] + (k * k + 2k - 1) * log(n) for k in 1:3]; grp(g, ep, "", "n4.speed_state_hmm.states", argmin(b), none, "count", n, "steps", hc); _, mu, _, Pm, gam = F[2]; o = sortperm(mu); gg = reduce(vcat, gam)[:, o]; Pm = Pm[o, o]
            for k in 1:2
                grp(g, ep, "", "n4.speed_state_hmm.mean_speed_" * nm[k], sum(gg[:, k] .* a) / sum(gg[:, k]), none, L * "/" * Tm, n, "steps", hc); grp(g, ep, "", "n4.speed_state_hmm.occupancy_" * nm[k], mean(gg[:, k]), none, "1", n, "steps", hc)
                grp(g, ep, "", "n4.speed_state_hmm.dwell_" * nm[k], dt / max(1 - Pm[k, k], 1e-9), none, Tm, n, "steps", hc)
            end
            for ((t, f), q) in zip(key, gam), i in eachindex(f)
                st_(t, ep, f[i], "probability_fast", q[i, o[2]], NaN, NaN, NaN, NaN)
            end
        end
        nl = FIT_LAGS + 2; num = zeros(length(tids), nl); cnt = zeros(length(tids), nl)
        for (i, t) in enumerate(tids)
            q = zt[t]; at = Dict(q.frame0[j] => j for j in 1:nrow(q))
            for k in 0:(nl-1), j in 1:nrow(q)
                haskey(at, q.frame0[j] + k) || continue
                l = at[q.frame0[j]+k]; num[i, k+1] += (q.dx[l] * q.dx[j] + q.dy[l] * q.dy[j] + (d3 ? q.dz[l] * q.dz[j] : 0.0)) / dt^2; cnt[i, k+1] += 1
            end
        end
        function kernel(ix)
            s = vec(sum(num[ix, :], dims=1)); c = vec(sum(cnt[ix, :], dims=1)); (any(c .== 0) || s[1] <= 0) && return fill(NaN, nl - 1); a_ = s ./ c
            if le !== nothing
                e = (2 * Float64(le)^2 + (d3 ? sgz^2 : 0.0)) / dt^2; a_[1] -= 2e; a_[2] += e
            end
            om = Float64[]
            for k in 0:(nl-2)
                push!(om, (a_[k+2] - sum(Float64[om[j+1] * a_[k-j+1] for j in 0:(k-1)])) / a_[1])
            end
            om[1] -= 1; return -om ./ dt^2
        end
        kv = kernel(1:length(tids))
        if all(isfinite, kv) && length(tids) >= 5
            I_ = boot_indices(length(tids), 11); B = [kernel(I_[k, :]) for k in 1:size(I_, 1)]
            for k in 0:FIT_LAGS
                b = sort([x[k+1] for x in B if isfinite(x[k+1])]); crv("n7.memory_kernel", g, ep, "", k, kv[k+1], (qtl(b, 0.05), qtl(b, 0.95)), "1/$Tm^2", length(tids), "a linear memory of the velocity (discrete-time generalised Langevin equation)")
            end
        end
        ws = Int[]
        for t in tids
            e = first(e for e in epochs_for(ds, ts[t]) if e[1] == ep); p = pos[t]; p = p[(p.frame .>= e[2]) .& (p.frame .<= e[3]), :]; ch = fit_chains(p.frame); i = ch[argmax(length.(ch))]; x = Float64.(p.x[i]); y = Float64.(p.y[i]); zv = d3 ? Float64.(p.z[i]) : Float64[]; w = fit_walk(d3 ? hcat(x, y, zv) : hcat(x, y), get(lat, ts[t], 0.0) > 0 ? lat[ts[t]] : qz)
            if w !== nothing
                push!(ws, argmax(w)); foreach(k -> trk(t, ep, "", "n5.motion_model_class.weight_" * FIT_CLASSES[k], w[k], "1", "the five candidate walks"), 1:5)
            end
            if length(i) >= 5
                s = fit_kalman(x, y, sig, dt); sz = d3 ? fit_kalman(zv, zv, sgz, dt) : fill(NaN, length(i), 5)
                foreach(k -> st_(t, ep, p.frame[i[k]], "smoothed_state", s[k, 1], s[k, 2], s[k, 3], s[k, 4], sqrt(max(s[k, 5], 0)), sz[k, 1], sz[k, 3], sqrt(max(sz[k, 5], 0))), 1:length(i))
            end
        end
        for k in 1:5
            sh = Float64.(ws .== k); grp(g, ep, "", "n5.motion_model_class.share_" * FIT_CLASSES[k], isempty(sh) ? NaN : mean(sh), boot_ci(sort(sh)), "1", length(sh), "tracks", "the five candidate walks")
        end
    end
    if nrow(R) > 0
        R = R[[haskey(tg, t) for t in R.track_id], :]; R.group = [tg[t] for t in R.track_id]
        for z0 in groupby(R, [:group, :epoch, :reference]; sort=true)
            z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); ep = String(z.epoch[1]); ref = String(z.reference[1]); at = Dict((z.track_id[i], z.frame0[i]) => z.range0[i] for i in 1:nrow(z)); d = Float64[]; y = Float64[]
            for i in 1:nrow(z)
                v = get(at, (z.track_id[i], z.frame0[i] - 1), NaN); v > EPS_ZERO && (push!(d, v); push!(y, z.range_rate[i]))
            end
            if length(d) >= 100 && std(y) > EPS_ZERO
                for (nm, co, w) in fit_force(d, y)
                    grp(g, ep, ref, "n7.force_law.weight: " * nm, w, none, "1", length(d), "steps", "the library of terms")
                    for (a, b) in zip(split(nm, " + "), co)
                        grp(g, ep, ref, "n7.force_law.coefficient: $a in $nm", b, none, a == "inverse" ? "$L^2/$Tm" : (a == "linear" ? "1/$Tm" : "$L/$Tm"), length(d), "steps", "the library of terms")
                    end
                end
            end
            if ref == "lesion" && ep == "post"
                x = [val[(t, ep, ref, "n6.commitment_time")] for t in sort(unique(String.(z.track_id))) if haskey(val, (t, ep, ref, "n6.commitment_time"))]; x = x[x .> 0]
                if length(x) >= 10 && sqrt(mean((x .- mean(x)) .^ 2)) > EPS_ZERO
                    e = fit_wald(x); I_ = boot_indices(length(x), 12); B = [fit_wald(x[I_[k, :]]) for k in 1:200]
                    for (k, (m, u)) in enumerate((("n11.decision_drift_rate", "1/" * Tm), ("n11.decision_bound", "1"), ("n11.non_decision_time", Tm)))
                        b = sort([v[k] for v in B if isfinite(v[k])]); grp(g, ep, ref, m, e[k], isempty(b) ? none : (qtl(b, 0.05), qtl(b, 0.95)), u, length(x), "tracks", "a drift-diffusion to one bound with unit noise per square root of time")
                    end
                end
            end
        end
    end
    lp = Dict((String(r.subject_id), r.frame) => (r.x, r.y, d3 ? r.z : 0.0) for r in eachrow(ds.obs) if r.role == "reference:lesion"); cs = "the pre-event segment continued as a tethered walk"
    for t in all_
        e = epochs_for(ds, ts[t]); (length(e) < 2 || !haskey(pos, t)) && continue; f1 = e[2][2]; p = pos[t]; a = p[p.frame .< f1, :]; b = p[(p.frame .>= f1) .& [haskey(lp, (ts[t], f)) for f in p.frame], :]; (nrow(a) < 20 || nrow(b) < 10) && continue
        ax = d3 ? (:x, :y, :z) : (:x, :y); c = [mean(a[!, v]) for v in ax]; Zc = [a[!, v] .- m for (v, m) in zip(ax, c)]; i = [k for k in 1:(nrow(a)-1) if a.frame[k+1] == a.frame[k] + 1]
        phi = min(max(sum(reduce((a, b) -> a .+ b, [v[i] .* v[i.+1] for v in Zc])) / max(sum(reduce((a, b) -> a .+ b, [v[i] .^ 2 for v in Zc])), 1e-300), 0.0), 1 - 1e-6)
        s2 = sum(sum(v .^ 2) for v in Zc) / (length(ax) * nrow(a)); h = b.frame .- a.frame[end]; ap = Float64[]; far(v) = len3(d3, v[1], v[2], d3 ? v[3] : 0.0)
        for k in 1:nrow(b)
            q = lp[(ts[t], b.frame[k])]; push!(ap, far([c[m] + phi^h[k] * Zc[m][end] - q[m] for m in eachindex(ax)]) - far([b[k, v] - q[m] for (m, v) in enumerate(ax)]))
        end
        trk(t, "post", "lesion", "n12.counterfactual_effect.approach", mean(ap), L, cs); trk(t, "post", "lesion", "n12.counterfactual_effect.final_approach", ap[end], L, cs)
        trk(t, "post", "lesion", "n12.counterfactual_effect.final_in_sd", s2 > EPS2 ? ap[end] / sqrt(max(s2 * (1 - phi^(2h[end])), 1e-300)) : NaN, "1", cs)
    end
    for (g, m) in sort(unique([(k.group, k.metric) for k in K_ if startswith(k.metric, "n12.")]))
        z = [k for k in K_ if k.group == g && k.metric == m]; v = sort(Float64[k.value for k in z if !isnan(k.value)]); grp(g, "post", "lesion", m, isempty(v) ? NaN : mean(v), boot_ci(v), z[1].unit, length(v), "tracks", cs)
    end
    gs = [g for g in unique(sv) if g in values(tg)]; mc = "a mixture of Gaussians on the two components of the fingerprint"
    for ep in sort(unique(String.(S.epoch)))
        q = [t for t in all_ if all(haskey(val, (t, ep, r, m)) for (m, r) in ENS_FINGER)]; n = length(q); n < 20 && continue
        X = [val[(t, ep, r, m)] for t in q, (m, r) in ENS_FINGER]; X = X .- mean(X, dims=1); sdv = sqrt.(mean(X .^ 2, dims=1)); any(sdv .<= EPS_ZERO) && continue; Z = X ./ sdv; V = eigen(Symmetric(Z' * Z ./ n)).vectors[:, end:-1:end-1]; V = V .* [sum(V[:, j]) < 0 ? -1.0 : 1.0 for j in 1:2]'; Y = Z * V
        F = [fit_mixture(Y, k) for k in 1:3]; b = [-2F[k][1] + (5k - 1) * log(n) for k in 1:3]; best = argmin(b); bw = exp.(-(b .- minimum(b)) ./ 2); grp("all groups", ep, "", "n13.behavioural_mixture.types", best, none, "count", n, "tracks", mc)
        foreach(k -> grp("all groups", ep, "", "n13.behavioural_mixture.weight_of_$k", bw[k] / sum(bw), none, "1", n, "tracks", mc), 1:3); r = F[best][4][:, sortperm(F[best][3][:, 1])]; foreach(i -> trk(q[i], ep, "", "n13.behavioural_mixture.type", argmax(r[i, :]), "type", mc), 1:n)
        for g in gs, j in 1:best
            k = [tg[t] == g for t in q]; grp(g, ep, "", "n13.behavioural_mixture.share_type_$j", any(k) ? mean(r[k, j]) : NaN, none, "1", sum(k), "tracks", mc)
        end
        for (ia, ib) in contrast_pairs(gs, get(A, "contrasts", nothing))
            a = Z[[tg[t] == gs[ia] for t in q], :]; bb = Z[[tg[t] == gs[ib] for t in q], :]; min(size(a, 1), size(bb, 1)) < 10 && continue; d = vec(mean(bb, dims=1) .- mean(a, dims=1)); cv(m) = (m = m .- mean(m, dims=1); m' * m ./ size(m, 1)); Sa = cv(a); Sb = cv(bb); ra = fit_root(Sa)
            sp = diag(Sa) .+ diag(Sb) .- 2diag(fit_root(ra * Sb * ra)); tot = sum(d .^ 2) + sum(sp)
            for (i, (m, rf)) in enumerate(ENS_FINGER), (pt, v) in (("mean", d[i]), ("share", tot > 1e-12 ? (d[i]^2 + sp[i]) / tot : NaN))
                crv("n13.condition_transport_map." * pt, "$(gs[ib]) minus $(gs[ia])", ep, rf == "" ? m : m * "@" * rf, 0, v, none, "1", size(a, 1) + size(bb, 1), "Gaussian clouds of standardised metrics")
            end
        end
    end
    return (fit_groups=DataFrame(G), fit_curves=DataFrame(C), fit_tracks=DataFrame(K_), fit_steps=DataFrame(P_))
end
