# Cards of control, search and coverage: port of python/ephemeris_nav/systems.py (same tables in, same rows out).
const SYS_LATTICE = 80; const SYS_NBOOT = 200; const SYS_LTI = "a linear time-invariant response to a step of the stimulus at the event"; const SYS_LOOP = "a proportional feedback on the range with one delay"
const SYS_SEARCH = "an intermittent search that detects only while paused, each pause at a new place"
function sys_basis(n)
    out = Tuple{Int,Float64,Float64,Matrix{Float64},Matrix{Float64}}[]; t = (0:(n-1)) .+ 0.5
    for d in 0:10, a in (0.5, 1.0, 2.0, 4.0, 8.0), r in (2, 4, 8, 16)
        u = max.(t .- d, 0.0); A = hcat(1 .- exp.(-u ./ a), exp.(-u ./ (a * r)) .- exp.(-u ./ a)); push!(out, (d, a, a * r, A, inv(A' * A) * A'))
    end
    return out
end
function sys_lti(y, B, dt)
    yy = sum(abs2, y); br = Inf; bi = 0; bc = [0.0, 0.0]
    for (i, (_, _, _, A, P)) in enumerate(B)
        c = P * y; r = sum(abs2, y .- A * c); (bi == 0 || r < br - 1e-9 * yy) && (br = r; bi = i; bc = c)
    end
    d, a, b, A, _ = B[bi]; g, k = bc; f = [10^(-4 + 0.01i) for i in 0:400]; H = [abs(g / (1 + s * a) + k * (s * b / (1 + s * b) - s * a / (1 + s * a))) for s in 2im * pi .* f]; top = maximum(H); i = something(findlast(>=(top / sqrt(2)), H), 1) - 1; bw = NaN
    if i < 400 && top > 0
        h = (H[i+1] - top / sqrt(2)) / (H[i+1] - H[i+2]); bw = f[i+1] <= 0.5 ? 10^(-4 + 0.01 * (i + h)) / dt : NaN
    end
    v = A * bc; pk = v[argmax(abs.(v))]
    return [g, abs(g), bw, d * dt, abs(pk) > EPS_ZERO ? g / pk : NaN, b * dt]
end
function sys_loop(D, Y)
    br = NaN; best = (NaN, NaN); my = mean(Y)
    for l in 1:size(D, 2)
        a = D[:, l] .- mean(@view D[:, l]); s = sum(abs2, a); s <= EPS2 && continue
        k = -sum(a .* Y) / s; r = sum(abs2, Y .- my .+ k .* a); (isnan(br) || r < br - 1e-9 * abs(br)) && (br = r; best = (k, Float64(l)))
    end
    return best
end
function sys_holes(x, y, z=nothing)
    d3 = z !== nothing; P = sort(unique(points3(x, y, d3 ? z : zeros(length(x))))); n = length(P); none = Tuple{Float64,Float64}[]; n < 3 && return NaN, NaN, none
    d = [len3(d3, (p .- P[1])...) for p in P]; on = falses(n); on[1] = true; d[1] = Inf; far = 0.0
    for _ in 1:(n-1)
        j = argmin(d); far = max(far, d[j]); on[j] = true; d = [on[i] ? Inf : min(d[i], len3(d3, (P[i] .- P[j])...)) for i in 1:n]
    end
    d3 && return far / 2, NaN, none                 # in space: the balls become one piece; their holes are not followed
    px = first.(P); py = [p[2] for p in P]; lx, ly = minimum(px), minimum(py); ex, ey = maximum(px) - lx, maximum(py) - ly; h = max(ex, ey) / SYS_LATTICE; nx = ceil(Int, ex / h - 1e-9) + 1; ny = ceil(Int, ey / h - 1e-9) + 1; N = nx * ny
    D = [sqrt(minimum((lx + h * ((i - 1) ÷ ny) - p[1])^2 + (ly + h * ((i - 1) % ny) - p[2])^2 for p in P)) for i in 1:N]; o = sortperm(-D); par = zeros(Int, N + 1); par[N+1] = N + 1; top = [D; Inf]; H = Tuple{Float64,Float64}[]
    function root(i)
        while par[i] != i
            par[i] = par[par[i]]; i = par[i]
        end
        return i
    end
    for i in o
        par[i] = i; a = (i - 1) ÷ ny; b = (i - 1) % ny; nb = [(a + u) * ny + b + v + 1 for u in -1:1 for v in -1:1 if (u != 0 || v != 0) && 0 <= a + u < nx && 0 <= b + v < ny]; (a == 0 || a == nx - 1 || b == 0 || b == ny - 1) && push!(nb, N + 1)
        for j in nb
            par[j] == 0 && continue
            p, q = root(i), root(j); p == q && continue
            top[p] > top[q] && ((p, q) = (q, p)); top[p] - D[i] > 2h && push!(H, (D[i], top[p])); par[p] = q
        end
    end
    return far / 2, h, sort(H, by=v -> (-round(v[2] - v[1], digits=6), round(v[1], digits=6)))
end
function systems(ds, res)
    A = ds.acq; d3 = in_space(A); S, R = res.steps, res.steps_reference; nrow(S) == 0 && return (system_groups=DataFrame(), system_curves=DataFrame(), system_units=DataFrame(), system_holes=DataFrame())
    dt = Float64(A["frame_interval"]); L = A["length_unit"]; Tm = A["time_unit"]; kind = get(A, "data_kind", "empirical"); none = (NaN, NaN); gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]; sg = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    ts = Dict{String,String}(); tu = Dict{String,String}(); tg = Dict{String,String}()
    for r in eachrow(ds.tracks)
        r.role == "tip" && haskey(sg, r.subject_id) && (ts[r.track_id] = r.subject_id; tu[r.track_id] = r.unit_id; tg[r.track_id] = sg[r.subject_id])
    end
    G = NamedTuple[]; C = NamedTuple[]; U = NamedTuple[]; Hs = NamedTuple[]
    grp(g, ep, ref, m, v, ci, unit, n, of, cause) = (isnan(v) && (ci = none); push!(G, (group=g, epoch=ep, reference=ref, metric=m, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), n_of=of, data_kind=kind, causal_use="conditional on " * cause)))
    crv(m, g, ep, lag, x, v, ci, xu, u, n, cause) = push!(C, (metric=m, group=g, epoch=ep, lag=Int(lag), x=Float64(x), value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), x_unit=xu, unit=u, n=Int(n), data_kind=kind, causal_use="conditional on " * cause))
    civ(b) = (b = sort(filter(isfinite, b)); isempty(b) ? none : (qtl(b, 0.05), qtl(b, 0.95)))
    S = S[[haskey(tg, t) for t in S.track_id], :]; S.group = [tg[t] for t in S.track_id]
    for z0 in groupby(S, [:group, :epoch]; sort=true)
        z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); ep = String(z.epoch[1]); p = z.planar_speed .== 0; n = length(p); e = count(i -> z.track_id[i+1] == z.track_id[i] && z.frame0[i+1] == z.frame0[i] + 1 && !p[i] && p[i+1], 1:(n-1)); sh = mean(p); ru = e > 0 ? sum(.!p) * dt / e : NaN; k = "n18.optimal_pause_fraction"
        grp(g, ep, "", k * ".observed", sh, none, "1", n, "steps", SYS_SEARCH); grp(g, ep, "", k * ".mean_run", ru, none, Tm, n, "steps", SYS_SEARCH); grp(g, ep, "", k * ".detection_rate_if_best", e > 0 && sh > 0 ? ((1 - sh) / sh)^2 / ru : NaN, none, "1/" * Tm, n, "steps", SYS_SEARCH)
        e > 0 && foreach(i -> (x = 10^(-1.5 + 0.25i) / dt; crv(k, g, ep, i, x, 1 / (1 + sqrt(x * ru)), none, "1/" * Tm, "1", n, SYS_SEARCH)), 0:12)
    end
    if nrow(R) > 0
        R = R[[haskey(tg, R.track_id[i]) && R.reference[i] == "lesion" && R.epoch[i] == "post" for i in 1:nrow(R)], :]; R.group = String[tg[t] for t in R.track_id]; O = ds.obs; les = Dict{String,V3}(); Bc = Dict{Int,Any}()
        for r in eachrow(sort(O[O.role .== "reference:lesion", :], :frame))
            haskey(les, r.subject_id) || (les[r.subject_id] = (r.x, r.y, d3 ? r.z : 0.0))
        end
        pos = Dict(String(q.track_id[1]) => sort(DataFrame(q), :frame) for q in groupby(O[[haskey(tg, t) for t in O.track_id], :], :track_id))
        for z0 in groupby(R, :group; sort=true)
            z = sort(DataFrame(z0), [:track_id, :frame0]); g = String(z.group[1]); W = Tuple{Dict{Int,Float64},Float64}[]; XL = Matrix{Float64}[]; YL = Vector{Float64}[]
            for t in sort(unique(String.(z.track_id)))
                q = z[z.track_id .== t, :]; s = ts[t]; ev = epochs_for(ds, s); at = Dict(q.frame0[i] => q.range0[i] for i in 1:nrow(q)); k = [i for i in 1:nrow(q) if all(haskey(at, q.frame0[i] - l) for l in 1:5)]
                isempty(k) || (push!(XL, [at[q.frame0[i]-l] for i in k, l in 1:5]); push!(YL, Float64.(q.range_rate[k])))
                (length(ev) < 2 || !haskey(les, s)) && continue
                f0 = ev[2][2]; p = pos[t]; p = p[p.frame .< f0, :]; h = len3.(d3, p.x .- les[s][1], p.y .- les[s][2], d3 ? p.z .- les[s][3] : 0.0); k = [i for i in 1:(nrow(p)-1) if p.frame[i+1] == p.frame[i] + 1]; length(k) >= 10 && push!(W, (Dict(q.frame0[i] - f0 => -q.range_rate[i] for i in 1:nrow(q)), -mean(h[k.+1] .- h[k]) / dt))
            end
            n = 0
            while !isempty(W) && 2count(w -> haskey(w[1], n), W) >= length(W)
                n += 1
            end
            if length(W) >= 5 && n >= 20
                m_ = length(W); M = [get(w[1], i, NaN) - w[2] for w in W, i in 0:(n-1)]; ok = .!isnan.(M); M0 = ifelse.(ok, M, 0.0); mv(ix) = [sum(M0[i, j] for i in ix) / max(count(ok[i, j] for i in ix), 1) for j in 1:n]; B = get!(() -> sys_basis(n), Bc, n); y = mv(1:m_); I_ = boot_indices(m_, 13); yb = [mv(I_[k, :]) for k in 1:SYS_NBOOT]; e = sys_lti(y, B, dt); b = [sys_lti(v, B, dt) for v in yb]
                for (j, (nm, u)) in enumerate((("n19.control_gain.signed", "$L/$Tm"), ("n19.control_gain", "$L/$Tm"), ("n19.bandwidth", "1/$Tm"), ("n19.response_delay", Tm), ("n19.integral_feedback_signature.steady_share", "1"), ("n19.integral_feedback_signature.adaptation_time", Tm)))
                    grp(g, "post", "lesion", nm, e[j], civ([v[j] for v in b]), u, m_, "tracks", SYS_LTI)
                end
                a = [2pi * i * j / n for i in 1:(n÷2), j in 0:(n-1)]; ca = cos.(a); sa = sin.(a); Hf(v) = (w = diff([0.0; v]); (hypot.(ca * w, sa * w), atan.(-(sa * w), ca * w))); h, ph = Hf(y); hb = [Hf(v)[1] for v in yb]
                for i in 1:(n÷2)
                    crv("n19.transfer_function.magnitude", g, "post", i, i / (n * dt), h[i], civ([v[i] for v in hb]), "1/$Tm", "$L/$Tm", m_, SYS_LTI); crv("n19.transfer_function.phase", g, "post", i, i / (n * dt), h[i] > EPS_ZERO ? ph[i] : NaN, none, "1/$Tm", "rad", m_, SYS_LTI)
                end
            end
            if length(XL) >= 5 && sum(length, YL) >= 100
                marg(e) = (k = e[1]; d = (e[2] + 0.5) * dt; [k, d, k > 0 ? pi / 2 - k * d : NaN, k > 0 ? pi / (2k * d) : NaN]); e = marg(sys_loop(reduce(vcat, XL), reduce(vcat, YL))); I_ = boot_indices(length(XL), 14); b = [marg(sys_loop(reduce(vcat, XL[I_[k, :]]), reduce(vcat, YL[I_[k, :]]))) for k in 1:SYS_NBOOT]
                for (j, (nm, u)) in enumerate((("loop_rate", "1/$Tm"), ("loop_delay", Tm), ("phase", "rad"), ("gain", "1")))
                    grp(g, "post", "lesion", "n19.stability_margin." * nm, e[j], civ([v[j] for v in b]), u, length(XL), "tracks", SYS_LOOP)
                end
            end
        end
    end
    O = ds.obs[[haskey(tg, t) for t in ds.obs.track_id], :]; O.u = [tu[t] for t in O.track_id]
    for z in groupby(O, [:subject_id, :u]; sort=true), (ep, a, b) in epochs_for(ds, z.subject_id[1])
        s = String(z.subject_id[1]); u = String(z.u[1]); q = z[(z.frame .>= a) .& (z.frame .<= b), :]; nrow(q) == 0 && continue; r, h, H = d3 ? sys_holes(q.x, q.y, q.z) : sys_holes(q.x, q.y); isnan(r) && continue
        for (nm, v, un) in (("connecting_radius", r, L), ("holes", length(H), "count"), ("largest_hole_radius", isempty(H) ? 0.0 : maximum(last, H), L), ("largest_persistence", isempty(H) ? 0.0 : H[1][2] - H[1][1], L), ("total_persistence", sum(Float64[x[2] - x[1] for x in H]), L), ("resolution", 2h, L))
            d3 && nm != "connecting_radius" && continue
            push!(U, (subject_id=s, unit_id=u, group=sg[s], epoch=ep, metric="n21.coverage_persistent_homology." * nm, value=Float64(v), unit=un, n=nrow(q), data_kind=kind, causal_use=d3 ? "descriptive; balls of one radius around every mark" : "descriptive; discs of one radius around every mark"))
        end
        foreach(((i, x),) -> push!(Hs, (subject_id=s, unit_id=u, group=sg[s], epoch=ep, rank=i, appears=x[1], filled=x[2], unit=L, data_kind=kind)), enumerate(H))
    end
    return (system_groups=DataFrame(G), system_curves=DataFrame(C), system_units=DataFrame(U), system_holes=DataFrame(Hs))
end
