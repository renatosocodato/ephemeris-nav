# Rung 5, protrusions of one cell sharing a polymer pool: port of python/ephemeris_nav/pool.py (same tables in, same rows out; conformance).
function pool_per_cell(SR, tunit)
    z = SR[(SR.reference .== "soma") .& [haskey(tunit, String(t)) for t in SR.track_id], :]
    z.unit_id = [tunit[String(t)] for t in z.track_id]
    rows = NamedTuple[]
    for g in groupby(sort(z, [:unit_id, :epoch]), [:unit_id, :epoch]; sort=true)
        tids = sort(unique(String.(g.track_id))); n = length(tids); n < 2 && continue
        mn = Dict(t => minimum(g.range0[g.track_id .== t]) for t in tids)
        ext = [g.range0[i] - mn[String(g.track_id[i])] for i in 1:nrow(g)]
        fr = sort(unique(g.frame0)); fi = Dict(f => k for (k, f) in enumerate(fr)); ti = Dict(t => k for (k, t) in enumerate(tids))
        E = fill(NaN, length(fr), n); R = fill(NaN, length(fr), n); Cl = fill(NaN, length(fr), n); seen = Set{Tuple{Int,Int}}()
        for i in 1:nrow(g)
            k, j = fi[g.frame0[i]], ti[String(g.track_id[i])]; (k, j) in seen && continue; push!(seen, (k, j))
            E[k, j] = ext[i]; R[k, j] = g.range_rate[i]; Cl[k, j] = g.range_rate[i] > EPS_ZERO ? 1.0 : 0.0
        end
        full = [all(!isnan, E[k, :]) for k in 1:length(fr)]; E = E[full, :]; R = R[full, :]; Cl = Cl[full, :]
        xs = Float64[]; ys = Float64[]
        for j in 1:n
            grow = Cl[:, j] .> 0.5; other = vec(sum(E[:, [c for c in 1:n if c != j]], dims=2))[grow]; r = R[grow, j]
            if length(r) >= 5
                append!(xs, other .- mean(other)); append!(ys, r .- mean(r))
            end
        end
        beta = NaN
        if !isempty(xs)
            sxx = sum(xs .* xs); beta = sxx > EPS2 ? sum(xs .* ys) / sxx : NaN
        end
        push!(rows, (unit_id=String(g.unit_id[1]), epoch=String(g.epoch[1]), n_tips=n, mean_extension=mean(ext), pool_coupling=beta, frames_all_tips=sum(full)))
    end
    return rows
end
pool_slope(xx, yy) = (xc = xx .- mean(xx); s = sum(xc .* xc); s > 0 ? sum(xc .* (yy .- mean(yy))) / s : NaN)
function pool_median(v)
    v = sort(v); n = length(v); n == 0 && return NaN
    return isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
end

function pool(ds, res)
    SR = res.steps_reference; empty = (pool_cells=DataFrame(), pool_groups=DataFrame())
    (nrow(SR) == 0 || !any(SR.reference .== "soma")) && return empty
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    sgroup = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tips = ds.tracks[ds.tracks.role .== "tip", :]
    tunit = Dict(String(tips.track_id[i]) => String(tips.unit_id[i]) for i in 1:nrow(tips))
    usubj = Dict{String,String}()
    for i in 1:nrow(tips)
        haskey(usubj, String(tips.unit_id[i])) || (usubj[String(tips.unit_id[i])] = String(tips.subject_id[i]))
    end
    C0 = pool_per_cell(SR, tunit); isempty(C0) && return empty
    kind = get(ds.acq, "data_kind", "empirical")
    C = [merge(r, (group=sgroup[usubj[r.unit_id]], subject_id=usubj[r.unit_id], data_kind=kind)) for r in C0 if haskey(sgroup, usubj[r.unit_id])]
    U = res.unit_metrics_long; comp = Dict{Tuple{String,String},Float64}()
    if nrow(U) > 0
        for r in eachrow(U)
            r.metric == "n9.extension_retraction_compensation" && r.reference == "soma" && (comp[(String(r.unit_id), String(r.epoch))] = r.value)
        end
    end
    G = NamedTuple[]
    for (g, ep) in sort(unique([(r.group, r.epoch) for r in C]))
        z = [r for r in C if r.group == g && r.epoch == ep && r.mean_extension > 0]
        x = log.(Float64[r.n_tips for r in z]); y = log.([r.mean_extension for r in z]); e = pool_slope(x, y); lo = hi = NaN
        if length(z) >= 5
            B = boot_indices(length(z), 4); b = sort([pool_slope(x[B[k, :]], y[B[k, :]]) for k in 1:size(B, 1)]); b = b[isfinite.(b)]
            isempty(b) || (lo = qtl(b, 0.05); hi = qtl(b, 0.95))
        end
        pc = [r.pool_coupling for r in z if !isnan(r.pool_coupling)]; pcl = pch = NaN
        if length(pc) >= 3
            B = boot_indices(length(pc), 5); mm = sort([pool_median(pc[B[k, :]]) for k in 1:size(B, 1)]); pcl = qtl(mm, 0.05); pch = qtl(mm, 0.95)
        end
        cv = [comp[(r.unit_id, r.epoch)] for r in z if haskey(comp, (r.unit_id, r.epoch)) && !isnan(comp[(r.unit_id, r.epoch)])]
        push!(G, (group=g, epoch=ep, n_cells=length(z), sharing_exponent=e, sharing_ci90_low=lo, sharing_ci90_high=hi,
                  pool_coupling_median=isempty(pc) ? NaN : pool_median(pc), pool_coupling_ci90_low=pcl, pool_coupling_ci90_high=pch,
                  compensation_median=isempty(cv) ? NaN : pool_median(cv), tips_per_cell_median=pool_median(Float64[r.n_tips for r in z]), data_kind=kind,
                  causal_use="competition for a shared pool, conditional on the rung-5 reading; the unit of inference is the cell"))
    end
    return (pool_cells=DataFrame(C), pool_groups=DataFrame(G))
end
