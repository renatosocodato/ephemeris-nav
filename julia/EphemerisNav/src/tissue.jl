# Rung 6, a tissue of cells searching their surroundings: port of python/ephemeris_nav/tissue.py (same tables in, same rows out; conformance).
function tissue_median(v)
    v = sort(v); n = length(v); n == 0 && return NaN
    return isodd(n) ? v[(n+1)÷2] : (v[n÷2] + v[n÷2+1]) / 2
end

function tissue(ds, res=nothing)
    empty = (tissue_cells=DataFrame(), tissue_subjects=DataFrame(), tissue_groups=DataFrame())
    obs = ds.obs[ds.obs.role .== "tip", :]
    (nrow(obs) == 0 || length(unique(obs.unit_id)) < 2) && return empty
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    grp = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    d3 = in_space(ds.acq); nd = d3 ? 3 : 2; depth(q, i) = d3 ? Int(floor(q.z[i] / GRID)) : 0; kind = get(ds.acq, "data_kind", "empirical")
    rows = NamedTuple[]; srows = NamedTuple[]
    for sid in sort(unique(String.(obs.subject_id)))
        g = obs[obs.subject_id .== sid, :]
        length(unique(g.unit_id)) < 2 && continue
        for (ep, lo, hi) in epochs_for(ds, sid)
            z = g[(g.frame .>= lo) .& (g.frame .<= hi), :]
            nrow(z) == 0 && continue
            us = sort(unique(String.(z.unit_id)))
            cells = Dict(u => Set((Int(floor(z.x[i] / GRID)), Int(floor(z.y[i] / GRID)), depth(z, i)) for i in 1:nrow(z) if z.unit_id[i] == u) for u in us)
            allv = Dict{NTuple{3,Int},Int}()
            for u in us, c in cells[u]
                allv[c] = get(allv, c, 0) + 1
            end
            for u in us
                v = cells[u]; shared = count(c -> allv[c] > 1, v)
                push!(rows, (subject_id=sid, unit_id=u, epoch=ep, group=get(grp, sid, ""), visited_cells=length(v),
                             neighbour_redundancy=isempty(v) ? NaN : shared / length(v), data_kind=kind))
            end
            area = nrow(z) < 3 ? NaN : d3 ? hull3(points3(z.x, z.y, z.z)).volume : hull(Float64.(z.x), Float64.(z.y))[1]
            push!(srows, (subject_id=sid, epoch=ep, group=get(grp, sid, ""), cells=length(us), visited_cells=length(allv),
                          tissue_coverage=(!isnan(area) && area > EPS2) ? length(allv) * GRID^nd / area : NaN, data_kind=kind))
        end
    end
    isempty(rows) && return empty
    G = NamedTuple[]
    for (g, ep) in sort(unique([(r.group, r.epoch) for r in rows]))
        v = [r.neighbour_redundancy for r in rows if r.group == g && r.epoch == ep && !isnan(r.neighbour_redundancy)]; lo = hi = NaN
        if length(v) >= 3
            B = boot_indices(length(v), 6); m = sort([tissue_median(v[B[k, :]]) for k in 1:size(B, 1)]); lo = qtl(m, 0.05); hi = qtl(m, 0.95)
        end
        sc = [r for r in srows if r.group == g && r.epoch == ep]; cv = [r.tissue_coverage for r in sc if !isnan(r.tissue_coverage)]
        push!(G, (group=g, epoch=ep, n_cells=length(v), n_subjects=length(sc), redundancy_median=isempty(v) ? NaN : tissue_median(v),
                  redundancy_ci90_low=lo, redundancy_ci90_high=hi, coverage_median=isempty(cv) ? NaN : tissue_median(cv), data_kind=kind,
                  causal_use="overlap of territories between neighbouring cells; the unit of inference is the cell for redundancy and the subject for coverage"))
    end
    return (tissue_cells=DataFrame(rows), tissue_subjects=DataFrame(srows), tissue_groups=DataFrame(G))
end
