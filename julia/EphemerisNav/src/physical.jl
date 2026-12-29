# Bridge cards: port of python/ephemeris_nav/physical.py (same tables in, same rows out; conformance).
const PHYS_UM = Dict("um" => 1.0, "\u00b5m" => 1.0, "micrometre" => 1.0, "micrometer" => 1.0, "nm" => 1e-3, "mm" => 1e3)
const PHYS_MIN = Dict("min" => 1.0, "s" => 1 / 60, "h" => 60.0); const PHYS_AVOGADRO = 602.214; const PHYS_K = 8
function phys_quantum(f, l)
    x = Float64[]; i = 1; n = length(f)
    while i <= n
        j = i
        while j < n && f[j+1] == f[j] + 1
            j += 1
        end
        j - i >= 2 && append!(x, l[i:j]); i = j + 1
    end
    return length(x) >= 10 ? mean((x .- mean(x)) .^ 2) / mean(x) : NaN
end
function phys_sensing(c)
    y = 3pi * c["cue_diffusion_um2_min"] * c["tip_radius_um"]^3 * c["sensing_time_min"] * c["cue_uM"] * PHYS_AVOGADRO * c["cue_gradient_per_um"]^2
    return sqrt(pi * y / 2) * (besselix(0, y) + besselix(1, y))
end
"The same mean cosine for a direction read in space: a gradient estimate with the noise of phys_sensing on each of three axes."
function phys_sensing3(c)
    y = 3pi * c["cue_diffusion_um2_min"] * c["tip_radius_um"]^3 * c["sensing_time_min"] * c["cue_uM"] * PHYS_AVOGADRO * c["cue_gradient_per_um"]^2; r = sqrt(4y)
    return r > 1e-2 ? (1 - 1 / (r * r)) * erf(r / sqrt(2)) + sqrt(2 / pi) * exp(-r * r / 2) / r : 2 * sqrt(2) * r / (3 * sqrt(pi))
end

function physical(ds, res, constants::AbstractString)
    A = ds.acq; d3 = in_space(A); S, R, M = res.steps, res.steps_reference, res.track_metrics_long; empty = (physical_tracks=DataFrame(), physical_groups=DataFrame())
    (haskey(PHYS_UM, A["length_unit"]) && haskey(PHYS_MIN, A["time_unit"]) && nrow(S) > 0) || return empty
    fl = PHYS_UM[A["length_unit"]]; ft = PHYS_MIN[A["time_unit"]]; c = Dict{String,Any}(JSON.parsefile(constants)); ov = something(get(A, "physics", nothing), Dict()); over = sort([k for k in keys(ov) if haskey(c, k)])
    for k in over
        c[k] = ov[k]
    end
    dt = Float64(A["frame_interval"]) * ft; kind = get(A, "data_kind", "empirical"); kind = kind == "empirical" ? "hybrid" : kind
    gcol = [x for x in names(ds.subjects) if !(x in ("dataset_id", "subject_id"))][1]; sg = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    RA = "conditional on filaments that push by adding subunits"; EN = "conditional on one ATP per subunit added and the stated number of filaments"; DR = "conditional on a sphere of the tip radius in the stated fluid"; FA = RA * " and on the free actin assumed"
    val = Dict((String(M.track_id[i]), String(M.epoch[i]), String(M.reference[i]), String(M.metric[i])) => Float64(M.value[i]) for i in 1:nrow(M) if !isnan(M.value[i]))
    who = Dict((String(M.track_id[i]), String(M.epoch[i])) => (String(M.subject_id[i]), String(M.unit_id[i])) for i in 1:nrow(M)); nst = Dict{Tuple{String,String},Int}()
    for i in 1:nrow(S)
        k = (String(S.track_id[i]), String(S.epoch[i])); nst[k] = get(nst, k, 0) + 1
    end
    kd = c["kT_pN_nm"] / (c["delta_um"] * 1000); v0 = c["delta_um"] * (c["kon_per_uM_min"] * c["free_actin_uM"] - c["koff_per_min"]); N = c["filaments_per_tip"]; a = c["tip_radius_um"]; gam = 6pi * c["viscosity_mPa_s"] * 1e-3 * a / 60
    rows = NamedTuple[]; G = NamedTuple[]
    rr = nrow(R) > 0 ? Dict((String(g.track_id[1]), String(g.epoch[1]), String(g.reference[1])) => sort(DataFrame(g), :frame0) for g in groupby(R, [:track_id, :epoch, :reference])) : Dict(); refs = nrow(R) > 0 ? sort(unique(String.(R.reference))) : String[]
    for q in sort(collect(keys(who)))
        s_, u_ = who[q]; haskey(sg, s_) || continue
        add(ref, metric, v, unit, cause) = push!(rows, (track_id=q[1], epoch=q[2], reference=ref, metric=metric, value=Float64(v), unit=unit, group=sg[s_], subject_id=s_, unit_id=u_, data_kind=kind, causal_use=cause))
        g(m, r="") = get(val, (q[1], q[2], r, m), NaN)
        sp = g("n3.mean_speed") * fl / ft; dur = get(nst, q, 0) * dt; cost = dur > 0 ? N * g("n2.path_length") * fl / (c["delta_um"] * dur) : NaN
        add("", "n8.surveillance_energy_cost", cost, "ATP/min", EN); add("", "n18.coverage_per_energy", cost > 0 ? (d3 ? g("n2.explored_volume_rate") * fl : g("n2.explored_area_rate")) * fl^2 / ft / cost : NaN, d3 ? "um^3/ATP" : "um^2/ATP", EN)
        add("", "n17.drag_force", gam * sp, "pN", DR); add("", "n17.reynolds_number", c["density_kg_m3"] * sp * 1e-6 / 60 * a * 1e-6 / (c["viscosity_mPa_s"] * 1e-3), "1", DR)
        add("", "n8.pause_gtpase_ratio", g("n3.pause_durations.mean") * ft / c["gtpase_cycle_min"], "1", "conditional on pauses timed by a GTPase cycle")
        for r in refs
            z = get(rr, (q[1], q[2], r), nothing); w = z === nothing ? NaN : gam * sum(z.range_rate .^ 2) * (fl / ft)^2 * dt / (c["kT_pN_nm"] * 1e-3)
            add(r, "n7.work_toward_target", w, "k_B T", DR); add(r, "n7.power_toward_target", z === nothing ? NaN : w / (nrow(z) * dt), "k_B T/min", DR)
        end
        z = get(rr, (q[1], q[2], "soma"), nothing); z === nothing && continue
        v = g("n4.growth_velocity", "soma") * fl / ft; s = g("n4.shrink_velocity", "soma") * fl / ft; C = (v / c["delta_um"] + c["koff_per_min"]) / c["kon_per_uM_min"]; L = mean(z.range0) * fl
        add("soma", "n8.subunit_addition_rate", v / c["delta_um"], "1/min", RA); add("soma", "n8.depolymerization_rate", s / c["delta_um"], "1/min", "upper bound: retraction by subunit loss alone")
        add("soma", "n8.implied_monomer_concentration", C <= c["linear_limit_uM"] ? C : NaN, "uM", RA); add("soma", "n8.ratchet_load", 0 < v < v0 ? kd * log(v0 / v) : NaN, "pN", FA)
        add("soma", "n8.rate_limiting_polymer.actin", v / v0, "1", FA); add("soma", "n8.rate_limiting_polymer.microtubule", v / c["microtubule_um_min"], "1", "conditional on growth by microtubules")
        add("soma", "n8.catastrophe_capping_ratio", g("n4.catastrophe_frequency", "soma") / ft / (c["kcap_per_uM_min"] * c["capping_protein_uM"]), "1", "conditional on retraction started by capping")
        o = z[z.radial_class .== "outward", :]; add("soma", "n8.advance_quantum", phys_quantum(o.frame0, (o.range1 .- o.range0) .* fl), "um", "conditional on a one-way stepper; marking error raises it")
        add("soma", "n20.damkohler_number", c["kon_per_uM_min"] * N * L / (PHYS_AVOGADRO * pi * a^2 * c["actin_diffusion_um2_min"]), "1", "conditional on monomer supplied by diffusion along a process of the tip radius")
    end
    T = DataFrame(rows); none = (NaN, NaN)
    grp(g, ep, ref, metric, v, ci, unit, n, of, cause) = push!(G, (group=g, epoch=ep, reference=ref, metric=metric, value=Float64(v), ci90_low=Float64(ci[1]), ci90_high=Float64(ci[2]), unit=unit, n=Int(n), n_of=of, data_kind=kind, causal_use=cause, overridden=join(over, ", ")))
    for z in groupby(T, [:group, :epoch, :reference, :metric]; sort=true)
        v = sort(filter(!isnan, z.value)); grp(z.group[1], z.epoch[1], z.reference[1], z.metric[1], isempty(v) ? NaN : mean(v), boot_ci(Float64.(v)), z.unit[1], length(v), "tracks", z.causal_use[1])
    end
    if nrow(R) > 0
        md(x) = x - 2pi * floor(x / (2pi)); sec(x) = mod(Int(floor((md(x + pi) + 1e-9) / (2pi / PHYS_K))), PHYS_K)
        hs = Dict((String(S.track_id[i]), String(S.epoch[i]), S.frame0[i]) => (S.heading[i], S.planar_speed[i], d3 ? S.elevation[i] : 0.0) for i in 1:nrow(S)); B = Dict{Tuple{String,String,String},Vector{Tuple{Float64,Float64,Int,Int}}}()
        for i in 1:nrow(R)
            s_ = who[(String(R.track_id[i]), String(R.epoch[i]))][1]; haskey(sg, s_) || continue
            v = get!(B, (sg[s_], String(R.epoch[i]), String(R.reference[i])), Tuple{Float64,Float64,Int,Int}[]); h, sp, el = hs[(String(R.track_id[i]), String(R.epoch[i]), R.frame0[i])]
            sp > 0 && !isnan(R.bearing[i]) && push!(v, d3 ? (h, R.bearing[i], octant(h, el), octant(R.target_azimuth[i], R.target_elevation[i])) : (h, R.bearing[i], sec(h), sec(md(h + R.bearing[i] + pi) - pi)))
        end
        for k in sort(collect(keys(B)))
            z = B[k]; n = length(z); b = NaN; cg = filter(!isnan, T.value[(T.group .== k[1]) .& (T.epoch .== k[2]) .& (T.metric .== "n8.surveillance_energy_cost")])
            if n >= 2 * PHYS_K^2 && !isempty(cg) && mean(cg) > 0
                q = zeros(PHYS_K, PHYS_K)
                for (_, _, a_, b_) in z
                    q[a_+1, b_+1] += 1
                end
                H(m) = (m = [x for x in m if x > 0]; p = m ./ n; -sum(p .* log.(p)) + (length(m) - 1) / (2n))
                b = (H(sum(q, dims=2)) + H(sum(q, dims=1)) - H(q)) / log(2) / dt / mean(cg)
            end
            grp(k[1], k[2], k[3], "n11.bits_per_atp", b, none, "bits/ATP", n, "steps", EN)
            if k[3] == "lesion"
                r = NaN
                if n > 0 && all(c[x] !== nothing for x in ("cue_uM", "cue_diffusion_um2_min", "cue_gradient_per_um", "sensing_time_min"))
                    ob = mean(cos.([w[2] for w in z])); best = d3 ? phys_sensing3(c) : phys_sensing(c); r = ob >= 1 - 1e-12 ? 0.0 : (ob > 0 && 0 < best < 1 ? sqrt(log(ob) / log(best)) : NaN)
                end
                grp(k[1], k[2], k[3], "n11.sensing_limit_ratio", r, none, "1", n, "steps", "conditional on a perfect absorber of the tip radius and the declared cue")
            end
        end
    end
    f1 = kd * log(c["free_actin_uM"] / c["critical_uM"])
    grp("constants", "all", "", "n8.atp_per_length", N / c["delta_um"], none, "ATP/um", 1, "constants", EN)
    grp("constants", "all", "", "n8.min_filament_number", c["tube_force_pN"] / (c["load_sharing"] * f1), none, "count", 1, "constants", "filaments that hold the membrane tube force; " * RA)
    grp("constants", "all", "", "n17.membrane_tension_load", 2pi * sqrt(2 * c["bending_pN_um"] * c["tension_pN_um"]), none, "pN", 1, "constants", "conditional on a membrane tube of the stated rigidity and tension")
    return (physical_tracks=T, physical_groups=DataFrame(G))
end
