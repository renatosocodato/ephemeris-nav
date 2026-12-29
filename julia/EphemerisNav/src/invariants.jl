# The eight cross-level invariants, Julia port of python/ephemeris_nav/invariants.py (same tables in, same rows out; conformance).
# Included in module EphemerisNav; reads the bundle's tables and tables/models/invariants_constants.json.

const INV_TO_UM = Dict("um" => 1.0, "\u00b5m" => 1.0, "micrometre" => 1.0, "micrometer" => 1.0, "nm" => 1e-3, "mm" => 1e3)
const INV_LEVELS = ["energy_covers_dissipation" => "N8, N7", "information_within_cost" => "N11, N8", "polymer_conservation" => "N9, N8",
                    "activity_consistency" => "N12, N7", "geometry_consistency" => "N1, N6", "sensing_within_physics" => "N11, N10, N18",
                    "load_within_mechanics" => "N17, N8", "control_matches_response" => "N19, N12"]
const INV_RESPONSE = ["m.onset_median|post", "m.rise_median|post", "lesion.n6.approach_rate|post"]

function inv_read(T, sub, name)
    p = joinpath(T, sub, name * ".csv")
    (isfile(p) && filesize(p) >= 3) || return nothing
    D = CSV.read(p, DataFrame; types=String, missingstring=nothing, stringtype=String); nrow(D) == 0 && return nothing
    for c in names(D)
        D[!, c] = String[ismissing(v) ? "" : String(v) for v in D[!, c]]
    end
    return D
end
inv_num(v) = (v == "" || v == "NA" || v == "NaN" || v == "nan") ? NaN : parse(Float64, v)
inv_nums(c) = [inv_num(String(v)) for v in c]
inv_status(m, valid=true) = isnan(m) ? "not_computable" : (!valid ? "outside_validity" : (m >= 0 ? "holds" : "violated"))
inv_l10(a, b) = (isfinite(a) && isfinite(b) && a > 0 && b > 0) ? log10(a / b) : NaN
inv_mod(a, m) = a - m * floor(a / m)
function inv_g(x, d)   # the %.<d>g of C, as Python and R write it
    x == 0 && return "0"
    e = floor(Int, log10(abs(x)))
    s = round(x, sigdigits=d)
    e2 = floor(Int, log10(abs(s)))
    if e2 < -4 || e2 >= d
        m = s / 10.0^e2; ms = rstrip(rstrip(string(round(m, digits=d - 1)), '0'), '.')
        return ms * "e" * (e2 < 0 ? "-" : "+") * lpad(string(abs(e2)), 2, '0')
    end
    str = string(round(s, digits=max(d - 1 - e2, 0)))
    occursin('.', str) && (str = rstrip(rstrip(str, '0'), '.'))
    return str
end

function invariants(bundle::AbstractString)
    T = joinpath(bundle, "tables")
    acq = JSON.parsefile(joinpath(T, "ingest", "acquisition.json"))
    K_ = JSON.parsefile(joinpath(T, "models", "invariants_constants.json"))
    C = K_["constants"]; MC = K_["model_constants"]; PEND = K_["pending"]; over = String.(K_["overridden"])
    d3 = in_space(acq); dt = Float64(acq["frame_interval"]); tu = acq["time_unit"]; lu = acq["length_unit"]; f_um = get(INV_TO_UM, lu, NaN)
    S = inv_read(T, "ingest", "subjects"); K = inv_read(T, "ingest", "tracks"); O = inv_read(T, "ingest", "observations")
    gcol = [c for c in names(S) if !(c in ("dataset_id", "subject_id"))][1]
    grp = Dict(S.subject_id[i] => S[i, gcol] for i in 1:nrow(S)); groups = unique([S[i, gcol] for i in 1:nrow(S)])
    tgroup = Dict{String,String}(); tunit = Dict{String,String}()
    for r in eachrow(K)
        r.role == "tip" || continue
        tgroup[r.track_id] = grp[r.subject_id]; tunit[r.track_id] = r.unit_id
    end
    SR0 = inv_read(T, "primitives", "steps_reference"); ST = inv_read(T, "primitives", "steps")
    if SR0 === nothing                             # no reference point: no rows
        SR0 = DataFrame([c => String[] for c in ("track_id", "epoch", "reference", "frame0", "range0", "range1", "bearing", "target_azimuth", "target_elevation")])
    end
    keep = Bool[haskey(tgroup, t) for t in SR0.track_id]; SR0 = SR0[keep, :]
    SR = (track=String.(SR0.track_id), epoch=String.(SR0.epoch), reference=String.(SR0.reference), frame0=parse.(Int, SR0.frame0),
          range0=inv_nums(SR0.range0), range1=inv_nums(SR0.range1), bearing=inv_nums(SR0.bearing), az=d3 ? inv_nums(SR0.target_azimuth) : Float64[], el=d3 ? inv_nums(SR0.target_elevation) : Float64[], group=[tgroup[t] for t in SR0.track_id])
    FG = inv_read(T, "models", "filament_groups"); SP = inv_read(T, "models", "sbi_posteriors"); PP = inv_read(T, "models", "sbi_predictive")
    LT = inv_read(T, "models", "landscape_tracks")
    dk = get(acq, "data_kind", "empirical"); kind = dk == "empirical" ? "hybrid" : dk
    note = isempty(over) ? "" : "constants overridden by the data set: " * join(over, ", ")
    rows = NamedTuple[]
    lv = Dict(INV_LEVELS)
    function add(inv, check, g, ep, ref, ln, l, rn, r, unit, margin, status, reason, inputs, causal)
        rs = filter(!isempty, [reason, note])
        push!(rows, (invariant=inv, check=check, levels=lv[inv], group=g, epoch=ep, reference=ref, lhs_name=ln, lhs=Float64(l), rhs_name=rn, rhs=Float64(r),
                     unit=unit, margin=Float64(margin), status=status, reason=join(rs, "; "), inputs=inputs, data_kind=kind, causal_use=causal))
    end
    eps = sort(unique(SR.epoch)); rfs = sort(unique(SR.reference))
    sel(g, ep, rf) = findall(i -> SR.group[i] == g && SR.epoch[i] == ep && SR.reference[i] == rf, eachindex(SR.track))
    keys_ = [(g, ep, rf) for g in groups for ep in eps for rf in rfs if !isempty(sel(g, ep, rf))]
    nbar = Dict{Tuple{String,String},Float64}()
    if FG !== nothing
        for r in eachrow(FG)
            nbar[(r.group, r.epoch)] = max(inv_num(r.nucleation_rate) / inv_num(r.capping_rate), 1.0)
        end
    end
    supply = Dict{Tuple{String,String,String},Float64}()

    # 1. energy covers dissipation
    for (g, ep, rf) in keys_
        ix = sel(g, ep, rf); tr = sort(unique(SR.track[ix])); pos_ = Dict(t => k for (k, t) in enumerate(tr))
        J = zeros(length(tr)); out = zeros(length(tr)); n = zeros(length(tr))
        for i in ix
            k = pos_[SR.track[i]]; d = SR.range1[i] - SR.range0[i]; J[k] += d; out[k] += max(d, 0.0); n[k] += 1
        end
        Tt = n .* dt
        cause = "conditional on one ATP per subunit added, on N filaments of the rung-7 model (1 when not fitted) and on a steady state"
        inp = "primitives/steps_reference, models/filament_groups"
        if length(tr) < 3 || isnan(f_um)
            add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", NaN, "dissipation bound", NaN, "k_B T/" * tu, NaN, "not_computable",
                length(tr) < 3 ? "fewer than three tracks" : "length unit $lu has no conversion to um", inp, cause); continue
        end
        m = sum(J) / sum(Tt); s2 = sum((J .- m .* Tt) .^ 2) / sum(Tt); sig = s2 > 0 ? 2 * m * m / s2 : NaN
        N = get(nbar, (g, ep), nothing); adv = sum(out) / sum(Tt) * f_um
        P = adv / C["delta_um"] * (N === nothing ? 1.0 : N) * C["atp_free_energy_kT"]; supply[(g, ep, rf)] = P
        rs = N !== nothing ? "N = $(inv_g(N, 3)) filaments (rung 7, at least 1)" : "N = 1 (rung 7 not fitted): the lowest ATP power"
        if (isfinite(sig) && sig == 0) || m == 0
            add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", P, "dissipation bound", 0.0, "k_B T/" * tu, Inf, "holds", rs * "; zero mean current", inp, cause); continue
        end
        mg = inv_l10(P, sig); valid = ep != "post"
        add("energy_covers_dissipation", "tur_bound", g, ep, rf, "ATP power", P, "dissipation bound", sig, "k_B T/" * tu, mg, inv_status(mg, valid),
            rs * (valid ? "" : "; the uncertainty relation assumes a steady state, which the post epoch is not"), inp, cause)
    end

    # 2. information within cost
    if ST !== nothing
        hd = Dict{Tuple{String,String,Int},V3}()
        for r in eachrow(ST)
            hd[(r.track_id, r.epoch, parse(Int, r.frame0))] = (inv_num(r.heading), inv_num(r.planar_speed), d3 ? inv_num(r.elevation) : 0.0)
        end
        kk = d3 ? 8 : Int(C["heading_sectors"])          # in space: the eight octants
        sec(a) = mod(Int(floor((inv_mod(a + pi, 2pi) + 1e-9) / (2pi / kk))), kk)
        for (g, ep, rf) in keys_
            hs = Float64[]; bs = Float64[]; ox_ = Int[]; oy_ = Int[]
            for i in sel(g, ep, rf)
                v = get(hd, (SR.track[i], SR.epoch[i], SR.frame0[i]), nothing)
                v === nothing && continue
                (v[2] > 0 && !isnan(v[1]) && !isnan(SR.bearing[i])) || continue
                push!(hs, v[1]); push!(bs, SR.bearing[i]); d3 && (push!(ox_, octant(v[1], v[3])); push!(oy_, octant(SR.az[i], SR.el[i])))
            end
            cause = "conditional on the sectors, on the information per step standing for the learning rate of the cited bound, and on the ATP power of the energy check as the dissipation available"
            inp = "primitives/steps, primitives/steps_reference, the energy check"
            P = get(supply, (g, ep, rf), nothing)
            if length(hs) < 2 * kk * kk || P === nothing
                add("information_within_cost", "heading_target", g, ep, rf, "information rate", NaN, "cost bound", NaN, "bits/" * tu, NaN, "not_computable",
                    P !== nothing ? "fewer than $(2 * kk * kk) steps" : "no ATP power for this group, epoch and reference", inp, cause); continue
            end
            tgt = inv_mod.(hs .+ bs .+ pi, 2pi) .- pi
            x, y = d3 ? (ox_, oy_) : (sec.(hs), sec.(tgt)); n = length(x)
            function H(c)
                c = c[c .> 0]; p = c ./ n
                return -sum(p .* log.(p)) + (length(c) - 1) / (2n)
            end
            cx = zeros(kk); cy = zeros(kk); cxy = zeros(kk * kk)
            for i in 1:n
                cx[x[i]+1] += 1; cy[y[i]+1] += 1; cxy[x[i]*kk+y[i]+1] += 1
            end
            I = (H(cx) + H(cy) - H(cxy)) / log(2) / dt; bound = P / log(2)
            if I <= 0
                add("information_within_cost", "heading_target", g, ep, rf, "information rate", I, "cost bound", bound, "bits/" * tu, Inf, "holds",
                    "no information above the bias correction", inp, cause); continue
            end
            mg = inv_l10(bound, I)
            add("information_within_cost", "heading_target", g, ep, rf, "information rate", I, "cost bound", bound, "bits/" * tu, mg, inv_status(mg), "", inp, cause)
        end
    end

    # 3. polymer conservation
    r5 = MC["rung5"]; inp = "primitives/steps_reference, models/sbi_posteriors (rung 5)"
    cause = "conditional on the rung-5 model (one pool, polymer proportional to tip length above r_base)"
    for g in groups, ep in eps
        ix = sel(g, ep, "soma"); isempty(ix) && continue
        byunit = Dict{String,Vector{Int}}()
        for i in ix
            push!(get!(byunit, tunit[SR.track[i]], Int[]), i)
        end
        cm = Float64[]
        for u in sort(collect(keys(byunit)))
            iu = byunit[u]; trs = unique(SR.track[iu]); length(trs) < 2 && continue
            L = Dict{Tuple{String,Int},Float64}()
            for i in iu
                haskey(L, (SR.track[i], SR.frame0[i])) || (L[(SR.track[i], SR.frame0[i])] = max(SR.range0[i] * f_um - r5["r_base_um"], 0.0) * r5["rho"])
            end
            best = -Inf
            for f in sort(unique(SR.frame0[iu]))
                all(t -> haskey(L, (t, f)), trs) || continue
                best = max(best, sum(L[(t, f)] for t in trs))
            end
            isfinite(best) && push!(cm, best)
        end
        pr = nothing
        if SP !== nothing
            q = [r for r in eachrow(SP) if r.rung == "5" && r.parameter == "pool" && r.group == g && r.epoch == ep]
            isempty(q) || (pr = inv_num(q[1].ci90_high))
        end
        if isempty(cm) || pr === nothing || isnan(f_um)
            add("polymer_conservation", "shared_pool", g, ep, "soma", "committed polymer", NaN, "pool (upper 90%)", NaN, "um", NaN, "not_computable",
                isempty(cm) ? "no cell with two tips marked together" : (pr === nothing ? "rung 5 not fitted" : "length unit $lu"), inp, cause); continue
        end
        lhs = qtl(sort(cm), 0.9); mg = lhs > 0 ? inv_l10(pr, lhs) : Inf
        add("polymer_conservation", "shared_pool", g, ep, "soma", "committed polymer (90th percentile of cells)", lhs, "pool (upper 90%)", pr, "um", mg, inv_status(mg),
            "$(length(cm)) cells", inp, cause)
    end

    # 4. activity consistency
    inp = "primitives/steps_reference, models/landscape_tracks"
    cause = "conditional on the rung-2 tether being a passive, reversible process in a steady state"
    for (g, ep, rf) in keys_
        ix = sel(g, ep, rf); trset = Set(SR.track[ix])
        fitted = LT !== nothing && nrow(LT) > 0 && any(r -> r.epoch == ep && r.reference == rf && (r.track_id in trset), eachrow(LT))
        tr = sort(unique(SR.track[ix]))
        if !fitted || length(tr) < 3
            add("activity_consistency", "time_reversal", g, ep, rf, "increment asymmetry", NaN, "reversible model", 0.0, "1", NaN, "not_computable",
                !fitted ? "rung 2 not fitted for this epoch and reference" : "fewer than three tracks", inp, cause); continue
        end
        pos_ = Dict(t => k for (k, t) in enumerate(tr)); s2 = zeros(length(tr)); s3 = zeros(length(tr)); nn = zeros(length(tr))
        for i in ix
            k = pos_[SR.track[i]]; d = SR.range1[i] - SR.range0[i]; s2[k] += d^2; s3[k] += d^3; nn[k] += 1
        end
        A1(ix_) = (sum(s3[ix_]) / sum(nn[ix_])) / max(sum(s2[ix_]) / sum(nn[ix_]), 1e-300)^1.5
        a0 = A1(collect(1:length(tr))); B = boot_indices(length(tr), 0)
        ab = sort([A1(B[b, :]) for b in 1:size(B, 1)]); lo = qtl(ab, 0.05); hi = qtl(ab, 0.95); half = (hi - lo) / 2
        mg = half > 0 ? min(hi, -lo) / half : NaN; valid = ep != "post"
        add("activity_consistency", "time_reversal", g, ep, rf, "increment asymmetry", a0, "reversible model", 0.0, "1", mg, inv_status(mg, valid),
            "90% interval $(inv_g(lo, 3)) to $(inv_g(hi, 3))" * (valid ? "" : "; the post epoch is not a steady state"), inp, cause)
    end

    # 5. geometry consistency
    inp = "ingest/observations, primitives/steps_reference"; cause = "arithmetic of the positions: no model"
    ox = inv_nums(O.x); oy = inv_nums(O.y); oz = d3 ? inv_nums(O.z) : zeros(nrow(O)); of = parse.(Int, O.frame)
    refpos = Dict{String,Dict{Tuple{String,Int},V3}}(); refsub = Dict{String,Bool}()
    for i in 1:nrow(O)
        startswith(O.role[i], "reference:") || continue
        nm = O.role[i][length("reference:")+1:end]; d = get!(refpos, nm, Dict{Tuple{String,Int},V3}())
        sub_ = O.unit_id[i] == ""; refsub[nm] = get(refsub, nm, true) && sub_
        d[(sub_ ? "s:" * O.subject_id[i] : "u:" * O.unit_id[i], of[i])] = (ox[i], oy[i], oz[i])
    end
    tippos = Dict{Tuple{String,Int},Tuple{V3,String,String}}()
    for i in 1:nrow(O)
        haskey(tgroup, O.track_id[i]) && (tippos[(O.track_id[i], of[i])] = ((ox[i], oy[i], oz[i]), O.subject_id[i], O.unit_id[i]))
    end
    qof(rf, t, f) = begin
        p = get(tippos, (t, f), nothing); p === nothing && return nothing
        haskey(refpos, rf) || return nothing
        q = get(refpos[rf], (refsub[rf] ? "s:" * p[2] : "u:" * p[3], f), nothing); q === nothing && return nothing
        return (p[1], q)
    end
    for (g, ep, rf) in keys_
        ex = -Inf; ws = Float64[]; mxr = 0.0; nst = 0
        for i in sel(g, ep, rf)
            a = qof(rf, SR.track[i], SR.frame0[i]); b = qof(rf, SR.track[i], SR.frame0[i] + 1)
            (a === nothing || b === nothing) && continue
            w = len3(d3, ((b[1] .- b[2]) .- (a[1] .- a[2]))...)
            ex = max(ex, abs(SR.range1[i] - SR.range0[i]) - w); push!(ws, w); mxr = max(mxr, abs(SR.range0[i])); nst += 1
        end
        nst == 0 && continue
        wp = sort(ws[ws .> 0]); sc = isempty(wp) ? 1.0 : qtl(wp, 0.5); tol = 1e-9 * max(1.0, mxr); mg = (tol - ex) / sc
        add("geometry_consistency", "reverse_triangle", g, ep, rf, "largest |range change| - |relative step|", ex, "numerical zero", tol, lu, mg, inv_status(mg),
            "$nst steps", inp, cause)
    end
    refs = sort(collect(keys(refpos)))
    refs = [r for r in refs if r in rfs]
    for i in 1:length(refs), j in (i+1):length(refs)
        r1, r2 = refs[i], refs[j]; byg = Dict{String,Vector{Tuple{Float64,Float64}}}()
        for ((t, f), p) in tippos
            a = qof(r1, t, f); b = qof(r2, t, f); (a === nothing || b === nothing) && continue
            d1 = len3(d3, (p[1] .- a[2])...); d2 = len3(d3, (p[1] .- b[2])...); D = len3(d3, (a[2] .- b[2])...)
            push!(get!(byg, tgroup[t], Tuple{Float64,Float64}[]), (max(abs(d1 - d2) - D, D - (d1 + d2)), D))
        end
        for g in groups
            haskey(byg, g) || continue
            v = byg[g]; ex = maximum(first.(v)); sc = qtl(sort(last.(v)), 0.5); sc == 0 && (sc = 1.0); tol = 1e-9 * max(1.0, maximum(last.(v)))
            mg = (tol - ex) / sc
            add("geometry_consistency", "two_centre_triangle", g, "all frames", "$r1 and $r2", "largest triangle excess", ex, "numerical zero", tol, lu, mg,
                inv_status(mg), "$(length(v)) frames", inp, cause)
        end
    end

    # 6. sensing within physics
    PG = inv_read(T, "models", "physical_groups")
    for g in groups
        z = PG === nothing ? [] : [x for x in eachrow(PG) if x.group == g && x.epoch == "post" && x.metric == "n11.sensing_limit_ratio"]; r = isempty(z) ? NaN : inv_num(z[1].value); mg = inv_l10(r, 1.0)
        add("sensing_within_physics", "sensing_limit", g, "post", "lesion", "angular error / smallest possible", r, "limit", 1.0, "1", mg, inv_status(mg),
            isnan(mg) ? get(PEND, "sensing_within_physics", "") : "", "models/physical_groups", "conditional on a perfect absorber of the tip radius and the declared cue")
    end

    # 7. load within mechanics
    r7 = MC["rung7"]; inp = "models/filament_groups, primitives/steps_reference"
    cause = "conditional on the rung-7 model (Brownian ratchet, Poisson filament number, equal load sharing)"
    f1 = C["kT_pN_nm"] / (C["delta_um"] * 1000) * log(r7["kon_per_min"] / r7["koff_per_min"])
    for g in groups, ep in eps
        r = FG === nothing ? [] : [x for x in eachrow(FG) if x.group == g && x.epoch == ep]
        if isempty(r)
            for ck in ("stall", "buckling")
                add("load_within_mechanics", ck, g, ep, "soma", "", NaN, "", NaN, ck == "stall" ? "pN" : "um", NaN, "not_computable", "rung 7 not fitted", inp, cause)
            end
            continue
        end
        F = inv_num(r[1].load_force); N = nbar[(g, ep)]; mg = inv_l10(N * f1, F)
        add("load_within_mechanics", "stall", g, ep, "soma", "load", F, "stall force of N filaments", N * f1, "pN", mg, inv_status(mg),
            "N = $(inv_g(N, 3)); one filament $(inv_g(f1, 3)) pN", inp, cause)
        ix = sel(g, ep, "soma")
        if isempty(ix) || isnan(f_um)
            add("load_within_mechanics", "buckling", g, ep, "soma", "protrusion length", NaN, "buckling length", NaN, "um", NaN, "not_computable",
                isnan(f_um) ? "length unit $lu" : "no soma ranges", inp, cause); continue
        end
        mx = Dict{String,Float64}()
        for i in ix
            mx[SR.track[i]] = max(get(mx, SR.track[i], -Inf), SR.range0[i], SR.range1[i])
        end
        Lm = qtl(sort(collect(values(mx))), 0.5) * f_um
        I = C["bundle_moment"] == "weak" ? N : 0.5 * N * N
        Lb = (pi / 2) * sqrt(C["kT_pN_nm"] * 1e-3 * C["persistence_length_um"] * I / F); mg = inv_l10(Lb, Lm)
        add("load_within_mechanics", "buckling", g, ep, "soma", "protrusion length (median longest range)", Lm, "buckling length", Lb, "um", mg, inv_status(mg),
            "I(N) " * (C["bundle_moment"] == "weak" ? "= N" : "= N^2/2"), inp, cause)
    end

    # 8. control matches response
    inp = "models/sbi_predictive (rung 4)"; cause = "conditional on the rung-4 model, its prior and the reference table"
    for g in groups
        q = PP === nothing ? [] : [x for x in eachrow(PP) if x.rung == "4" && x.group == g]
        if isempty(q)
            add("control_matches_response", "response", g, "post", "lesion", "observed", NaN, "predictive median", NaN, "", NaN, "not_computable", "rung 4 not fitted", inp, cause)
            continue
        end
        want = vcat(INV_RESPONSE, sort([x.summary for x in q if startswith(x.summary, "m.app_t") && endswith(x.summary, "|post")]))
        for s in want
            r = [x for x in q if x.summary == s]; isempty(r) && continue
            r = r[1]; lo = inv_num(r.predictive_low); hi = inv_num(r.predictive_high); half = (hi - lo) / 2; ob = inv_num(r.observed)
            mg = half > 0 ? 1 - abs(ob - (lo + hi) / 2) / half : NaN
            add("control_matches_response", split(s, "|")[1], g, "post", "lesion", "observed", ob, "predictive median", inv_num(r.predictive_median), "",
                mg, inv_status(mg), "90% predictive interval $(inv_g(lo, 4)) to $(inv_g(hi, 4))", inp, cause)
        end
    end
    return DataFrame(rows)
end
