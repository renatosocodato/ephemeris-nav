# Rung 3, the mechanochemical tip: port of python/ephemeris_nav/mechanics.py (same tables in, same rows out; conformance).
const MECH_MIN_STEPS = 5
const MECH_GRID = exp.(range(log(0.5), log(1000.0), length=241))
const MECH_BGRID = range(-0.5, 0.5, length=401)

function mech_slope(x, y)
    xc = x .- mean(x); sxx = sum(xc .* xc)
    return sxx > EPS2 ? sum(xc .* (y .- mean(y))) / sxx : NaN
end
function mech_speed_aic(r, v)
    n = length(v); n < 10 && return nothing
    out = Dict("constant" => n * log(max(sum((v .- mean(v)) .^ 2), 1e-300) / n) + 2)
    for nm in ("hyperbolic", "exponential")
        best = Inf
        for L in MECH_GRID
            g = nm == "hyperbolic" ? 1 ./ (1 .+ r ./ L) : exp.(-r ./ L)
            a = sum(v .* g) / sum(g .* g); best = min(best, sum((v .- a .* g) .^ 2))
        end
        out[nm] = n * log(max(best, 1e-300) / n) + 4
    end
    return out
end
function mech_cat_aic(r, e, dt)
    (length(e) < 10 || sum(e) == 0) && return nothing
    function ll(b)
        w = exp.(b .* (r .- mean(r))); a = log(sum(e) / (sum(w) * dt)); lam = exp(a) .* w .* dt
        return sum(e .* log.(lam) .- lam)
    end
    l0 = ll(0.0); lb = maximum(ll(b) for b in MECH_BGRID)
    return Dict("constant" => -2 * l0 + 2, "free" => -2 * lb + 4)
end

function mechanics(ds, res)
    SR = res.steps_reference
    empty = (speed_length_tracks=DataFrame(), rung3_evidence=DataFrame())
    (nrow(SR) == 0 || !any(SR.reference .== "soma")) && return empty
    dt = Float64(ds.acq["frame_interval"]); kind = get(ds.acq, "data_kind", "empirical"); did = get(ds.acq, "dataset_id", "")
    gcol = [c for c in names(ds.subjects) if !(c in ("dataset_id", "subject_id"))][1]
    sgroup = Dict(String(ds.subjects.subject_id[i]) => string(ds.subjects[i, gcol]) for i in 1:nrow(ds.subjects))
    tips = ds.tracks[ds.tracks.role .== "tip", :]
    tinfo = Dict(String(tips.track_id[i]) => (String(tips.subject_id[i]), String(tips.unit_id[i])) for i in 1:nrow(tips))
    z = SR[SR.reference .== "soma", :]; z = sort(z, [:track_id, :epoch, :frame0])
    trows = NamedTuple[]
    for g in groupby(z, [:track_id, :epoch]; sort=true)
        tid = String(g.track_id[1]); haskey(tinfo, tid) || continue
        floor_ = min(minimum(g.range0), minimum(g.range1))
        inw = g.radial_class .== "inward"; sh = any(inw) ? mean(-g.range_rate[inw]) * dt : 0.0
        far = g.range0 .> floor_ + sh
        o = far .& (g.radial_class .== "outward"); i_ = far .& (g.radial_class .== "inward")
        bo = (sum(o) >= MECH_MIN_STEPS && all(g.range0[o] .> 0)) ? mech_slope(log.(g.range0[o]), log.(g.range_rate[o])) : NaN
        bi = (sum(i_) >= MECH_MIN_STEPS && all(g.range0[i_] .> 0)) ? mech_slope(log.(g.range0[i_]), log.(-g.range_rate[i_])) : NaN
        s, u = tinfo[tid]
        for (met, v, n) in (("n17.speed_length_law.b_out", bo, sum(o)), ("n17.speed_length_law.b_in", bi, sum(i_)))
            push!(trows, (track_id=tid, epoch=String(g.epoch[1]), reference="soma", metric=met, value=v, unit="1", n_steps=n, subject_id=s, unit_id=u,
                          dataset_id=did, data_kind=kind))
        end
    end
    X = z[[haskey(tinfo, String(t)) for t in z.track_id], :]
    X.group = [get(sgroup, tinfo[String(t)][1], "") for t in X.track_id]
    erows = NamedTuple[]
    for w in groupby(X, [:group, :epoch]; sort=true)
        w = sort(DataFrame(w), [:track_id, :epoch, :frame0]); n = nrow(w)
        outm = w.radial_class .== "outward"
        sp = mech_speed_aic(w.range0[outm], w.range_rate[outm])
        isout = falses(n); ev = falses(n)
        for i in 1:(n-1)
            if w.track_id[i+1] == w.track_id[i] && outm[i] && w.frame0[i+1] == w.frame0[i] + 1
                isout[i] = true; ev[i] = w.radial_class[i+1] == "inward"
            end
        end
        ca = mech_cat_aic(w.range0[isout], Float64.(ev[isout]), dt)
        (sp === nothing || ca === nothing) && continue
        names_ = ("polymerisation", "supply", "load")
        aic = (sp["constant"] + ca["constant"], sp["hyperbolic"] + ca["free"], sp["exponential"] + ca["constant"])
        m = minimum(aic); wt = [exp(-(v - m) / 2) for v in aic]; wt = wt ./ sum(wt)
        push!(erows, (group=String(w.group[1]), epoch=String(w.epoch[1]), n_outward_steps=sum(outm), n_catastrophes=sum(ev), n_tracks=length(unique(w.track_id)),
                      best=names_[argmin(collect(aic))], aic_polymerisation=aic[1], aic_supply=aic[2], aic_load=aic[3],
                      weight_polymerisation=wt[1], weight_supply=wt[2], weight_load=wt[3], data_kind=kind, causal_use="model-conditional: the three rung-3 variants"))
    end
    return (speed_length_tracks=DataFrame(trows), rung3_evidence=DataFrame(erows))
end
