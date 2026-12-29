# Usage: julia --project=julia/EphemerisNav julia/run_sbc.jl <output.csv> <params.json>
# params.json: n_rep, n_tracks, n_frames, dt, sigma_true, sigma_assumed, seed.
using EphemerisNav, JSON, CSV
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_sbc.jl <output.csv> <params.json>"); exit(isempty(ARGS) ? 1 : 0)
end
length(ARGS) >= 2 || error("usage: julia --project=julia/EphemerisNav julia/run_sbc.jl <output.csv> <params.json>")
p = JSON.parsefile(ARGS[2])
CSV.write(ARGS[1], sbc_tether(Int(p["n_rep"]), Int(p["n_tracks"]), Int(p["n_frames"]), Float64(p["dt"]), Float64(p["sigma_true"]), Float64(p["sigma_assumed"]), Float64(p["seed"]); n_dim=Int(get(p, "n_dim", 2))))
