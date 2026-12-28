# Usage: julia --project=julia/EphemerisNav julia/run_simulator.jl <model> <output directory> <params.json>
# params.json: model parameters plus n_tracks, n_out (output times), h (output step) and seed.
using EphemerisNav, JSON
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_simulator.jl <model> <output directory> <params.json>"); exit(isempty(ARGS) ? 1 : 0)
end
length(ARGS) >= 3 || error("usage: julia --project=julia/EphemerisNav julia/run_simulator.jl <model> <output directory> <params.json>")
p = JSON.parsefile(ARGS[3])
sim = ARGS[1] == "filaments" ? simulate_filaments(p, Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
      ARGS[1] == "tissue" ? simulate_tissue(p, Int(p["n_fields"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
      ARGS[1] == "pool" ? simulate_pool(p, Int(p["n_cells"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
      ARGS[1] == "signalling" ? simulate_signalling(p, Int(p["n_subjects"]), Int(p["n_units"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
      startswith(ARGS[1], "protrusion_") ? simulate_protrusion(replace(ARGS[1], "protrusion_" => ""), p, Int(p["n_tracks"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
      ARGS[1] == "two_centre" ? simulate_two_centre(p, Int(p["n_subjects"]), Int(p["n_units"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"])) :
                                simulate(ARGS[1], p, Int(p["n_tracks"]), Int(p["n_out"]), Float64(p["h"]), Float64(p["seed"]))
write_simulation(sim, ARGS[2])
