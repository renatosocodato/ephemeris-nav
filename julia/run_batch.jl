# Usage: julia --project=julia/EphemerisNav julia/run_batch.jl <model> <output directory> <batch.json>
# batch.json: "base" (the parameters every draw shares, with the sizes, n_out, h) and "draws" (a list of parameter overrides,
# each with its own "seed"). Draw i is written to <output directory>/draw_<i> (1-based, four digits), one Julia start for all.
using EphemerisNav, JSON
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_batch.jl <model> <output directory> <batch.json>"); exit(isempty(ARGS) ? 1 : 0)
end
length(ARGS) >= 3 || error("usage: julia --project=julia/EphemerisNav julia/run_batch.jl <model> <output directory> <batch.json>")
b = JSON.parsefile(ARGS[3]); model = ARGS[1]
function run_one(model, p)
    n_out = Int(p["n_out"]); h = Float64(p["h"]); seed = Float64(p["seed"])
    model == "filaments" ? simulate_filaments(p, n_out, h, seed) :
    model == "tissue" ? simulate_tissue(p, Int(p["n_fields"]), n_out, h, seed) :
    model == "pool" ? simulate_pool(p, Int(p["n_cells"]), n_out, h, seed) :
    model == "signalling" ? simulate_signalling(p, Int(p["n_subjects"]), Int(p["n_units"]), n_out, h, seed) :
    startswith(model, "protrusion_") ? simulate_protrusion(replace(model, "protrusion_" => ""), p, Int(p["n_tracks"]), n_out, h, seed) :
    model == "two_centre" ? simulate_two_centre(p, Int(p["n_subjects"]), Int(p["n_units"]), n_out, h, seed) :
                            simulate(model, p, Int(p["n_tracks"]), n_out, h, seed)
end
for (i, d) in enumerate(b["draws"])
    p = merge(Dict{String,Any}(b["base"]), Dict{String,Any}(d))
    write_simulation(run_one(model, p), joinpath(ARGS[2], "draw_" * lpad(string(i), 4, '0')))
end
