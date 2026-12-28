# Usage: julia --project=julia/EphemerisNav julia/run_twin.jl <dataset directory> <output directory> <params.json> [<dataset> <output> <params.json> ...]
# Several triples run in one start of Julia; a case that fails leaves error.txt in its output directory and the exit status is 1.
using EphemerisNav, JSON
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_twin.jl <dataset directory> <output directory> <params.json> [...]"); exit(isempty(ARGS) ? 1 : 0)
end
(length(ARGS) >= 3 && length(ARGS) % 3 == 0) || error("usage: julia --project=julia/EphemerisNav julia/run_twin.jl <dataset directory> <output directory> <params.json> [...]")
bad = 0
for i in 1:3:length(ARGS)
    try
        write_twin(twin(read_dataset(ARGS[i]), JSON.parsefile(ARGS[i+2])), ARGS[i+1]); rm(joinpath(ARGS[i+1], "error.txt"); force=true)
    catch e
        global bad += 1; msg = sprint(showerror, e); println(stderr, ARGS[i], ": ", msg); mkpath(ARGS[i+1]); write(joinpath(ARGS[i+1], "error.txt"), msg)
    end
end
exit(bad == 0 ? 0 : 1)
