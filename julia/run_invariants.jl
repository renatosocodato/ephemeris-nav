# Usage: julia --project=julia/EphemerisNav julia/run_invariants.jl <bundle directory> <output csv>
# Reads the bundle's tables and tables/models/invariants_constants.json (written by the bundle); writes the invariants table.
using EphemerisNav, CSV
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_invariants.jl <bundle directory> <output csv>"); exit(isempty(ARGS) ? 1 : 0)
end
length(ARGS) >= 2 || error("usage: julia --project=julia/EphemerisNav julia/run_invariants.jl <bundle directory> <output csv>")
CSV.write(ARGS[2], invariants(ARGS[1]))
