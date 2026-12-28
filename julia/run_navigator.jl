# Usage: julia --project=julia/EphemerisNav julia/run_navigator.jl <dataset directory> <output directory> [<dataset> <output> ...] [--noise [replicates]]
# Several pairs run in one start of Julia. A data set that fails leaves error.txt in its output directory, the others still run, and
# the exit status is 1. With --noise every value gets its noise floor and the flag recoverable (20 replicates of each family unless a number
# follows), and a table noise.csv.
using EphemerisNav
if isempty(ARGS) || any(in(("-h", "--help")), ARGS)
    println("usage: julia --project=julia/EphemerisNav julia/run_navigator.jl <dataset directory> <output directory> [...]"); exit(isempty(ARGS) ? 1 : 0)
end
const A = copy(ARGS); const H = findfirst(==("--noise"), A)
const REPS = H === nothing ? 0 : length(A) > H && all(isdigit, A[H+1]) ? parse(Int, A[H+1]) : 20
H === nothing || deleteat!(A, H:(length(A) > H && all(isdigit, A[H+1]) ? H + 1 : H)); H === nothing || REPS >= 2 || error("--noise needs 2 replicates or more")
(length(A) >= 2 && iseven(length(A))) || error("usage: julia --project=julia/EphemerisNav julia/run_navigator.jl <dataset directory> <output directory> [...]")
bad = 0
for i in 1:2:length(A)
    try
        run_dataset(A[i], A[i+1]; noise=REPS); rm(joinpath(A[i+1], "error.txt"); force=true)      # of an earlier run
    catch e
        global bad += 1; msg = sprint(showerror, e); println(stderr, A[i], ": ", msg); mkpath(A[i+1]); write(joinpath(A[i+1], "error.txt"), msg)
    end
end
exit(bad == 0 ? 0 : 1)
