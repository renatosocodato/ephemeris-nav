# The engine against expected values that were derived without it (data/fixtures), and a few promises of the interface.
using EphemerisNav, Test, JSON, DataFrames
const FIXTURES = joinpath(pkgdir(EphemerisNav), "data", "fixtures")
near(a, b) = (isnan(a) && isnan(b)) || abs(a - b) <= 1e-9 * max(1, abs(b))
text(v) = v === missing || v === nothing ? "" : string(v)

@testset "EphemerisNav" begin
    n = 0
    @testset "$f" for f in readdir(FIXTURES)
        m = compute(read_dataset(joinpath(FIXTURES, f))).track_metrics_long
        got = Dict((text(r.track_id), text(r.epoch), text(r.reference), text(r.metric)) => Float64(r.value) for r in eachrow(m))
        for e in JSON.parsefile(joinpath(FIXTURES, f, "expected.json"))
            haskey(e, "track_id") && haskey(e, "metric") && !any(k -> haskey(e, k), ("column", "curve", "landscape")) || continue
            want = e["value"] === nothing ? NaN : Float64(e["value"]); k = (text(e["track_id"]), text(e["epoch"]), text(e["reference"]), text(e["metric"]))
            @test haskey(got, k) && near(got[k], want); n += 1
        end
    end
    @test n > 200
    @testset "interface" begin
        path = joinpath(FIXTURES, "groups")
        mktempdir() do d
            out = joinpath(d, "with a space"); run_dataset(path, out; noise=2)
            @test isfile(joinpath(out, "track_metrics_long.csv")) && isfile(joinpath(out, "noise.csv"))
        end
        ds = read_dataset(path); p = Dict{String,Any}("sigma" => 0.1)
        @test twin(ds, p).obs.x == twin(ds, p).obs.x
        @test_throws Exception read_dataset(joinpath(FIXTURES, "absent"))
    end
end
