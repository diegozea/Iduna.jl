@testset "EPLI" begin
    include("fixtures.jl")
    include("score_types.jl")
    include("hhsuite.jl")
    include("core_scoring.jl")
    include("fresh_outputs.jl")
    include("helpers_and_aligners.jl")
    include("jll_extensions.jl")
end
