const RESULTS_DIR = get(ENV, "ELITZUR_RESULTS_DIR", mktempdir())
using Elitzur
using Test

for f in [
    "phase1_validation.jl",
    "phase2_metrology.jl",
    "phase3_optimizer.jl",
    "phase4a_phase_diagram.jl",
    "phase4b_imaging.jl",
    "phase5_full_suite.jl",
]
    include(joinpath(@__DIR__, f))
end
include("v2_validation.jl")
