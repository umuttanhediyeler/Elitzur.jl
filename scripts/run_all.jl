const ROOT = dirname(@__DIR__)
const RESULTS_DIR = joinpath(ROOT, "results")
mkpath(RESULTS_DIR)
println("==================================================================")
println("  Elitzur.jl - Full Scientific Validation & Experiment Suite")
println("==================================================================")
include(joinpath(ROOT, "src", "Elitzur.jl"))
for script in ["test/phase1_validation.jl", "test/phase2_metrology.jl", "test/phase3_optimizer.jl", "test/phase4a_phase_diagram.jl", "test/phase4b_imaging.jl", "test/phase5_full_suite.jl"]
    println("\n>>> Running: ", script)
    include(joinpath(ROOT, script))
end
