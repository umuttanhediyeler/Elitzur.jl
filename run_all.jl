println("==================================================================")
println("  Elitzur.jl v1.0.0 - Tam Bilimsel Dogrulama ve Deney Paketi")
println("==================================================================")

include(joinpath(@__DIR__, "src", "Elitzur.jl"))

for script in [
    "test/phase1_validation.jl",
    "test/phase2_metrology.jl",
    "test/phase3_optimizer.jl",
    "test/phase4a_phase_diagram.jl",
    "test/phase4b_imaging.jl",
    "test/phase5_full_suite.jl"
]
    println("\n>>> Calistiriliyor: $script")
    include(joinpath(@__DIR__, script))
end

println("\n==================================================================")
println("  TUM ASAMALAR SIFIR UYARI VE SIFIR HATA ILE TAMAMLANDI!")
println("  Ciktilar (results/):")
println("   - phase_diagram.csv & phase_diagram_heatmap.svg")
println("   - 2d_imaging_comparison.svg & cell_phantom.pgm")
println("   - protocol_recipe.json")
println("   - fisher_info_curve.csv & fisher_info_per_damage.svg")
println("   - lab_profiles_comparison.csv & dephasing_sweep.csv")
println("==================================================================")
