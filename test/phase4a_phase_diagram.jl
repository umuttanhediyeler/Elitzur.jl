if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test
using Printf

root = joinpath(@__DIR__, "..")
report = run_phase_diagram_sweep(joinpath(root, "configs", "phase_diagram_sweep.toml"))
save_phase_diagram_csv(report, joinpath(root, "results", "phase_diagram.csv"))
save_phase_diagram_svg(report, joinpath(root, "results", "phase_diagram_heatmap.svg"))

profile_paths = [
    joinpath(root, "configs", "ideal_theory.toml"),
    joinpath(root, "configs", "frontier_photonics_lab.toml"),
    joinpath(root, "configs", "standard_university_lab.toml")
]
lab_rows = compare_lab_profiles(profile_paths, [0.0, 0.40], joinpath(root, "results", "lab_profiles_comparison.csv"))

@testset "Asama 4A: Iki Bolgeli Faz Diyagrami (Zeno >=1x vs Klasik <1x) ve SVG" begin
    @test report.max_trace_error < 1e-12
    @test all(c -> c.opt_bpd >= c.textbook_bpd - 1e-9, report.grid)
    @test all(c -> c.opt_p_abs >= 1e-7, report.grid)
    @test all(r -> r.p_abs >= 1e-4 && r.mi > 0.1, lab_rows)
    # Haritada hem Zeno kazanan (>=1x) hem klasik kazanan (<1x) bolgeler gorunmeli
    @test 0.0 < report.zeno_win_pct < 100.0
    @test isfile(joinpath(root, "results", "phase_diagram.csv"))
    @test isfile(joinpath(root, "results", "phase_diagram_heatmap.svg"))
    @test isfile(joinpath(root, "results", "lab_profiles_comparison.csv"))
end

println("\n=== ASAMA 4A: IKI BOLGELI FAZ DIYAGRAMI (Dephasing = $(report.dephasing), N = $(report.N)) ===")
@printf("Cekirdek: %d | Sure: %.2f s | Max Sapma: %.3e | Anomali: %d/%d\n",
        report.threads_used, report.elapsed_sec, report.max_trace_error,
        report.anomalies_detected, report.anomalies_healed)
@printf("Zeno Kazandi (>=1x): %.1f%% | Klasik Kazandi (<1x): %.1f%%\n",
        report.zeno_win_pct, 100.0 - report.zeno_win_pct)
