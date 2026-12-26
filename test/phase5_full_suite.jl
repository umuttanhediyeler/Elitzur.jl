if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test
using Random
using Printf

root = joinpath(@__DIR__, "..")
prof_snspd = load_lab_profile(joinpath(root, "configs", "frontier_photonics_lab.toml"))
prof_spad  = load_lab_profile(joinpath(root, "configs", "standard_university_lab.toml"))
hw_snspd = prof_snspd.hw
hw_spad  = prof_spad.hw

N_cands = [5, 10, 20, 40, 80, 150, 300, 600, 1000, 1500, 2200, 3000]
j_snspd = optimize_joint_N_and_angles(N_cands, hw_snspd, ObjectParams(0.25, 0.0); min_mi_ratio=0.50)
j_spad  = optimize_joint_N_and_angles(N_cands, hw_spad,  ObjectParams(0.25, 0.0); min_mi_ratio=0.50)

deph_grid = [0.0, 0.0005, 0.002, 0.01, 0.03, 0.08, 0.20, 0.50]
deph_rows = run_dephasing_sweep(hw_snspd, 20, ObjectParams(0.10, 0.0), deph_grid)
save_dephasing_csv(deph_rows, joinpath(root, "results", "dephasing_sweep.csv"))

# Protokol Recetesi (JSON + ham yogunluk matrisi) ve Fisher Bilgisi Egrisi (CSV + SVG)
recipe_obj = ObjectParams(0.25, 0.0)
opt_recipe_20 = optimize_zeno_angles(20, hw_snspd, recipe_obj; min_mi_ratio=0.50)
recipe_json_path = joinpath(root, "results", "protocol_recipe.json")
export_protocol_recipe_json(recipe_json_path, prof_snspd, recipe_obj, opt_recipe_20, j_snspd)

fisher_N_grid = [1, 2, 5, 10, 15, 20, 30, 40, 60, 80, 100, 150, 200, 300]
fisher_rows = run_fisher_info_curve(hw_snspd, recipe_obj, fisher_N_grid)
fisher_csv_path = joinpath(root, "results", "fisher_info_curve.csv")
fisher_svg_path = joinpath(root, "results", "fisher_info_per_damage.svg")
save_fisher_info_csv(fisher_rows, fisher_csv_path)
save_fisher_info_svg(fisher_rows, fisher_svg_path)

@testset "Phase 5: Phase-Contrast, Interior Peak N*, Recipe JSON, Fisher SVG, Stress Test & PGM" begin
    @test isfile(joinpath(root, "results", "dephasing_sweep.csv"))
    @test isfile(recipe_json_path)
    @test isfile(fisher_csv_path)
    @test isfile(fisher_svg_path)
    @test occursin("final_density_matrix_object", read(recipe_json_path, String))
    @test deph_rows[1].opt_bpd > deph_rows[end].opt_bpd
    @test maximum(r.adv_vs_laser for r in fisher_rows) > 1.25
    @test maximum(r.adv_vs_fock for r in fisher_rows) <= 1.0 + 1e-3

    phase_cell = ObjectParams(0.95, 0.40)
    opt_phase = optimize_zeno_angles(20, hw_snspd, phase_cell; min_mi_ratio=0.50)
    m_phase = zeno_shadow_metrics(opt_phase.thetas, hw_snspd, phase_cell)
    @test m_phase.adv_vs_laser > 100.0
    @test m_phase.adv_vs_laser_mz > 5.0
    @test opt_phase.max_trace_error < 1e-12

    @test j_spad.best_N < maximum(N_cands)
    @test j_snspd.best_N < maximum(N_cands)

    rng = MersenneTwister(2026)
    max_stress_err = 0.0
    for _ in 1:200
        N = rand(rng, 2:30)
        gamma = rand(rng) * 0.08
        eta = 0.30 + rand(rng) * 0.70
        pd = 10.0^(-6.0 + 4.0 * rand(rng))
        deph = rand(rng) * 0.05
        T = rand(rng) * 0.95
        phi = (rand(rng) - 0.5) * π
        th = rand(rng, N) .* (π / (2 * N))

        hw1 = HardwareParams(gamma, eta, pd, deph)
        obj = ObjectParams(T, phi)
        res = run_zeno_protocol(th, hw1, obj; verify=true)
        max_stress_err = max(max_stress_err, res.max_trace_error)

        probs = observable_probabilities(res, hw1)
        @test abs(sum(probs) - 1.0) < 1e-12
        @test all(p -> p >= -1e-15, probs)

        hw_worse = HardwareParams(min(0.95, gamma + 0.02), eta, pd, deph)
        mi1 = zeno_shadow_metrics(th, hw1, obj).mutual_info
        mi2 = zeno_shadow_metrics(th, hw_worse, obj).mutual_info
        @test mi1 >= mi2 - 1e-10
    end
    @test max_stress_err < 1e-12

    ph = create_cell_phantom(40)
    tmp_pgm = joinpath(root, "results", "test_roundtrip.pgm")
    save_pgm(tmp_pgm, ph)
    ph_loaded = load_pgm(tmp_pgm)
    @test size(ph) == size(ph_loaded)
    @test maximum(abs.(ph .- ph_loaded)) <= 1.0 / 255.0 + 1e-9
    rm(tmp_pgm; force=true)
end

println("\n=== 1. TRANSPARENT LIVE CELL (T=95%, phi=0.40 rad, SNSPD) - FAIR PHASE-CONTRAST COMPARISON ===")
phase_obj = ObjectParams(0.95, 0.40)
tb_p = zeno_shadow_metrics(fill((π / 2) / 20, 20), hw_snspd, phase_obj)
opt_p = optimize_zeno_angles(20, hw_snspd, phase_obj; min_mi_ratio=0.50)
m_opt_p = zeno_shadow_metrics(opt_p.thetas, hw_snspd, phase_obj)
@printf("Classical Laser (Intensity Camera)     : %.4f bit/damage\n", tb_p.laser_bpd)
@printf("Classical Phase-Contrast Laser (MZ/Homo.) : %.4f bit/damage\n", tb_p.laser_mz_bpd)
@printf("Fixed-Angle Zeno (N=20)              : %.4f bit/damage (%.2fx Phase-Contrast | %.0fx Intensity)\n",
        tb_p.bits_per_damage, tb_p.adv_vs_laser_mz, tb_p.adv_vs_laser)
@printf("Optimized Zeno (BFGS, N=20)           : %.4f bit/damage (%.2fx Phase-Contrast | %.0fx Intensity | %+.2f%%)\n",
        m_opt_p.bits_per_damage, m_opt_p.adv_vs_laser_mz, m_opt_p.adv_vs_laser, opt_p.gain_vs_textbook_pct)

println("\n=== 2. ORTAK (N*, theta*) GERCEK IC ZIRVE SECIMI (N in [$(first(N_cands))..$(last(N_cands))], T=25%) ===")
@printf("%-42s | %-5s | %-10s | %-9s | %-9s\n", "Lab Profile", "N*", "Opt B/H", "Damage(%)", "vs Laser")
println("-"^86)
for (lbl, jr) in (("Frontier Photonics Lab (SNSPD)", j_snspd),
                  ("Standard University Lab (SPAD)", j_spad))
    r = jr.best_result
    @printf("%-42s | %-5d | %-10.4f | %-9.2f | %7.2fx\n",
            lbl, jr.best_N, r.bits_per_damage, 100 * r.p_absorbed, r.adv_vs_laser)
end

println("\n=== 3. OPTIMAL PROTOCOL RECIPE (SNSPD, N=20, T=25% -> results/protocol_recipe.json) ===")
@printf("%-6s | %-12s | %-12s | %-14s\n", "Dongu", "Aci (deg)", "Aci (rad)", "Kumulatif (deg)")
println("-"^52)
let cum_deg = 0.0
    for (k, th) in enumerate(opt_recipe_20.thetas)
        d = rad2deg(th)
        cum_deg += d
        @printf("%-6d | %-12.3f | %-12.6f | %-14.2f\n", k, d, th, cum_deg)
    end
end
