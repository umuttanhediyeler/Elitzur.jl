if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test
using Printf

root = joinpath(@__DIR__, "..")
summary = run_multiseed_2d_experiment(joinpath(root, "configs", "imaging_2d.toml"))
res = summary.first_run
save_comparison_svg(res, joinpath(root, "results", "2d_imaging_comparison.svg"))

@testset "Asama 4B: Tam Esit Hasar + Simplex (sum=pi/2) Sonlu-M 2D Goruntuleme" begin
    @test isfile(joinpath(root, "results", "cell_phantom.pgm"))
    @test isfile(joinpath(root, "results", "2d_imaging_comparison.svg"))
    target = res.target_total_damage
    @test abs(summary.laser_dmg - target) / target < 0.02
    @test abs(summary.tb_dmg - target) / target < 0.02
    @test abs(summary.opt_dmg - target) / target < 0.02
    @test summary.tb_psnr[1] > summary.laser_psnr[1] + 2.0
    @test summary.opt_psnr[1] > summary.laser_psnr[1] + 2.0
    @test summary.opt_acc[1] >= 97.5
end

println("\n=== ASAMA 4B: TAM ESIT HASARLI (1000 FOTON) & SIMPLEX (pi/2) 2D GORUNTULEME ===")
@printf("Tohum: %d | Sure: %.2f s | Sonlu-M Bayes MSE Iyilestirme: %+.2f%%\n\n",
        summary.n_seeds, summary.elapsed_sec, summary.mse_improvement_pct)
@printf("%-22s | %-11s | %-14s | %-18s | %-18s\n",
        "Yontem", "Foton/Pksl", "Ort. Hasar", "PSNR (dB)", "Hucre Dogruluk")
println("-"^96)
@printf("%-22s | %-11.2f | %-14.1f | %6.2f +/- %-5.2f   | %6.2f%% +/- %-4.2f%%\n",
        res.laser_metrics.method, res.laser_metrics.photons_per_pixel, summary.laser_dmg,
        summary.laser_psnr[1], summary.laser_psnr[2], summary.laser_acc[1], summary.laser_acc[2])
@printf("%-22s | %-11.2f | %-14.1f | %6.2f +/- %-5.2f   | %6.2f%% +/- %-4.2f%%\n",
        res.textbook_metrics.method, res.textbook_metrics.photons_per_pixel, summary.tb_dmg,
        summary.tb_psnr[1], summary.tb_psnr[2], summary.tb_acc[1], summary.tb_acc[2])
@printf("%-22s | %-11.2f | %-14.1f | %6.2f +/- %-5.2f   | %6.2f%% +/- %-4.2f%%\n",
        res.opt_metrics.method, res.opt_metrics.photons_per_pixel, summary.opt_dmg,
        summary.opt_psnr[1], summary.opt_psnr[2], summary.opt_acc[1], summary.opt_acc[2])
