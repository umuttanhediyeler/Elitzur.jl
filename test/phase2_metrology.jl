if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test

@testset "Phase 2: Metrology, Laser, Phase-Contrast & Classical Limit Collapse" begin
    hw_ideal = HardwareParams(0.0, 1.0, 0.0, 0.0)
    @test isapprox(coherent_laser_shadow_benchmark(hw_ideal, 0.0).bits_per_damage, 0.5, atol=1e-3)
    @test isapprox(coherent_laser_interferometer_benchmark(hw_ideal, ObjectParams(0.0, 0.0)).bits_per_damage, 0.5976, atol=0.002)
    @test isapprox(fock_shadow_benchmark(hw_ideal, 0.0).bits_per_damage, 1.0, atol=1e-12)

    zeno_ideal = zeno_shadow_metrics(fill((π / 2) / 50, 50), hw_ideal, ObjectParams(0.0, 0.0))
    @test zeno_ideal.adv_vs_fock > 20.0
    @test zeno_ideal.adv_vs_laser > 40.0

    # Klasik sinir 1: N = 1
    @test isapprox(zeno_shadow_metrics([π / 2], hw_ideal, ObjectParams(0.25, 0.0)).adv_vs_fock, 1.0, atol=1e-12)

    # Klasik sinir 2: Tam faz bozulmasi (dephasing = 1.0) altinda Zeno rejimi coker
    # (Evrensel klasik tek-foton tavani <= 1.0 bit/damage ve Fisher <= tek-Fock siniri)
    hw_incoh = HardwareParams(0.0, 1.0, 0.0, 1.0)
    for N in (5, 20, 50)
        th = fill((π / 2) / N, N)
        @test zeno_shadow_metrics(th, hw_incoh, ObjectParams(0.0, 0.0)).adv_vs_fock <= 1.0 + 1e-9
        for T in (0.0, 0.25, 0.60)
            @test zeno_shadow_metrics(th, hw_incoh, ObjectParams(T, 0.0)).bits_per_damage <= 1.0 + 1e-9
        end
        @test zeno_fisher_metrics(th, hw_incoh, ObjectParams(0.25, 0.0)).adv_vs_fock <= 1.0 + 1e-9
    end

    th15 = fill((π / 2) / 15, 15)
    @test zeno_shadow_metrics(th15, HardwareParams(0.001, 0.90, 1e-4), ObjectParams(0.10, 0.0)).bits_per_damage >
          zeno_shadow_metrics(th15, HardwareParams(0.010, 0.90, 1e-4), ObjectParams(0.10, 0.0)).bits_per_damage
end
