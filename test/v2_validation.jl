using Test
using LinearAlgebra

@testset "v2.0 Scientific Validation (Simplex, Two-Port MZ, 2x2 Fisher)" begin
    hw_ideal = HardwareParams(0.0, 0.0, 1.0, 0.0)
    hw_lab = HardwareParams(0.0005, 0.0002, 0.95, 1e-6)
    obj = ObjectParams(0.85, 0.35)

    for N in (10, 40)
        opt = optimize_zeno_angles(N, hw_lab, obj)
        @test isapprox(sum(opt.thetas), π / 2; atol=1e-12)
        @test all(th -> th > 0.0, opt.thetas)
        res_empty = run_zeno_protocol(opt.thetas, hw_ideal, ObjectParams(1.0, 0.0))
        p_empty = observable_probabilities(res_empty, hw_ideal)
        @test isapprox(p_empty[2], 0.0; atol=1e-10)
        @test isapprox(maximum(p_empty), 1.0; atol=1e-10)
    end

    mz = coherent_laser_interferometer_benchmark(hw_lab, obj)
    @test mz.bits_per_damage > 0.0 && isfinite(mz.bits_per_damage)

    fm = zeno_fisher_matrix(fill((π / 2) / 15, 15), hw_lab, obj)
    @test isapprox(fm.F[1, 2], fm.F[2, 1]; atol=1e-12)
    @test fm.F[1, 1] >= 0.0 && fm.F[2, 2] >= 0.0
    @test fm.det >= -1e-12
end
