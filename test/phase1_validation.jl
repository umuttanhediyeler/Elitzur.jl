if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test

@testset "Phase 1: Analytical Physics Validation" begin
    N = 50; thetas = fill((π / 2) / N, N); ideal_hw = HardwareParams(0.0)
    res_empty = run_zeno_protocol(thetas, ideal_hw, ObjectParams(1.0, 0.0))
    @test isapprox(res_empty.p_det1, 1.0, atol=1e-12)
    @test isapprox(res_empty.p_absorbed, 0.0, atol=1e-12)
    res_opaque = run_zeno_protocol(thetas, ideal_hw, ObjectParams(0.0, 0.0))
    kwiat_exact = cos((π / 2) / N)^(2N)
    @test isapprox(res_opaque.p_det0, kwiat_exact, atol=1e-12)
    @test isapprox(res_opaque.p_absorbed, 1.0 - kwiat_exact, atol=1e-12)
end
