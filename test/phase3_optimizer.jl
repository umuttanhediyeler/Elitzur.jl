if !isdefined(Main, :Elitzur)
    include(joinpath(@__DIR__, "..", "src", "Elitzur.jl"))
end
using .Elitzur
using Test

hw_real = HardwareParams(0.005, 0.90, 1e-4)

@testset "Asama 3: Matematiksel Optimizasyon ve Zirve Dongu Dogrulamasi" begin
    for T_val in (0.0, 0.40)
        obj = ObjectParams(T_val, 0.0)
        tb = zeno_shadow_metrics(fill((π / 2) / 10, 10), hw_real, obj)
        opt = optimize_zeno_angles(10, hw_real, obj)
        @test opt.bits_per_damage >= tb.bits_per_damage - 1e-9
        @test opt.max_trace_error < 1e-12
        @test all(th -> 0.0 < th <= π / 2, opt.thetas)
    end
    sweep = find_peak_cycle_count([10, 50, 100, 150, 200, 300, 500], hw_real, ObjectParams(0.0, 0.0))
    @test sweep.peak_N < 500
    @test sweep.table[end].bpd < sweep.peak_bpd
end
