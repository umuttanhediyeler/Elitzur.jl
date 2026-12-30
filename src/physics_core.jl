"""
Core open-quantum-system Kraus evolution engine, parameter types, and detector probability models.
"""
module ZenoCore

using LinearAlgebra

export HardwareParams, ObjectParams, SimulationResult, run_zeno_protocol, observable_probabilities
"""
    HardwareParams(mirror_loss, detector_eff=1.0, dark_count=0.0, dephasing=0.0)

Open-system optical cavity and detector parameters (`mirror_loss`, `detector_eff`, `dark_count`, `dephasing`).
"""
struct HardwareParams
    mirror_loss::Float64
    detector_eff::Float64
    dark_count::Float64
    dephasing::Float64
end

HardwareParams(mirror_loss::Float64) = HardwareParams(mirror_loss, 1.0, 0.0, 0.0)
HardwareParams(mirror_loss::Float64, detector_eff::Float64, dark_count::Float64) =
    HardwareParams(mirror_loss, detector_eff, dark_count, 0.0)
"""
    ObjectParams(transmittance, phase_shift)

Optical properties of an interrogated sample pixel: intensity `transmittance` in `[0, 1]` and `phase_shift` in radians.
"""
struct ObjectParams
    transmittance::Float64
    phase_shift::Float64
end
"""
    SimulationResult

Output of [`run_zeno_protocol`](@ref) storing `p_det0`, `p_det1`, `p_absorbed`, `p_mirror_loss`, `max_trace_error`, and `rho_final`.
"""
struct SimulationResult
    p_det0::Float64
    p_det1::Float64
    p_absorbed::Float64
    p_mirror_loss::Float64
    max_trace_error::Float64
    rho_final::Matrix{ComplexF64}
end

function check_physical_invariants(rho::Matrix{ComplexF64}, p_abs::Float64, p_loss::Float64; tol=1e-12)
    trace_total = real(tr(rho)) + p_abs + p_loss
    trace_err = abs(trace_total - 1.0)
    if trace_err > tol
        error("Fizik yasasi ihlali: Olasilik toplami 1 den sapti (hata = $trace_err)")
    end

    herm_err = norm(rho - adjoint(rho))
    if herm_err > tol
        error("Fizik yasasi ihlali: Intensity matrisi Hermisyen degil (hata = $herm_err)")
    end

    min_eig = minimum(eigvals(Hermitian(rho)))
    if min_eig < -tol
        error("Fizik yasasi ihlali: Negatif ozdeger tespit edildi ($min_eig)")
    end

    return trace_err
end
"""
    run_zeno_protocol(thetas, hw, obj; verify=true) -> SimulationResult

Simulate an open-system Quantum Zeno sequence via Kraus evolution. Arguments: beam-splitter angles `thetas`, `hw::HardwareParams`, `obj::ObjectParams`, and optional invariant check `verify`. Returns a [`SimulationResult`](@ref).
"""
function run_zeno_protocol(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams; verify::Bool=true)
    T = obj.transmittance
    phi = obj.phase_shift
    gamma = hw.mirror_loss
    deph = hw.dephasing

    rho = ComplexF64[1.0 0.0; 0.0 0.0]
    p_abs = 0.0
    p_loss = 0.0
    max_err = 0.0

    K_obj = ComplexF64[1.0 0.0; 0.0 sqrt(T) * cis(phi)]
    K_obj_adj = adjoint(K_obj)

    for theta in thetas
        c, s = cos(theta), sin(theta)
        U = ComplexF64[c -s; s c]
        rho = U * rho * adjoint(U)

        p_abs += (1.0 - T) * real(rho[2, 2])
        rho = K_obj * rho * K_obj_adj

        if deph > 0.0
            rho[1, 2] *= (1.0 - deph)
            rho[2, 1] *= (1.0 - deph)
        end

        p_loss += gamma * real(tr(rho))
        rho .*= (1.0 - gamma)

        if verify
            err = check_physical_invariants(rho, p_abs, p_loss)
            max_err = max(max_err, err)
        end
    end

    return SimulationResult(
        real(rho[1, 1]),
        real(rho[2, 2]),
        p_abs,
        p_loss,
        max_err,
        rho
    )
end
"""
    observable_probabilities(res, hw) -> NTuple{4, Float64}

Map ideal probabilities in `res::SimulationResult` through detector efficiency and dark counts in `hw::HardwareParams`. Returns `(p00, p10, p01, p11)`.
"""
function observable_probabilities(res::SimulationResult, hw::HardwareParams)
    eta = hw.detector_eff
    pd = hw.dark_count

    p0 = res.p_det0
    p1 = res.p_det1
    p_no = res.p_absorbed + res.p_mirror_loss

    q_no = 1.0 - pd
    q_miss = (1.0 - eta) * q_no
    q_hit = 1.0 - q_miss

    P10 = p0 * q_hit * q_no  + p1 * q_miss * pd   + p_no * pd * q_no
    P01 = p0 * q_miss * pd   + p1 * q_hit * q_no  + p_no * q_no * pd
    P11 = p0 * q_hit * pd    + p1 * pd * q_hit    + p_no * pd * pd
    P00 = p0 * q_miss * q_no + p1 * q_no * q_miss + p_no * q_no * q_no

    return (P10, P01, P11, P00)
end

end
