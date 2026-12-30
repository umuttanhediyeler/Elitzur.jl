"""
Quantum and classical Fisher information, Cramer-Rao bounds, and binary shadow mutual-information benchmarks.
"""
module ZenoMetrology

using LinearAlgebra
using ..ZenoCore

export fock_fisher_benchmark,
       coherent_laser_fisher_benchmark,
       zeno_fisher_metrics,
       zeno_fisher_matrix,
       mutual_information_bits,
       fock_shadow_benchmark,
       coherent_laser_shadow_benchmark,
       coherent_laser_interferometer_benchmark,
       zeno_shadow_metrics

"""
    mutual_information_bits(p0, p1) -> Float64

Compute binary-hypothesis Shannon mutual information (bits) between outcome distributions `p0` and `p1`.
"""
function mutual_information_bits(p0, p1)
    mi = 0.0
    for i in 1:length(p0)
        a = p0[i]
        b = p1[i]
        m = 0.5 * (a + b)
        if a > 1e-15 && m > 1e-15
            mi += 0.5 * a * log2(a / m)
        end
        if b > 1e-15 && m > 1e-15
            mi += 0.5 * b * log2(b / m)
        end
    end
    return mi
end
"""
    fock_fisher_benchmark(hw, T) -> NamedTuple

Single-Fock transmittance Fisher benchmark for `hw::HardwareParams` and transmittance `T`. Returns `(fisher_info, p_absorbed, info_per_damage)`.
"""
function fock_fisher_benchmark(hw::HardwareParams, T::Float64)
    eta = hw.detector_eff
    pd = hw.dark_count
    p_click = pd + T * eta * (1.0 - pd)
    dp_click = eta * (1.0 - pd)
    fi = (dp_click^2) / (p_click * (1.0 - p_click))
    p_abs = 1.0 - T
    return (fisher_info = fi, p_absorbed = p_abs, info_per_damage = fi / p_abs)
end

"""
    coherent_laser_fisher_benchmark(hw, T; mean_photons=1.0) -> NamedTuple

Coherent laser Fisher benchmark for `hw`, transmittance `T`, and `mean_photons`. Returns `(fisher_info, p_absorbed, info_per_damage)`.
"""
function coherent_laser_fisher_benchmark(hw::HardwareParams, T::Float64; mean_photons::Float64=1.0)
    eta = hw.detector_eff
    pd = hw.dark_count
    lam = eta * mean_photons * T + pd
    dlam = eta * mean_photons
    fi = (dlam^2) / lam
    n_abs = mean_photons * (1.0 - T)
    return (fisher_info = fi, p_absorbed = n_abs, info_per_damage = fi / n_abs)
end

"""
    zeno_fisher_metrics(thetas, hw, obj) -> NamedTuple

Evaluate transmittance Fisher information, absorption, and advantage ratios for angles `thetas`, `hw`, and `obj`. Returns a named tuple of metrics.
"""
function zeno_fisher_metrics(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams)
    T = obj.transmittance
    h = min(1e-5, T / 4.0, (1.0 - T) / 4.0)
    res_center = run_zeno_protocol(thetas, hw, obj)
    probs(t) = observable_probabilities(run_zeno_protocol(thetas, hw, ObjectParams(t, obj.phase_shift)), hw)

    p_c  = observable_probabilities(res_center, hw)
    p_p1 = probs(T + h)
    p_m1 = probs(T - h)
    p_p2 = probs(T + 2h)
    p_m2 = probs(T - 2h)

    fi = 0.0
    for i in 1:4
        pk = p_c[i]
        dpk = (-p_p2[i] + 8.0 * p_p1[i] - 8.0 * p_m1[i] + p_m2[i]) / (12.0 * h)
        if pk > 1e-15
            fi += (dpk^2) / pk
        end
    end

    fock = fock_fisher_benchmark(hw, T)
    laser = coherent_laser_fisher_benchmark(hw, T)
    info_per_dmg = res_center.p_absorbed > 1e-15 ? fi / res_center.p_absorbed : 0.0

    return (
        fisher_info = fi,
        p_absorbed = res_center.p_absorbed,
        p_mirror_loss = res_center.p_mirror_loss,
        info_per_damage = info_per_dmg,
        adv_vs_fock = info_per_dmg / fock.info_per_damage,
        adv_vs_laser = info_per_dmg / laser.info_per_damage
    )
end

# 2x2 Multi-parameter Fisher Information Matrix for (T, phi)
"""
    zeno_fisher_matrix(thetas, hw, obj) -> NamedTuple

Compute the 2x2 joint Fisher matrix for `(transmittance, phase_shift)` given `thetas`, `hw`, and `obj`. Returns `(F, det, crb_T, crb_phi)`.
"""
function zeno_fisher_matrix(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams)
    T = obj.transmittance
    phi = obj.phase_shift
    hT = min(1e-5, T / 4.0, (1.0 - T) / 4.0)
    hP = 1e-5
    probs(t, ph) = observable_probabilities(run_zeno_protocol(thetas, hw, ObjectParams(t, ph); verify=false), hw)

    p_c = probs(T, phi)
    pTp1 = probs(T + hT, phi); pTm1 = probs(T - hT, phi)
    pTp2 = probs(T + 2hT, phi); pTm2 = probs(T - 2hT, phi)
    pPp1 = probs(T, phi + hP); pPm1 = probs(T, phi - hP)
    pPp2 = probs(T, phi + 2hP); pPm2 = probs(T, phi - 2hP)

    F_TT = 0.0; F_TP = 0.0; F_PP = 0.0
    for i in 1:4
        pk = p_c[i]
        if pk > 1e-15
            dT = (-pTp2[i] + 8.0 * pTp1[i] - 8.0 * pTm1[i] + pTm2[i]) / (12.0 * hT)
            dP = (-pPp2[i] + 8.0 * pPp1[i] - 8.0 * pPm1[i] + pPm2[i]) / (12.0 * hP)
            F_TT += (dT * dT) / pk
            F_TP += (dT * dP) / pk
            F_PP += (dP * dP) / pk
        end
    end
    F = [F_TT F_TP; F_TP F_PP]
    detF = F_TT * F_PP - F_TP^2
    crb_T = detF > 1e-18 ? F_PP / detF : Inf
    crb_phi = detF > 1e-18 ? F_TT / detF : Inf
    return (F = F, det = detF, crb_T = crb_T, crb_phi = crb_phi)
end

"""
    fock_shadow_benchmark(hw, T_obj) -> NamedTuple

Single-Fock binary presence/absence benchmark for `hw` and `T_obj`. Returns `(mutual_info, p_absorbed, bits_per_damage)`.
"""
function fock_shadow_benchmark(hw::HardwareParams, T_obj::Float64)
    eta = hw.detector_eff
    pd = hw.dark_count
    p0_click = pd + 1.0 * eta * (1.0 - pd)
    p1_click = pd + T_obj * eta * (1.0 - pd)
    mi = mutual_information_bits((p0_click, 1.0 - p0_click), (p1_click, 1.0 - p1_click))
    p_abs = 1.0 - T_obj
    return (mutual_info = mi, p_absorbed = p_abs, bits_per_damage = mi / p_abs)
end

function poisson_probs(lam::Float64, kmax::Int)
    probs = zeros(Float64, kmax + 1)
    if lam <= 0.0
        probs[1] = 1.0
        return probs
    end
    p = exp(-lam)
    probs[1] = p
    for k in 1:kmax
        p *= lam / k
        probs[k + 1] = p
    end
    return probs
end

"""
    coherent_laser_shadow_benchmark(hw, T_obj) -> NamedTuple

Optimize coherent laser photon flux for binary shadow detection of `T_obj` under `hw`. Returns `(mutual_info, optimal_mu, bits_per_damage)`.
"""
function coherent_laser_shadow_benchmark(hw::HardwareParams, T_obj::Float64)
    eta = hw.detector_eff
    pd = hw.dark_count
    best_bpd = 0.0; best_mi = 0.0; best_mu = 0.0

    for exp_val in range(-4.0, 0.7, length=80)
        mu = 10.0^exp_val
        lam0 = eta * mu + pd
        lam1 = eta * mu * T_obj + pd
        kmax = max(20, ceil(Int, max(lam0, lam1) + 10.0 * sqrt(max(lam0, lam1)) + 10))
        mi = mutual_information_bits(poisson_probs(lam0, kmax), poisson_probs(lam1, kmax))
        n_abs = mu * (1.0 - T_obj)
        bpd = n_abs > 1e-15 ? mi / n_abs : 0.0
        if bpd > best_bpd
            best_bpd = bpd; best_mi = mi; best_mu = mu
        end
    end
    return (mutual_info = best_mi, optimal_mu = best_mu, bits_per_damage = best_bpd)
end

# Full two-port balanced Mach-Zehnder interferometer (joint Poisson statistics of dark & bright ports)
"""
    coherent_laser_interferometer_benchmark(hw, obj) -> NamedTuple

Phase-sensitive coherent interferometer benchmark for `obj::ObjectParams` under `hw`. Returns `(mutual_info, optimal_mu, bits_per_damage)`.
"""
function coherent_laser_interferometer_benchmark(hw::HardwareParams, obj::ObjectParams)
    eta = hw.detector_eff
    pd = hw.dark_count
    T = obj.transmittance
    phi = obj.phase_shift
    dark_contrast_sq = 0.5 * abs2(sqrt(T) * cis(phi) - 1.0)
    bright_contrast_sq = 0.5 * abs2(sqrt(T) * cis(phi) + 1.0)
    best_bpd = 0.0; best_mi = 0.0; best_mu = 0.0

    for exp_val in range(-4.0, 1.0, length=80)
        mu = 10.0^exp_val
        lam_d0 = pd
        lam_b0 = 2.0 * eta * mu + pd
        lam_d1 = eta * mu * dark_contrast_sq + pd
        lam_b1 = eta * mu * bright_contrast_sq + pd

        kd_max = max(16, ceil(Int, max(lam_d0, lam_d1) + 8.0 * sqrt(max(lam_d0, lam_d1)) + 8))
        kb_max = max(16, ceil(Int, max(lam_b0, lam_b1) + 8.0 * sqrt(max(lam_b0, lam_b1)) + 8))

        pd0 = poisson_probs(lam_d0, kd_max)
        pd1 = poisson_probs(lam_d1, kd_max)
        pb0 = poisson_probs(lam_b0, kb_max)
        pb1 = poisson_probs(lam_b1, kb_max)

        mi = 0.0
        for id in 1:(kd_max + 1)
            a_d = pd0[id]; b_d = pd1[id]
            (a_d < 1e-15 && b_d < 1e-15) && continue
            for ib in 1:(kb_max + 1)
                a = a_d * pb0[ib]
                b = b_d * pb1[ib]
                m = 0.5 * (a + b)
                if a > 1e-15 && m > 1e-15
                    mi += 0.5 * a * log2(a / m)
                end
                if b > 1e-15 && m > 1e-15
                    mi += 0.5 * b * log2(b / m)
                end
            end
        end

        n_abs = mu * (1.0 - T)
        bpd = n_abs > 1e-15 ? mi / n_abs : 0.0
        if bpd > best_bpd
            best_bpd = bpd; best_mi = mi; best_mu = mu
        end
    end
    return (mutual_info = best_mi, optimal_mu = best_mu, bits_per_damage = best_bpd)
end

"""
    zeno_shadow_metrics(thetas, hw, obj) -> NamedTuple

Compute Zeno binary shadow mutual information, absorption, and classical advantage ratios for `thetas`, `hw`, and `obj`. Returns a named tuple.
"""
function zeno_shadow_metrics(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams)
    res0 = run_zeno_protocol(thetas, hw, ObjectParams(1.0, 0.0))
    res1 = run_zeno_protocol(thetas, hw, obj)
    p0 = observable_probabilities(res0, hw)
    p1 = observable_probabilities(res1, hw)
    mi = mutual_information_bits(p0, p1)
    p_abs = res1.p_absorbed
    bpd = p_abs > 1e-15 ? mi / p_abs : 0.0

    fock = fock_shadow_benchmark(hw, obj.transmittance)
    laser = coherent_laser_shadow_benchmark(hw, obj.transmittance)
    laser_mz = coherent_laser_interferometer_benchmark(hw, obj)

    return (
        mutual_info = mi,
        p_absorbed = p_abs,
        p_mirror_loss = res1.p_mirror_loss,
        bits_per_damage = bpd,
        fock_bpd = fock.bits_per_damage,
        laser_bpd = laser.bits_per_damage,
        laser_mz_bpd = laser_mz.bits_per_damage,
        adv_vs_fock = bpd / fock.bits_per_damage,
        adv_vs_laser = bpd / laser.bits_per_damage,
        adv_vs_laser_mz = bpd / laser_mz.bits_per_damage
    )
end

end
