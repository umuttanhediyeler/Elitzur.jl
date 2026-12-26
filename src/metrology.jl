module ZenoMetrology

using ..ZenoCore

export fock_fisher_benchmark,
       coherent_laser_fisher_benchmark,
       zeno_fisher_metrics,
       mutual_information_bits,
       fock_shadow_benchmark,
       coherent_laser_shadow_benchmark,
       coherent_laser_interferometer_benchmark,
       zeno_shadow_metrics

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

function fock_fisher_benchmark(hw::HardwareParams, T::Float64)
    eta = hw.detector_eff
    pd = hw.dark_count
    p_click = pd + T * eta * (1.0 - pd)
    dp_click = eta * (1.0 - pd)
    fi = (dp_click^2) / (p_click * (1.0 - p_click))
    p_abs = 1.0 - T
    return (fisher_info = fi, p_absorbed = p_abs, info_per_damage = fi / p_abs)
end

function coherent_laser_fisher_benchmark(hw::HardwareParams, T::Float64; mean_photons::Float64=1.0)
    eta = hw.detector_eff
    pd = hw.dark_count
    lam = eta * mean_photons * T + pd
    dlam = eta * mean_photons
    fi = (dlam^2) / lam
    n_abs = mean_photons * (1.0 - T)
    return (fisher_info = fi, p_absorbed = n_abs, info_per_damage = fi / n_abs)
end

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

function coherent_laser_interferometer_benchmark(hw::HardwareParams, obj::ObjectParams)
    eta = hw.detector_eff
    pd = hw.dark_count
    T = obj.transmittance
    phi = obj.phase_shift
    contrast_sq = abs2(sqrt(T) * cis(phi) - 1.0)
    best_bpd = 0.0; best_mi = 0.0; best_mu = 0.0

    for exp_val in range(-4.0, 1.2, length=90)
        mu = 10.0^exp_val
        lam0 = pd
        lam1 = eta * mu * contrast_sq + pd
        kmax = max(20, ceil(Int, max(lam0, lam1) + 10.0 * sqrt(max(lam0, lam1)) + 10))
        mi = mutual_information_bits(poisson_probs(lam0, kmax), poisson_probs(lam1, kmax))
        n_abs = mu * (1.0 - T)
        bpd = n_abs > 1e-15 ? mi / n_abs : 0.0
        if bpd > best_bpd
            best_bpd = bpd; best_mi = mi; best_mu = mu
        end
    end
    return (mutual_info = best_mi, optimal_mu = best_mu, bits_per_damage = best_bpd)
end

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
