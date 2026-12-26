module ZenoOptimizer

using LinearAlgebra
using Base.Threads
using ..ZenoCore
using ..ZenoMetrology

export OptimizationResult,
       MultiToneOptResult,
       JointOptResult,
       optimize_zeno_angles,
       optimize_multitone_zeno_angles,
       optimize_joint_N_and_angles,
       find_peak_cycle_count

struct OptimizationResult
    thetas::Vector{Float64}
    bits_per_damage::Float64
    mutual_info::Float64
    p_absorbed::Float64
    p_mirror_loss::Float64
    adv_vs_laser::Float64
    adv_vs_fock::Float64
    gain_vs_textbook_pct::Float64
    max_trace_error::Float64
    min_mi_enforced::Float64
    converged::Bool
end

struct MultiToneOptResult
    thetas::Vector{Float64}
    textbook_expected_mse::Float64
    opt_expected_mse::Float64
    mse_improvement_pct::Float64
    max_trace_error::Float64
    converged::Bool
end

struct JointOptResult
    best_N::Int
    best_result::OptimizationResult
    candidates::Vector{Tuple{Int, OptimizationResult}}
end

const THETA_MIN = 1e-5
const THETA_MAX = π / 2

@inline function sigmoid(u::Float64)
    return u >= 0.0 ? 1.0 / (1.0 + exp(-u)) : exp(u) / (1.0 + exp(u))
end

@inline function inv_sigmoid(y::Float64)
    yc = clamp(y, 1e-9, 1.0 - 1e-9)
    return log(yc / (1.0 - yc))
end

function u_to_thetas(u::Vector{Float64})
    span = THETA_MAX - THETA_MIN
    return [THETA_MIN + span * sigmoid(uk) for uk in u]
end

function thetas_to_u(thetas::AbstractVector{Float64})
    span = THETA_MAX - THETA_MIN
    return [inv_sigmoid((th - THETA_MIN) / span) for th in thetas]
end

function smooth_u_to_thetas(c::Vector{Float64}, N::Int)
    base = (π / 2) / N
    thetas = Vector{Float64}(undef, N)
    for k in 1:N
        x = N > 1 ? 2.0 * (k - 1) / (N - 1) - 1.0 : 0.0
        val = c[1] + c[2] * x + c[3] * (x^2) + c[4] * (x^3) + c[5] * (x^4) + c[6] * (x^5)
        thetas[k] = clamp(base * 2.5 * sigmoid(val), THETA_MIN, THETA_MAX)
    end
    return thetas
end

function simplex_c_to_thetas(c::Vector{Float64}, N::Int)
    logits = Vector{Float64}(undef, N)
    for k in 1:N
        x = N > 1 ? 2.0 * (k - 1) / (N - 1) - 1.0 : 0.0
        logits[k] = c[1] * x + c[2] * (x^2) + c[3] * (x^3) + c[4] * (x^4) + c[5] * (x^5)
    end
    m = maximum(logits)
    w = [exp(clamp(l - m, -30.0, 0.0)) for l in logits]
    s = sum(w)
    return [(π / 2) * (wk / s) for wk in w]
end

function fast_eval(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams)
    res0 = run_zeno_protocol(thetas, hw, ObjectParams(1.0, 0.0); verify=false)
    res1 = run_zeno_protocol(thetas, hw, obj; verify=false)
    p0 = observable_probabilities(res0, hw)
    p1 = observable_probabilities(res1, hw)
    mi = mutual_information_bits(p0, p1)
    p_abs = res1.p_absorbed
    bpd = p_abs > 1e-12 ? mi / p_abs : 0.0
    return bpd, mi, p_abs
end

function fast_bpd(thetas::AbstractVector{Float64}, hw::HardwareParams, obj::ObjectParams, min_mi::Float64)
    bpd, mi, _ = fast_eval(thetas, hw, obj)
    if min_mi > 0.0 && mi < min_mi
        violation = min_mi - mi
        return bpd - 1e6 * (violation^2) - 1e3 * violation
    end
    return bpd
end

function exact_multinomial_mmse(M::Int, tones::Vector{Float64}, fracs::Vector{Float64},
                                probs_per_tone::Vector{NTuple{4, Float64}})
    nT = length(tones)
    fact_M = factorial(M)
    mse = 0.0
    for c1 in 0:M
        f1 = factorial(c1)
        for c2 in 0:(M - c1)
            f12 = f1 * factorial(c2)
            for c3 in 0:(M - c1 - c2)
                c4 = M - c1 - c2 - c3
                coeff = fact_M / (f12 * factorial(c3) * factorial(c4))
                denom = 0.0; num_T = 0.0; num_T2 = 0.0
                for m in 1:nT
                    p = probs_per_tone[m]
                    lik = coeff * (p[1]^c1) * (p[2]^c2) * (p[3]^c3) * (p[4]^c4)
                    w = fracs[m] * lik
                    denom += w
                    num_T += w * tones[m]
                    num_T2 += w * (tones[m]^2)
                end
                if denom > 1e-18
                    t_hat = num_T / denom
                    mse += max(0.0, num_T2 - denom * (t_hat^2))
                end
            end
        end
    end
    return mse
end

function finite_M_expected_mse(thetas::AbstractVector{Float64}, hw::HardwareParams,
                               tones::Vector{Float64}, fracs::Vector{Float64},
                               damage_per_pixel_avg::Float64)
    nT = length(tones)
    probs_per_tone = Vector{NTuple{4, Float64}}(undef, nT)
    avg_abs = 0.0
    for m in 1:nT
        res = run_zeno_protocol(thetas, hw, ObjectParams(tones[m], 0.0); verify=false)
        probs_per_tone[m] = observable_probabilities(res, hw)
        avg_abs += fracs[m] * res.p_absorbed
    end
    avg_abs <= 1e-12 && return 1.0

    M_exact = clamp(damage_per_pixel_avg / avg_abs, 1.0, 12.0)
    M0 = floor(Int, M_exact)
    p_hi = M_exact - M0

    mse0 = exact_multinomial_mmse(M0, tones, fracs, probs_per_tone)
    if p_hi > 1e-6 && M0 < 12
        mse1 = exact_multinomial_mmse(M0 + 1, tones, fracs, probs_per_tone)
        return (1.0 - p_hi) * mse0 + p_hi * mse1
    end
    return mse0
end

function central_gradient!(g::Vector{Float64}, f, u::Vector{Float64}; h::Float64=1e-5)
    for i in eachindex(u)
        ui = u[i]
        u[i] = ui + h
        fp = f(u)
        u[i] = ui - h
        fm = f(u)
        u[i] = ui
        g[i] = (fp - fm) / (2.0 * h)
    end
    return g
end

function bfgs_minimize(f, u0::Vector{Float64}; max_iter::Int=120, gtol::Float64=1e-7)
    n = length(u0)
    u = copy(u0)
    H = Matrix{Float64}(I, n, n)
    g = zeros(Float64, n)
    fx = f(u)
    central_gradient!(g, f, u)
    converged = false

    for _ in 1:max_iter
        if norm(g, Inf) < gtol
            converged = true
            break
        end
        p = -(H * g)
        gp = dot(g, p)
        if gp >= 0.0 || !isfinite(gp)
            H = Matrix{Float64}(I, n, n)
            p = -g
            gp = dot(g, p)
        end

        alpha = 1.0
        u_new = u .+ alpha .* p
        fx_new = f(u_new)
        ls_ok = false
        for _ in 1:25
            if isfinite(fx_new) && fx_new <= fx + 1e-4 * alpha * gp
                ls_ok = true
                break
            end
            alpha *= 0.5
            u_new = u .+ alpha .* p
            fx_new = f(u_new)
        end
        !ls_ok && break

        s = u_new .- u
        g_new = zeros(Float64, n)
        central_gradient!(g_new, f, u_new)
        y = g_new .- g

        sy = dot(s, y)
        if sy > 1e-12 * norm(s) * norm(y)
            rho_inv = 1.0 / sy
            Hy = H * y
            yHy = dot(y, Hy)
            H = H .+ (sy + yHy) * (rho_inv^2) .* (s * transpose(s)) .- rho_inv .* (Hy * transpose(s) .+ s * transpose(Hy))
        end

        u = u_new; fx = fx_new; g = g_new
    end
    return u, fx, converged
end

function optimize_zeno_angles(N::Int, hw::HardwareParams, obj::ObjectParams;
                              min_mi::Float64=0.0, min_mi_ratio::Float64=0.50)
    textbook_thetas = fill((π / 2) / N, N)
    textbook_m = zeno_shadow_metrics(textbook_thetas, hw, obj)
    eff_min_mi = max(min_mi, min_mi_ratio * textbook_m.mutual_info)

    best_thetas = copy(textbook_thetas)
    best_bpd = textbook_m.bits_per_damage
    best_conv = false

    if N <= 30
        init_profiles = [
            textbook_thetas,
            fill((π / 3) / N, N),
            [clamp(((π / 2) / N) * (0.6 + 0.8 * abs(2.0 * (k - 1) / max(1, N - 1) - 1.0)), THETA_MIN, THETA_MAX) for k in 1:N]
        ]
        obj_fn(u) = -fast_bpd(u_to_thetas(u), hw, obj, eff_min_mi)
        for prof in init_profiles
            u_opt, _, conv = bfgs_minimize(obj_fn, thetas_to_u(prof))
            th_cand = u_to_thetas(u_opt)
            bpd_cand, mi_cand, pabs_cand = fast_eval(th_cand, hw, obj)
            if mi_cand >= eff_min_mi - 1e-4 && pabs_cand >= 1e-7 && bpd_cand > best_bpd
                best_bpd = bpd_cand; best_thetas = th_cand; best_conv = conv
            end
        end
    else
        init_cs = [
            [inv_sigmoid(1.0 / 2.5), 0.0, 0.0, 0.0, 0.0, 0.0],
            [inv_sigmoid(0.65 / 2.5), 0.0, 0.3, 0.0, 0.0, 0.0],
            [inv_sigmoid(0.50 / 2.5), 0.1, 0.6, 0.0, 0.0, 0.0]
        ]
        obj_fn_s(c) = -fast_bpd(smooth_u_to_thetas(c, N), hw, obj, eff_min_mi)
        for c0 in init_cs
            c_opt, _, conv = bfgs_minimize(obj_fn_s, c0; max_iter=80)
            th_cand = smooth_u_to_thetas(c_opt, N)
            bpd_cand, mi_cand, pabs_cand = fast_eval(th_cand, hw, obj)
            if mi_cand >= eff_min_mi - 1e-4 && pabs_cand >= 1e-7 && bpd_cand > best_bpd
                best_bpd = bpd_cand; best_thetas = th_cand; best_conv = conv
            end
        end
    end

    res_verify = run_zeno_protocol(best_thetas, hw, obj; verify=true)
    obs_probs = observable_probabilities(res_verify, hw)
    abs(sum(obs_probs) - 1.0) > 1e-12 && error("Detector probabilities deviated from 1!")

    final_m = zeno_shadow_metrics(best_thetas, hw, obj)
    gain_pct = 100.0 * (final_m.bits_per_damage / textbook_m.bits_per_damage - 1.0)

    return OptimizationResult(
        best_thetas, final_m.bits_per_damage, final_m.mutual_info,
        final_m.p_absorbed, final_m.p_mirror_loss, final_m.adv_vs_laser,
        final_m.adv_vs_fock, gain_pct, res_verify.max_trace_error, eff_min_mi, best_conv
    )
end

function optimize_multitone_zeno_angles(N::Int, hw::HardwareParams,
                                        tones::Vector{Float64}, fracs::Vector{Float64},
                                        damage_per_pixel_avg::Float64)
    tb_thetas = fill((π / 2) / N, N)
    tb_mse = finite_M_expected_mse(tb_thetas, hw, tones, fracs, damage_per_pixel_avg)

    init_cs = [
        zeros(Float64, 5),
        [0.0, 0.6, 0.0, 0.0, 0.0],
        [0.4, 0.4, 0.0, 0.0, 0.0]
    ]
    obj_fn(c) = finite_M_expected_mse(simplex_c_to_thetas(c, N), hw, tones, fracs, damage_per_pixel_avg)

    best_thetas = copy(tb_thetas)
    best_mse = tb_mse
    best_conv = false

    for c0 in init_cs
        c_opt, _, conv = bfgs_minimize(obj_fn, c0; max_iter=60)
        th_cand = simplex_c_to_thetas(c_opt, N)
        mse_cand = finite_M_expected_mse(th_cand, hw, tones, fracs, damage_per_pixel_avg)
        if isfinite(mse_cand) && mse_cand < best_mse
            best_mse = mse_cand; best_thetas = th_cand; best_conv = conv
        end
    end

    max_err = maximum(run_zeno_protocol(best_thetas, hw, ObjectParams(T, 0.0); verify=true).max_trace_error for T in tones)
    improv_pct = 100.0 * (1.0 - best_mse / tb_mse)
    return MultiToneOptResult(best_thetas, tb_mse, best_mse, improv_pct, max_err, best_conv)
end

function optimize_joint_N_and_angles(N_candidates::Vector{Int}, hw::HardwareParams, obj::ObjectParams;
                                     min_mi_ratio::Float64=0.50)
    results = Vector{Tuple{Int, OptimizationResult}}(undef, length(N_candidates))
    @threads for i in eachindex(N_candidates)
        N = N_candidates[i]
        results[i] = (N, optimize_zeno_angles(N, hw, obj; min_mi_ratio=min_mi_ratio))
    end
    best_idx = argmax([r[2].bits_per_damage for r in results])
    return JointOptResult(results[best_idx][1], results[best_idx][2], results)
end

function find_peak_cycle_count(N_list::AbstractVector{Int}, hw::HardwareParams, obj::ObjectParams)
    rows = NamedTuple[]
    best_N = N_list[1]; best_bpd = -1.0
    for N in N_list
        m = zeno_shadow_metrics(fill((π / 2) / N, N), hw, obj)
        push!(rows, (N=N, bpd=m.bits_per_damage, mi=m.mutual_info, p_abs=m.p_absorbed, p_loss=m.p_mirror_loss, adv_laser=m.adv_vs_laser))
        if m.bits_per_damage > best_bpd
            best_bpd = m.bits_per_damage; best_N = N
        end
    end
    return (peak_N = best_N, peak_bpd = best_bpd, table = rows)
end

end
