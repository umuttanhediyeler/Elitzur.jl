"""
Zero-dependency 2D equal-damage in-silico biological imaging, PGM I/O, and multi-seed benchmark pipelines.
"""
module ZenoImaging2D

using TOML
using Random
using Printf
using Statistics
using Base.Threads
using ..ZenoCore
using ..ZenoMetrology
using ..ZenoOptimizer
using ..ZenoPhaseDiagram

export ImagingMetrics, ImagingExperimentResult, MultiSeedSummary,
       create_cell_phantom, save_pgm, load_pgm,
       run_2d_imaging_experiment, run_multiseed_2d_experiment, save_comparison_svg
"""
    ImagingMetrics

Reconstruction metrics for one imaging method (`method`, `photons_per_pixel`, `total_absorbed_photons`, `rmse`, `psnr_db`, `binary_accuracy_pct`).
"""
struct ImagingMetrics
    method::String
    photons_per_pixel::Float64
    total_absorbed_photons::Float64
    rmse::Float64
    psnr_db::Float64
    binary_accuracy_pct::Float64
end
"""
    ImagingExperimentResult

Single-seed 2D imaging comparison containing ground truth, reconstructed images, [`ImagingMetrics`](@ref), damage target, and runtime.
"""
struct ImagingExperimentResult
    ground_truth::Matrix{Float64}
    laser_img::Matrix{Float64}
    textbook_img::Matrix{Float64}
    opt_img::Matrix{Float64}
    laser_metrics::ImagingMetrics
    textbook_metrics::ImagingMetrics
    opt_metrics::ImagingMetrics
    target_total_damage::Float64
    mse_improvement_pct::Float64
    elapsed_sec::Float64
end
"""
    MultiSeedSummary

Multi-seed mean and standard deviation summary produced by [`run_multiseed_2d_experiment`](@ref).
"""
struct MultiSeedSummary
    first_run::ImagingExperimentResult
    n_seeds::Int
    laser_psnr::Tuple{Float64, Float64}
    tb_psnr::Tuple{Float64, Float64}
    opt_psnr::Tuple{Float64, Float64}
    laser_acc::Tuple{Float64, Float64}
    tb_acc::Tuple{Float64, Float64}
    opt_acc::Tuple{Float64, Float64}
    laser_dmg::Float64
    tb_dmg::Float64
    opt_dmg::Float64
    mse_improvement_pct::Float64
    elapsed_sec::Float64
end

"""
    create_cell_phantom(sz=48) -> Matrix{Float64}

Generate a synthetic `sz x sz` cell transmittance phantom with pixel values in `[0, 1]`.
"""
function create_cell_phantom(sz::Int=48)
    img = ones(Float64, sz, sz)
    cy, cx = (sz + 1) / 2.0, (sz + 1) / 2.0
    R_outer = sz * 0.38; R_inner = sz * 0.32
    ny, nx = cy - sz * 0.06, cx - sz * 0.07; R_nuc = sz * 0.13
    o1y, o1x, R_o1 = cy + sz * 0.14, cx + sz * 0.12, sz * 0.06
    o2y, o2x, R_o2 = cy - sz * 0.14, cx + sz * 0.15, sz * 0.05

    for r in 1:sz, c in 1:sz
        d_cell = hypot(r - cy, c - cx)
        if d_cell <= R_outer
            img[r, c] = d_cell >= R_inner ? 0.25 : 0.65
        end
        if hypot(r - ny, c - nx) <= R_nuc
            img[r, c] = 0.08
        elseif hypot(r - o1y, c - o1x) <= R_o1 || hypot(r - o2y, c - o2x) <= R_o2
            img[r, c] = 0.20
        end
    end
    return img
end

"""
    save_pgm(path, img) -> String

Write normalized `[0, 1]` grayscale matrix `img` to an ASCII PGM (`P2`) file at `path`. Returns `path`.
"""
function save_pgm(path::String, img::Matrix{Float64})
    rows, cols = size(img)
    open(path, "w") do io
        println(io, "P2")
        println(io, "# Elitzur.jl grayscale transmittance map")
        println(io, "$cols $rows")
        println(io, "255")
        for r in 1:rows
            println(io, join([string(clamp(round(Int, 255.0 * img[r, c]), 0, 255)) for c in 1:cols], " "))
        end
    end
end

"""
    load_pgm(path) -> Matrix{Float64}

Read an ASCII PGM (`P2`) file at `path` and return a `Matrix{Float64}` normalized to `[0, 1]`.
"""
function load_pgm(path::String)
    bytes = read(path); n = length(bytes); pos = 1
    function next_token()
        while pos <= n
            b = bytes[pos]
            if b == 0x23
                while pos <= n && bytes[pos] != 0x0a; pos += 1; end
            elseif b in (0x20, 0x09, 0x0a, 0x0d)
                pos += 1
            else
                break
            end
        end
        s = pos
        while pos <= n && !(bytes[pos] in (0x20, 0x09, 0x0a, 0x0d, 0x23)); pos += 1; end
        return String(bytes[s:(pos - 1)])
    end
    magic = next_token(); cols = parse(Int, next_token()); rows = parse(Int, next_token()); maxval = parse(Int, next_token())
    img = Matrix{Float64}(undef, rows, cols)
    if magic == "P2"
        for r in 1:rows, c in 1:cols
            img[r, c] = clamp(parse(Float64, next_token()) / maxval, 0.0, 1.0)
        end
    elseif magic == "P5"
        pos += 1
        for r in 1:rows, c in 1:cols
            img[r, c] = clamp(Float64(bytes[pos]) / maxval, 0.0, 1.0); pos += 1
        end
    else
        error("Desteklenmeyen PGM formati: $magic")
    end
    return img
end

function sample_poisson_knuth(rng::AbstractRNG, lam::Float64)
    lam <= 0.0 && return 0
    L = exp(-lam); k = 0; p = 1.0
    while p > L; k += 1; p *= rand(rng); end
    return k - 1
end

function sample_poisson(rng::AbstractRNG, lam::Float64)
    lam <= 15.0 && return sample_poisson_knuth(rng, lam)
    chunks = ceil(Int, lam / 15.0); sub_lam = lam / chunks; total = 0
    for _ in 1:chunks; total += sample_poisson_knuth(rng, sub_lam); end
    return total
end

function sample_categorical4(rng::AbstractRNG, probs::NTuple{4, Float64})
    u = rand(rng)
    s = probs[1]; u < s && return 1
    s += probs[2]; u < s && return 2
    s += probs[3]; u < s && return 3
    return 4
end

function build_mle_table(thetas::AbstractVector{Float64}, hw::HardwareParams, n_grid::Int=201)
    T_grid = collect(range(0.0, 1.0, length=n_grid))
    logP = Matrix{Float64}(undef, 4, n_grid)
    for (idx, T) in enumerate(T_grid)
        p = observable_probabilities(run_zeno_protocol(thetas, hw, ObjectParams(T, 0.0); verify=false), hw)
        for k in 1:4; logP[k, idx] = log(max(p[k], 1e-15)); end
    end
    return T_grid, logP
end

function total_zeno_absorption_per_probe(gt::Matrix{Float64}, thetas::AbstractVector{Float64}, hw::HardwareParams)
    total = 0.0; cache = Dict{Float64, Float64}()
    for T in gt
        total += get!(cache, T) do
            run_zeno_protocol(thetas, hw, ObjectParams(T, 0.0); verify=false).p_absorbed
        end
    end
    return total
end

function reconstruct_zeno_image(gt::Matrix{Float64}, thetas::AbstractVector{Float64},
                                hw::HardwareParams, M_exact::Float64, seed::Int)
    rows, cols = size(gt)
    T_grid, logP = build_mle_table(thetas, hw)
    recon = Matrix{Float64}(undef, rows, cols); abs_map = Matrix{Float64}(undef, rows, cols)
    M_base = floor(Int, M_exact); p_extra = M_exact - M_base

    coords = [(r, c) for r in 1:rows for c in 1:cols]
    @threads for idx in eachindex(coords)
        r, c = coords[idx]
        rng = MersenneTwister(seed + (r - 1) * cols + c)
        M_px = M_base + (rand(rng) < p_extra ? 1 : 0)
        res = run_zeno_protocol(thetas, hw, ObjectParams(gt[r, c], 0.0); verify=false)
        probs = observable_probabilities(res, hw)

        c1 = 0; c2 = 0; c3 = 0; c4 = 0
        for _ in 1:M_px
            o = sample_categorical4(rng, probs)
            if o == 1; c1 += 1; elseif o == 2; c2 += 1; elseif o == 3; c3 += 1; else; c4 += 1; end
        end

        best_k = 1; best_ll = -Inf
        for k in eachindex(T_grid)
            ll = c1 * logP[1, k] + c2 * logP[2, k] + c3 * logP[3, k] + c4 * logP[4, k]
            if ll > best_ll; best_ll = ll; best_k = k; end
        end
        recon[r, c] = T_grid[best_k]
        abs_map[r, c] = M_px * res.p_absorbed
    end
    return recon, sum(abs_map)
end

function reconstruct_laser_image(gt::Matrix{Float64}, hw::HardwareParams, mu::Float64, seed::Int)
    rows, cols = size(gt)
    recon = Matrix{Float64}(undef, rows, cols); abs_map = Matrix{Float64}(undef, rows, cols)
    eta = hw.detector_eff; pd = hw.dark_count
    coords = [(r, c) for r in 1:rows for c in 1:cols]
    @threads for idx in eachindex(coords)
        r, c = coords[idx]
        rng = MersenneTwister(seed + 100_000 + (r - 1) * cols + c)
        T_true = gt[r, c]
        k = sample_poisson(rng, eta * mu * T_true + pd)
        recon[r, c] = clamp((k - pd) / (eta * mu), 0.0, 1.0)
        abs_map[r, c] = mu * (1.0 - T_true)
    end
    return recon, sum(abs_map)
end

function compute_metrics(name::String, gt::Matrix{Float64}, recon::Matrix{Float64},
                         photons_px::Float64, total_abs::Float64)
    mse = mean((gt .- recon).^2)
    psnr = mse > 1e-15 ? 10.0 * log10(1.0 / mse) : 99.0
    bin_acc = 100.0 * mean((gt .<= 0.85) .== (recon .<= 0.85))
    return ImagingMetrics(name, photons_px, total_abs, sqrt(mse), psnr, bin_acc)
end

function empirical_tone_distribution(gt::Matrix{Float64})
    counts = Dict{Float64, Int}()
    for v in gt
        vr = round(v, digits=3)
        counts[vr] = get(counts, vr, 0) + 1
    end
    tones = sort(collect(keys(counts)))
    return tones, [counts[t] / length(gt) for t in tones]
end

"""
    run_2d_imaging_experiment(config_path; seed_override=nothing, base_dir=..., results_dir=nothing) -> ImagingExperimentResult

Run an equal-damage 2D imaging comparison configured by `config_path`, optionally overriding seed, `base_dir`, and `results_dir`. Returns an [`ImagingExperimentResult`](@ref).
"""
function run_2d_imaging_experiment(config_path::String; seed_override::Union{Nothing, Int}=nothing,
                                   base_dir::String=dirname(dirname(abspath(config_path))), results_dir::Union{Nothing,String}=nothing)
    t0 = time()
    cfg = TOML.parsefile(config_path)
    prof_path = isabspath(String(cfg["profile_path"])) ? String(cfg["profile_path"]) : joinpath(base_dir, String(cfg["profile_path"]))
    prof = load_lab_profile(prof_path)
    sz = Int(cfg["grid_size"])
    target_dmg = Float64(cfg["target_total_damage"])
    seed = seed_override === nothing ? Int(cfg["seeds"][1]) : seed_override

    pgm_rel = String(get(cfg, "input_pgm", ""))
    if !isempty(pgm_rel)
        pgm_path = results_dir !== nothing ? joinpath(results_dir, basename(pgm_rel)) : (isabspath(pgm_rel) ? pgm_rel : joinpath(base_dir, pgm_rel))
        !isfile(pgm_path) && save_pgm(pgm_path, create_cell_phantom(sz))
        gt = load_pgm(pgm_path)
    else
        gt = create_cell_phantom(sz)
    end

    mu_laser = target_dmg / sum(1.0 .- gt)
    laser_img, laser_abs = reconstruct_laser_image(gt, prof.hw, mu_laser, seed)

    tb_thetas = fill((π / 2) / prof.N, prof.N)
    M_tb_exact = target_dmg / total_zeno_absorption_per_probe(gt, tb_thetas, prof.hw)
    tb_img, tb_abs = reconstruct_zeno_image(gt, tb_thetas, prof.hw, M_tb_exact, seed)

    tones, fracs = empirical_tone_distribution(gt)
    mt_opt = optimize_multitone_zeno_angles(prof.N, prof.hw, tones, fracs, target_dmg / length(gt))
    M_opt_exact = target_dmg / total_zeno_absorption_per_probe(gt, mt_opt.thetas, prof.hw)
    opt_img, opt_abs = reconstruct_zeno_image(gt, mt_opt.thetas, prof.hw, M_opt_exact, seed)

    return ImagingExperimentResult(
        gt, laser_img, tb_img, opt_img,
        compute_metrics("Classical Laser Camera", gt, laser_img, mu_laser, laser_abs),
        compute_metrics("Fixed-Angle Zeno", gt, tb_img, M_tb_exact, tb_abs),
        compute_metrics("Simplex Opt. Zeno", gt, opt_img, M_opt_exact, opt_abs),
        target_dmg, mt_opt.mse_improvement_pct, time() - t0
    )
end

"""
    run_multiseed_2d_experiment(config_path; results_dir=nothing) -> MultiSeedSummary

Run [`run_2d_imaging_experiment`](@ref) across all seeds in `config_path` (writing generated phantoms to `results_dir` when provided) and return a [`MultiSeedSummary`](@ref).
"""
function run_multiseed_2d_experiment(config_path::String; results_dir::Union{Nothing,String}=nothing)
    t0 = time()
    seeds = Int.(TOML.parsefile(config_path)["seeds"])
    runs = [run_2d_imaging_experiment(config_path; seed_override=s, results_dir=results_dir) for s in seeds]
    ms(v) = (mean(v), length(v) > 1 ? std(v) : 0.0)
    return MultiSeedSummary(
        runs[1], length(seeds),
        ms([r.laser_metrics.psnr_db for r in runs]),
        ms([r.textbook_metrics.psnr_db for r in runs]),
        ms([r.opt_metrics.psnr_db for r in runs]),
        ms([r.laser_metrics.binary_accuracy_pct for r in runs]),
        ms([r.textbook_metrics.binary_accuracy_pct for r in runs]),
        ms([r.opt_metrics.binary_accuracy_pct for r in runs]),
        mean([r.laser_metrics.total_absorbed_photons for r in runs]),
        mean([r.textbook_metrics.total_absorbed_photons for r in runs]),
        mean([r.opt_metrics.total_absorbed_photons for r in runs]),
        runs[1].mse_improvement_pct, time() - t0
    )
end

"""
    save_comparison_svg(res, out_path) -> String

Render a side-by-side SVG comparison of reconstructions in `res::ImagingExperimentResult` to `out_path`. Returns `out_path`.
"""
function save_comparison_svg(res::ImagingExperimentResult, out_path::String)
    rows, cols = size(res.ground_truth)
    px = 6; panel_w = cols * px; panel_h = rows * px
    gap = 28; margin_x = 30; margin_y = 65
    total_w = 2 * margin_x + 4 * panel_w + 3 * gap
    total_h = margin_y + panel_h + 95
    q = Char(34)

    panels = [
        ("1. Ground Truth (PGM Input)", res.ground_truth, "Reference Tissue (T: 0.08 - 1.00)", "Zero Noise"),
        ("2. Classical Laser Camera", res.laser_img,
         @sprintf("PSNR: %.2f dB | Accuracy: %.1f%%", res.laser_metrics.psnr_db, res.laser_metrics.binary_accuracy_pct),
         @sprintf("Total Damage: %.1f photons", res.laser_metrics.total_absorbed_photons)),
        ("3. Fixed-Angle Zeno", res.textbook_img,
         @sprintf("PSNR: %.2f dB | Accuracy: %.1f%%", res.textbook_metrics.psnr_db, res.textbook_metrics.binary_accuracy_pct),
         @sprintf("Total Damage: %.1f photons", res.textbook_metrics.total_absorbed_photons)),
        ("4. Simplex Opt. Zeno (pi/2)", res.opt_img,
         @sprintf("PSNR: %.2f dB | Accuracy: %.1f%%", res.opt_metrics.psnr_db, res.opt_metrics.binary_accuracy_pct),
         @sprintf("Total Damage: %.1f photons", res.opt_metrics.total_absorbed_photons))
    ]

    open(out_path, "w") do io
        println(io, "<?xml version=$(q)1.0$(q) encoding=$(q)UTF-8$(q)?>")
        ns = "http:" * "//www.w3.org/2000/svg"
        println(io, "<svg xmlns=$(q)$ns$(q) width=$(q)$total_w$(q) height=$(q)$total_h$(q) viewBox=$(q)0 0 $total_w $total_h$(q)>")
        println(io, "<rect width=$(q)100%$(q) height=$(q)100%$(q) fill=$(q)#0b0b0c$(q)/>")
        println(io, "<text x=$(q)$margin_x$(q) y=$(q)34$(q) fill=$(q)#f5f5f7$(q) font-family=$(q)sans-serif$(q) font-size=$(q)18$(q) font-weight=$(q)700$(q)>Elitzur.jl - Equal-Damage (1000 Photons, Simplex pi/2) 2D Imaging</text>")
        for (idx, (title, img, line1, line2)) in enumerate(panels)
            x0 = margin_x + (idx - 1) * (panel_w + gap); y0 = margin_y
            println(io, "<text x=$(q)$x0$(q) y=$(q)$(y0 - 12)$(q) fill=$(q)#e5e5ea$(q) font-family=$(q)sans-serif$(q) font-size=$(q)13$(q) font-weight=$(q)600$(q)>$title</text>")
            println(io, "<rect x=$(q)$(x0 - 1)$(q) y=$(q)$(y0 - 1)$(q) width=$(q)$(panel_w + 2)$(q) height=$(q)$(panel_h + 2)$(q) fill=$(q)none$(q) stroke=$(q)#3a3a3c$(q) stroke-width=$(q)1$(q)/>")
            for r in 1:rows, c in 1:cols
                v = clamp(round(Int, 255.0 * img[r, c]), 0, 255)
                println(io, "<rect x=$(q)$(x0 + (c - 1) * px)$(q) y=$(q)$(y0 + (r - 1) * px)$(q) width=$(q)$px$(q) height=$(q)$px$(q) fill=$(q)rgb($v,$v,$v)$(q)/>")
            end
            println(io, "<text x=$(q)$x0$(q) y=$(q)$(y0 + panel_h + 24)$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>$line1</text>")
            println(io, "<text x=$(q)$x0$(q) y=$(q)$(y0 + panel_h + 44)$(q) fill=$(q)#8e8e93$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>$line2</text>")
        end
        println(io, "</svg>")
    end
end

end
