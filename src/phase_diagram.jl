"""
Two-regime phase diagram sweeps, lab profile comparison, dephasing sensitivity, and CSV/SVG exporters.
"""
module ZenoPhaseDiagram

using TOML
using Printf
using Statistics
using Base.Threads
using ..ZenoCore
using ..ZenoMetrology
using ..ZenoOptimizer

export LabProfile, GridCell, PhaseDiagramReport,
       load_lab_profile, run_phase_diagram_sweep, save_phase_diagram_csv,
       save_phase_diagram_svg, compare_lab_profiles, run_dephasing_sweep, save_dephasing_csv
"""
    LabProfile

Named hardware configuration loaded from TOML (`name`, `hw::HardwareParams`, cycle count `N`, and `min_mi_ratio`).
"""
struct LabProfile
    name::String
    hw::HardwareParams
    N::Int
    min_mi_ratio::Float64
end
"""
    GridCell

Single `(mirror_loss, transmittance)` evaluation cell in a [`PhaseDiagramReport`](@ref) storing Zeno, laser, and Fock metrics.
"""
struct GridCell
    mirror_loss::Float64
    transmittance::Float64
    textbook_bpd::Float64
    opt_bpd::Float64
    laser_bpd::Float64
    fock_bpd::Float64
    adv_vs_laser::Float64
    adv_vs_fock::Float64
    gain_vs_textbook_pct::Float64
    opt_mi::Float64
    opt_p_abs::Float64
    max_trace_error::Float64
    thetas::Vector{Float64}
    healed::Bool
end
"""
    PhaseDiagramReport

Aggregated results of [`run_phase_diagram_sweep`](@ref) including parameter grids, `Matrix{GridCell}`, timing, and trace error diagnostics.
"""
struct PhaseDiagramReport
    name::String
    N::Int
    dephasing::Float64
    mirror_losses::Vector{Float64}
    transmittances::Vector{Float64}
    grid::Matrix{GridCell}
    threads_used::Int
    elapsed_sec::Float64
    max_trace_error::Float64
    anomalies_detected::Int
    anomalies_healed::Int
    zeno_win_pct::Float64
end

"""
    load_lab_profile(path::String) -> LabProfile

Load a TOML hardware profile from `path` and return a [`LabProfile`](@ref).
"""
function load_lab_profile(path::String)
    cfg = TOML.parsefile(path)
    hw = HardwareParams(
        Float64(cfg["mirror_loss"]),
        Float64(cfg["detector_eff"]),
        Float64(cfg["dark_count"]),
        Float64(get(cfg, "dephasing", 0.0))
    )
    return LabProfile(String(cfg["name"]), hw, Int(cfg["N"]), Float64(get(cfg, "min_mi_ratio", 0.50)))
end

function build_cell(gamma::Float64, T::Float64, eta::Float64, pd::Float64, deph::Float64, N::Int, min_mi_ratio::Float64;
                    warm_thetas::Union{Nothing, Vector{Float64}}=nothing, healed::Bool=false)
    hw = HardwareParams(gamma, eta, pd, deph)
    obj = ObjectParams(T, 0.0)
    tb_thetas = fill((π / 2) / N, N)
    tb = zeno_shadow_metrics(tb_thetas, hw, obj)
    eff_min_mi = min_mi_ratio * tb.mutual_info

    if warm_thetas === nothing
        opt = optimize_zeno_angles(N, hw, obj; min_mi_ratio=min_mi_ratio)
        return GridCell(gamma, T, tb.bits_per_damage, opt.bits_per_damage, tb.laser_bpd, tb.fock_bpd,
                        opt.adv_vs_laser, opt.adv_vs_fock, opt.gain_vs_textbook_pct,
                        opt.mutual_info, opt.p_absorbed, opt.max_trace_error, opt.thetas, healed)
    else
        obj_fn(u) = -ZenoOptimizer.fast_bpd(ZenoOptimizer.u_to_thetas(u), hw, obj, eff_min_mi)
        u_opt, _, _ = ZenoOptimizer.bfgs_minimize(obj_fn, ZenoOptimizer.thetas_to_u(warm_thetas))
        th_new = ZenoOptimizer.u_to_thetas(u_opt)
        _, mi_new, pabs_new = ZenoOptimizer.fast_eval(th_new, hw, obj)
        if mi_new < eff_min_mi - 1e-4 || pabs_new < 1e-7
            th_new = tb_thetas
        end
        res_v = run_zeno_protocol(th_new, hw, obj; verify=true)
        m = zeno_shadow_metrics(th_new, hw, obj)
        gain_pct = 100.0 * (m.bits_per_damage / max(tb.bits_per_damage, 1e-15) - 1.0)
        return GridCell(gamma, T, tb.bits_per_damage, m.bits_per_damage, tb.laser_bpd, tb.fock_bpd,
                        m.adv_vs_laser, m.adv_vs_fock, gain_pct, m.mutual_info, m.p_absorbed,
                        res_v.max_trace_error, th_new, true)
    end
end

"""
    run_phase_diagram_sweep(config_path::String) -> PhaseDiagramReport

Run a multi-threaded 2D mirror-loss vs. transmittance sweep specified by `config_path`. Returns a [`PhaseDiagramReport`](@ref).
"""
function run_phase_diagram_sweep(config_path::String)
    t0 = time()
    cfg = TOML.parsefile(config_path)
    name = String(cfg["name"])
    eta = Float64(cfg["detector_eff"])
    pd = Float64(cfg["dark_count"])
    deph = Float64(get(cfg, "dephasing", 0.0))
    N = Int(cfg["N"])
    min_mi_ratio = Float64(get(cfg, "min_mi_ratio", 0.50))
    gammas = Float64.(cfg["mirror_losses"])
    Ts = Float64.(cfg["transmittances"])

    nG = length(gammas); nT = length(Ts)
    grid = Matrix{GridCell}(undef, nT, nG)
    coords = [(i, j) for i in 1:nT for j in 1:nG]
    @threads for idx in eachindex(coords)
        i, j = coords[idx]
        grid[i, j] = build_cell(gammas[j], Ts[i], eta, pd, deph, N, min_mi_ratio)
    end

    anomalies_detected = 0; anomalies_healed = 0
    for i in 1:nT, j in 1:nG
        cell = grid[i, j]
        nbrs = GridCell[]
        i > 1  && push!(nbrs, grid[i - 1, j])
        i < nT && push!(nbrs, grid[i + 1, j])
        j > 1  && push!(nbrs, grid[i, j - 1])
        j < nG && push!(nbrs, grid[i, j + 1])

        mono_dip = (j < nG && cell.opt_bpd < grid[i, j + 1].opt_bpd * 0.995)
        below_tb = (cell.opt_bpd < cell.textbook_bpd - 1e-9)
        if mono_dip || below_tb
            anomalies_detected += 1
            best_cell = cell
            for nb in nbrs
                cand = build_cell(gammas[j], Ts[i], eta, pd, deph, N, min_mi_ratio; warm_thetas=nb.thetas, healed=true)
                cand.opt_bpd > best_cell.opt_bpd && (best_cell = cand)
            end
            if best_cell.opt_bpd > cell.opt_bpd + 1e-9
                grid[i, j] = best_cell
                anomalies_healed += 1
            end
        end
    end

    elapsed = time() - t0
    max_err = maximum(c.max_trace_error for c in grid)
    win_pct = 100.0 * count(c -> c.adv_vs_laser >= 1.0, grid) / length(grid)
    return PhaseDiagramReport(name, N, deph, gammas, Ts, grid, nthreads(), elapsed,
                              max_err, anomalies_detected, anomalies_healed, win_pct)
end

"""
    save_phase_diagram_csv(report, out_path) -> String

Write all cells of `report::PhaseDiagramReport` to CSV at `out_path`. Returns `out_path`.
"""
function save_phase_diagram_csv(report::PhaseDiagramReport, out_path::String)
    open(out_path, "w") do io
        println(io, "mirror_loss,transmittance,textbook_bpd,opt_bpd,laser_bpd,fock_bpd,adv_vs_laser,adv_vs_fock,gain_vs_textbook_pct,opt_mi,opt_p_abs,max_trace_error,healed")
        for c in report.grid
            @printf(io, "%.6f,%.4f,%.8f,%.8f,%.8f,%.8f,%.6f,%.6f,%.4f,%.6f,%.6f,%.3e,%s\n",
                c.mirror_loss, c.transmittance, c.textbook_bpd, c.opt_bpd, c.laser_bpd, c.fock_bpd,
                c.adv_vs_laser, c.adv_vs_fock, c.gain_vs_textbook_pct, c.opt_mi, c.opt_p_abs,
                c.max_trace_error, string(c.healed))
        end
    end
end

function heat_color(val::Float64, vmax::Float64)
    if val < 1.0
        # Klasik lazerin kazandigi bolge: koyu kirmizi / bordo tonlari
        s = clamp(val, 0.0, 1.0)
        r = round(Int, 85 + s * 65)
        g = round(Int, 24 + s * 22)
        b = round(Int, 32 + s * 24)
        return "rgb($r,$g,$b)", "#f5f5f7"
    end
    # Zeno avantaji bolgesi (>= 1.0x): teal -> zumrut -> altin
    t = clamp((log10(val)) / max(1e-9, log10(max(vmax, 1.1))), 0.0, 1.0)
    if t < 0.5
        s = t * 2.0
        r = round(Int, 18 + s * 10)
        g = round(Int, 62 + s * 98)
        b = round(Int, 78 + s * 62)
    else
        s = (t - 0.5) * 2.0
        r = round(Int, 28 + s * 212)
        g = round(Int, 160 + s * 55)
        b = round(Int, 140 - s * 55)
    end
    txt = t > 0.68 ? "#0b0b0c" : "#f5f5f7"
    return "rgb($r,$g,$b)", txt
end

"""
    save_phase_diagram_svg(report, out_path) -> String

Render a two-regime heatmap SVG of `report::PhaseDiagramReport` to `out_path`. Returns `out_path`.
"""
function save_phase_diagram_svg(report::PhaseDiagramReport, out_path::String)
    nT = length(report.transmittances); nG = length(report.mirror_losses)
    cell_w = 70; cell_h = 38; left_m = 108; top_m = 92
    legend_gap = 28; legend_w = 22; right_m = 128; bot_m = 72
    grid_w = nG * cell_w; grid_h = nT * cell_h
    total_w = left_m + grid_w + legend_gap + legend_w + right_m
    total_h = top_m + grid_h + bot_m
    q = Char(34)
    ns = "http:" * "//www.w3.org/2000/svg"

    vals = [c.adv_vs_laser for c in report.grid]
    vmax = maximum(vals)

    open(out_path, "w") do io
        println(io, "<?xml version=$(q)1.0$(q) encoding=$(q)UTF-8$(q)?>")
        println(io, "<svg xmlns=$(q)$ns$(q) width=$(q)$total_w$(q) height=$(q)$total_h$(q) viewBox=$(q)0 0 $total_w $total_h$(q)>")
        println(io, "<rect width=$(q)100%$(q) height=$(q)100%$(q) fill=$(q)#0b0b0c$(q)/>")
        println(io, "<text x=$(q)$left_m$(q) y=$(q)34$(q) fill=$(q)#f5f5f7$(q) font-family=$(q)sans-serif$(q) font-size=$(q)17$(q) font-weight=$(q)700$(q)>Elitzur.jl - Quantum Advantage Phase Diagram (Zeno &gt;=1x vs Classical &lt;1x)</text>")
        sub = @sprintf("N = %d | Dephasing = %.4f | Zeno Kazandi: %.1f%% | Max Fizik Sapmasi = %.2e",
                       report.N, report.dephasing, report.zeno_win_pct, report.max_trace_error)
        println(io, "<text x=$(q)$left_m$(q) y=$(q)54$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>$sub</text>")

        for (j, g) in enumerate(report.mirror_losses)
            cx = left_m + (j - 1) * cell_w + div(cell_w, 2)
            lbl = @sprintf("%.1f%%", 100 * g)
            println(io, "<text x=$(q)$cx$(q) y=$(q)$(top_m - 12)$(q) text-anchor=$(q)middle$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>$lbl</text>")
        end

        for (i, T) in enumerate(report.transmittances)
            ry = top_m + (i - 1) * cell_h
            lbl = @sprintf("T = %2d%%", Int(round(100 * T)))
            println(io, "<text x=$(q)$(left_m - 12)$(q) y=$(q)$(ry + div(cell_h, 2) + 4)$(q) text-anchor=$(q)end$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>$lbl</text>")
            for j in 1:nG
                rx = left_m + (j - 1) * cell_w
                adv = report.grid[i, j].adv_vs_laser
                bg, fg = heat_color(adv, vmax)
                val_txt = adv >= 1.0 ? @sprintf("%.1fx", adv) : (adv >= 0.05 ? @sprintf("%.2fx", adv) : "&lt;0.05x")
                println(io, "<rect x=$(q)$rx$(q) y=$(q)$ry$(q) width=$(q)$(cell_w - 2)$(q) height=$(q)$(cell_h - 2)$(q) rx=$(q)3$(q) fill=$(q)$bg$(q)/>")
                println(io, "<text x=$(q)$(rx + div(cell_w - 2, 2))$(q) y=$(q)$(ry + div(cell_h - 2, 2) + 4)$(q) text-anchor=$(q)middle$(q) fill=$(q)$fg$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q) font-weight=$(q)700$(q)>$val_txt</text>")
            end
        end

        # Sag renk olcegi: Ustte Zeno (>=1x), altta Klasik (<1x)
        lx = left_m + grid_w + legend_gap
        zeno_h = round(Int, grid_h * 0.72)
        steps = 32; sh = zeno_h / steps
        for s in 0:(steps - 1)
            frac = 1.0 - s / (steps - 1)
            v = 10.0^(frac * log10(max(vmax, 1.1)))
            bg, _ = heat_color(v, vmax)
            sy = top_m + s * sh
            println(io, "<rect x=$(q)$lx$(q) y=$(q)$(round(sy, digits=2))$(q) width=$(q)$legend_w$(q) height=$(q)$(round(sh + 0.8, digits=2))$(q) fill=$(q)$bg$(q)/>")
        end
        println(io, "<rect x=$(q)$lx$(q) y=$(q)$top_m$(q) width=$(q)$legend_w$(q) height=$(q)$zeno_h$(q) fill=$(q)none$(q) stroke=$(q)#3a3a3c$(q) stroke-width=$(q)1$(q)/>")
        println(io, "<text x=$(q)$(lx + legend_w + 8)$(q) y=$(q)$(top_m + 10)$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>$(@sprintf("%.1fx (Zeno)", vmax))</text>")
        println(io, "<text x=$(q)$(lx + legend_w + 8)$(q) y=$(q)$(top_m + zeno_h - 2)$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>1.0x (Sinir)</text>")

        cls_y = top_m + zeno_h + 18
        cls_h = grid_h - zeno_h - 18
        println(io, "<rect x=$(q)$lx$(q) y=$(q)$cls_y$(q) width=$(q)$legend_w$(q) height=$(q)$cls_h$(q) rx=$(q)3$(q) fill=$(q)rgb(120,34,44)$(q) stroke=$(q)#3a3a3c$(q) stroke-width=$(q)1$(q)/>")
        println(io, "<text x=$(q)$(lx + legend_w + 8)$(q) y=$(q)$(cls_y + div(cls_h, 2) + 4)$(q) fill=$(q)#f28b82$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q) font-weight=$(q)600$(q)>&lt;1.0x (Classical)</text>")

        axis_x = left_m + div(grid_w, 2)
        println(io, "<text x=$(q)$axis_x$(q) y=$(q)$(top_m + grid_h + 38)$(q) text-anchor=$(q)middle$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>Mirror Loss per Round-Trip (gamma)</text>")
        axis_y = top_m + div(grid_h, 2)
        println(io, "<text x=$(q)24$(q) y=$(q)$axis_y$(q) text-anchor=$(q)middle$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q) transform=$(q)rotate(-90 24 $axis_y)$(q)>Doku Gecirgenligi (T)</text>")
        println(io, "</svg>")
    end
end

"""
    compare_lab_profiles(profile_paths, T_list, out_csv) -> Vector

Benchmark TOML profiles in `profile_paths` across transmittances `T_list`, save summary CSV to `out_csv`, and return summary rows.
"""
function compare_lab_profiles(profile_paths::Vector{String}, T_list::Vector{Float64}, out_csv::String)
    rows = NamedTuple[]
    for path in profile_paths
        prof = load_lab_profile(path)
        for T in T_list
            obj = ObjectParams(T, 0.0)
            tb = zeno_shadow_metrics(fill((π / 2) / prof.N, prof.N), prof.hw, obj)
            opt = optimize_zeno_angles(prof.N, prof.hw, obj; min_mi_ratio=prof.min_mi_ratio)
            push!(rows, (profile=prof.name, T=T, N=prof.N, tb_bpd=tb.bits_per_damage, opt_bpd=opt.bits_per_damage,
                         gain_pct=opt.gain_vs_textbook_pct, adv_laser=opt.adv_vs_laser, adv_fock=opt.adv_vs_fock,
                         p_abs=opt.p_absorbed, mi=opt.mutual_info, p_loss=opt.p_mirror_loss, max_err=opt.max_trace_error))
        end
    end
    open(out_csv, "w") do io
        println(io, "profile,transmittance,N,textbook_bpd,opt_bpd,gain_pct,adv_vs_laser,adv_vs_fock,p_absorbed,mutual_info,p_mirror_loss,max_trace_error")
        for r in rows
            @printf(io, "%s,%.2f,%d,%.6f,%.6f,%.2f,%.4f,%.4f,%.6f,%.6f,%.6f,%.3e\n",
                r.profile, r.T, r.N, r.tb_bpd, r.opt_bpd, r.gain_pct, r.adv_laser, r.adv_fock,
                r.p_abs, r.mi, r.p_loss, r.max_err)
        end
    end
    return rows
end

"""
    run_dephasing_sweep(hw_base, N, obj, deph_vals) -> Vector

Evaluate Zeno efficiency across dephasing rates `deph_vals` from `hw_base` for `N` cycles and `obj`. Returns per-rate metric rows.
"""
function run_dephasing_sweep(hw_base::HardwareParams, N::Int, obj::ObjectParams, deph_vals::Vector{Float64})
    rows = Vector{NamedTuple}(undef, length(deph_vals))
    @threads for i in eachindex(deph_vals)
        d = deph_vals[i]
        hw = HardwareParams(hw_base.mirror_loss, hw_base.detector_eff, hw_base.dark_count, d)
        tb = zeno_shadow_metrics(fill((π / 2) / N, N), hw, obj)
        opt = optimize_zeno_angles(N, hw, obj; min_mi_ratio=0.50)
        rows[i] = (dephasing=d, tb_bpd=tb.bits_per_damage, opt_bpd=opt.bits_per_damage,
                   adv_laser=opt.adv_vs_laser, p_abs=opt.p_absorbed, max_err=opt.max_trace_error)
    end
    return rows
end

"""
    save_dephasing_csv(rows, out_path) -> String

Write dephasing sweep `rows` to CSV at `out_path`. Returns `out_path`.
"""
function save_dephasing_csv(rows, out_path::String)
    open(out_path, "w") do io
        println(io, "dephasing,textbook_bpd,opt_bpd,adv_vs_laser,p_absorbed,max_trace_error")
        for r in rows
            @printf(io, "%.6f,%.8f,%.8f,%.6f,%.6f,%.3e\n",
                r.dephasing, r.tb_bpd, r.opt_bpd, r.adv_laser, r.p_abs, r.max_err)
        end
    end
end

end
