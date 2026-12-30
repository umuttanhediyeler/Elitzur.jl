"""
Protocol recipe JSON export and N-cycle Fisher information curve CSV/SVG reporting utilities.
"""
module ZenoReporting

using Printf
using ..ZenoCore
using ..ZenoMetrology
using ..ZenoOptimizer
using ..ZenoPhaseDiagram

export export_protocol_recipe_json,
       run_fisher_info_curve,
       save_fisher_info_csv,
       save_fisher_info_svg

function rho_to_json(rho::Matrix{ComplexF64})
    q = Char(34)
    return "{" *
        "$(q)rho_00$(q): " * @sprintf("%.12f", real(rho[1, 1])) * ", " *
        "$(q)rho_11$(q): " * @sprintf("%.12f", real(rho[2, 2])) * ", " *
        "$(q)rho_01_re$(q): " * @sprintf("%.12f", real(rho[1, 2])) * ", " *
        "$(q)rho_01_im$(q): " * @sprintf("%.12f", imag(rho[1, 2])) * ", " *
        "$(q)rho_10_re$(q): " * @sprintf("%.12f", real(rho[2, 1])) * ", " *
        "$(q)rho_10_im$(q): " * @sprintf("%.12f", imag(rho[2, 1])) *
        "}"
end
"""
    export_protocol_recipe_json(out_path, prof, obj, opt_fixedN, joint_res) -> String

Write an experimental protocol recipe for `prof::LabProfile`, `obj::ObjectParams`, `opt_fixedN`, and `joint_res` to JSON at `out_path`. Returns `out_path`.
"""
function export_protocol_recipe_json(out_path::String, prof::LabProfile, obj::ObjectParams,
                                     opt_fixedN::OptimizationResult, joint_res::JointOptResult)
    q = Char(34)
    res_obj = run_zeno_protocol(opt_fixedN.thetas, prof.hw, obj; verify=true)
    res_emp = run_zeno_protocol(opt_fixedN.thetas, prof.hw, ObjectParams(1.0, 0.0); verify=true)
    fi_m = zeno_fisher_metrics(opt_fixedN.thetas, prof.hw, obj)

    rad_str = join([@sprintf("%.8f", th) for th in opt_fixedN.thetas], ", ")
    deg_str = join([@sprintf("%.4f", rad2deg(th)) for th in opt_fixedN.thetas], ", ")

    open(out_path, "w") do io
        println(io, "{")
        println(io, "  $(q)profile_name$(q): $(q)$(prof.name)$(q),")
        println(io, "  $(q)hardware$(q): {")
        println(io, "    $(q)mirror_loss$(q): ", @sprintf("%.6f", prof.hw.mirror_loss), ",")
        println(io, "    $(q)detector_eff$(q): ", @sprintf("%.6f", prof.hw.detector_eff), ",")
        println(io, "    $(q)dark_count$(q): ", @sprintf("%.3e", prof.hw.dark_count), ",")
        println(io, "    $(q)dephasing$(q): ", @sprintf("%.6f", prof.hw.dephasing))
        println(io, "  },")
        println(io, "  $(q)object$(q): {")
        println(io, "    $(q)transmittance$(q): ", @sprintf("%.6f", obj.transmittance), ",")
        println(io, "    $(q)phase_shift_rad$(q): ", @sprintf("%.6f", obj.phase_shift))
        println(io, "  },")
        println(io, "  $(q)joint_optimum$(q): {")
        println(io, "    $(q)optimal_N_star$(q): ", joint_res.best_N, ",")
        println(io, "    $(q)bits_per_damage$(q): ", @sprintf("%.8f", joint_res.best_result.bits_per_damage), ",")
        println(io, "    $(q)adv_vs_laser$(q): ", @sprintf("%.6f", joint_res.best_result.adv_vs_laser), ",")
        println(io, "    $(q)p_absorbed$(q): ", @sprintf("%.8f", joint_res.best_result.p_absorbed))
        println(io, "  },")
        println(io, "  $(q)practical_recipe$(q): {")
        println(io, "    $(q)N$(q): ", length(opt_fixedN.thetas), ",")
        println(io, "    $(q)total_rotation_deg$(q): ", @sprintf("%.4f", rad2deg(sum(opt_fixedN.thetas))), ",")
        println(io, "    $(q)thetas_rad$(q): [", rad_str, "],")
        println(io, "    $(q)thetas_deg$(q): [", deg_str, "],")
        println(io, "    $(q)bits_per_damage$(q): ", @sprintf("%.8f", opt_fixedN.bits_per_damage), ",")
        println(io, "    $(q)mutual_info_bits$(q): ", @sprintf("%.8f", opt_fixedN.mutual_info), ",")
        println(io, "    $(q)p_absorbed$(q): ", @sprintf("%.8f", opt_fixedN.p_absorbed), ",")
        println(io, "    $(q)p_mirror_loss$(q): ", @sprintf("%.8f", opt_fixedN.p_mirror_loss), ",")
        println(io, "    $(q)adv_vs_laser$(q): ", @sprintf("%.6f", opt_fixedN.adv_vs_laser), ",")
        println(io, "    $(q)adv_vs_fock$(q): ", @sprintf("%.6f", opt_fixedN.adv_vs_fock), ",")
        println(io, "    $(q)fisher_info_per_damage$(q): ", @sprintf("%.8f", fi_m.info_per_damage), ",")
        println(io, "    $(q)fisher_adv_vs_laser$(q): ", @sprintf("%.6f", fi_m.adv_vs_laser), ",")
        println(io, "    $(q)max_trace_error$(q): ", @sprintf("%.3e", opt_fixedN.max_trace_error), ",")
        println(io, "    $(q)final_density_matrix_object$(q): ", rho_to_json(res_obj.rho_final), ",")
        println(io, "    $(q)final_density_matrix_empty$(q): ", rho_to_json(res_emp.rho_final))
        println(io, "  }")
        println(io, "}")
    end
end

"""
    run_fisher_info_curve(hw, obj, N_vals) -> Vector

Sweep Zeno, laser, and Fock Fisher information per absorbed photon across cycle counts `N_vals` for `hw` and `obj`. Returns metric rows.
"""
function run_fisher_info_curve(hw::HardwareParams, obj::ObjectParams, N_vals::Vector{Int})
    fock_ref = fock_fisher_benchmark(hw, obj.transmittance).info_per_damage
    laser_ref = coherent_laser_fisher_benchmark(hw, obj.transmittance).info_per_damage
    rows = NamedTuple[]
    for N in N_vals
        th = fill((π / 2) / N, N)
        fm = zeno_fisher_metrics(th, hw, obj)
        push!(rows, (
            N = N,
            zeno_fpd = fm.info_per_damage,
            fock_fpd = fock_ref,
            laser_fpd = laser_ref,
            adv_vs_laser = fm.adv_vs_laser,
            adv_vs_fock = fm.adv_vs_fock,
            p_abs = fm.p_absorbed
        ))
    end
    return rows
end

"""
    save_fisher_info_csv(rows, out_path) -> String

Save Fisher information sweep `rows` to CSV at `out_path`. Returns `out_path`.
"""
function save_fisher_info_csv(rows, out_path::String)
    open(out_path, "w") do io
        println(io, "N,zeno_fisher_per_damage,fock_fisher_per_damage,laser_fisher_per_damage,adv_vs_laser,adv_vs_fock,p_absorbed")
        for r in rows
            @printf(io, "%d,%.8f,%.8f,%.8f,%.6f,%.6f,%.8f\n",
                r.N, r.zeno_fpd, r.fock_fpd, r.laser_fpd, r.adv_vs_laser, r.adv_vs_fock, r.p_abs)
        end
    end
end

"""
    save_fisher_info_svg(rows, out_path; title=...) -> String

Render an SVG plot of Fisher information per absorbed photon from `rows` to `out_path`. Returns `out_path`.
"""
function save_fisher_info_svg(rows, out_path::String; title::String="Fisher Information per Absorbed Photon (N-Cycle Sweep)")
    w = 820; h = 440
    left_m = 82; right_m = 40; top_m = 72; bot_m = 68
    plot_w = w - left_m - right_m
    plot_h = h - top_m - bot_m
    q = Char(34)
    ns = "http:" * "//www.w3.org/2000/svg"

    max_N = Float64(maximum(r.N for r in rows))
    max_y = maximum(r.zeno_fpd for r in rows) * 1.12
    fock_y_val = rows[1].fock_fpd
    laser_y_val = rows[1].laser_fpd

    sx(n) = left_m + (n / max_N) * plot_w
    sy(y) = top_m + plot_h - (y / max_y) * plot_h

    pts = join([@sprintf("%.1f,%.1f", sx(r.N), sy(r.zeno_fpd)) for r in rows], " ")
    peak_idx = argmax([r.zeno_fpd for r in rows])
    pk = rows[peak_idx]

    open(out_path, "w") do io
        println(io, "<?xml version=$(q)1.0$(q) encoding=$(q)UTF-8$(q)?>")
        println(io, "<svg xmlns=$(q)$ns$(q) width=$(q)$w$(q) height=$(q)$h$(q) viewBox=$(q)0 0 $w $h$(q)>")
        println(io, "<rect width=$(q)100%$(q) height=$(q)100%$(q) fill=$(q)#0b0b0c$(q)/>")
        println(io, "<text x=$(q)$left_m$(q) y=$(q)34$(q) fill=$(q)#f5f5f7$(q) font-family=$(q)sans-serif$(q) font-size=$(q)17$(q) font-weight=$(q)700$(q)>Elitzur.jl - $title</text>")
        sub = @sprintf("Peak: N = %d -> %.2f Fisher/Damage (%.1fx Classical Laser)", pk.N, pk.zeno_fpd, pk.adv_vs_laser)
        println(io, "<text x=$(q)$left_m$(q) y=$(q)54$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>$sub</text>")

        for k in 0:4
            yv = max_y * k / 4.0
            yy = sy(yv)
            println(io, "<line x1=$(q)$left_m$(q) y1=$(q)$(round(yy, digits=1))$(q) x2=$(q)$(left_m + plot_w)$(q) y2=$(q)$(round(yy, digits=1))$(q) stroke=$(q)#2c2c2e$(q) stroke-width=$(q)1$(q)/>")
            println(io, "<text x=$(q)$(left_m - 10)$(q) y=$(q)$(round(yy + 4, digits=1))$(q) text-anchor=$(q)end$(q) fill=$(q)#8e8e93$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>$(@sprintf("%.1f", yv))</text>")
        end

        for n_tick in (0, 50, 100, 150, 200, 250, 300)
            n_tick > max_N && continue
            xx = sx(n_tick)
            println(io, "<line x1=$(q)$(round(xx, digits=1))$(q) y1=$(q)$top_m$(q) x2=$(q)$(round(xx, digits=1))$(q) y2=$(q)$(top_m + plot_h)$(q) stroke=$(q)#1c1c1e$(q) stroke-width=$(q)1$(q)/>")
            println(io, "<text x=$(q)$(round(xx, digits=1))$(q) y=$(q)$(top_m + plot_h + 20)$(q) text-anchor=$(q)middle$(q) fill=$(q)#8e8e93$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>$n_tick</text>")
        end

        println(io, "<rect x=$(q)$left_m$(q) y=$(q)$top_m$(q) width=$(q)$plot_w$(q) height=$(q)$plot_h$(q) fill=$(q)none$(q) stroke=$(q)#48484a$(q) stroke-width=$(q)1$(q)/>")

        yf = sy(fock_y_val); yl = sy(laser_y_val)
        println(io, "<line x1=$(q)$left_m$(q) y1=$(q)$(round(yf, digits=1))$(q) x2=$(q)$(left_m + plot_w)$(q) y2=$(q)$(round(yf, digits=1))$(q) stroke=$(q)#64d2ff$(q) stroke-width=$(q)1.5$(q) stroke-dasharray=$(q)6,4$(q)/>")
        println(io, "<line x1=$(q)$left_m$(q) y1=$(q)$(round(yl, digits=1))$(q) x2=$(q)$(left_m + plot_w)$(q) y2=$(q)$(round(yl, digits=1))$(q) stroke=$(q)#ff6961$(q) stroke-width=$(q)1.5$(q) stroke-dasharray=$(q)4,4$(q)/>")

        println(io, "<polyline fill=$(q)none$(q) stroke=$(q)#30d158$(q) stroke-width=$(q)2.6$(q) points=$(q)$pts$(q)/>")
        for r in rows
            println(io, "<circle cx=$(q)$(round(sx(r.N), digits=1))$(q) cy=$(q)$(round(sy(r.zeno_fpd), digits=1))$(q) r=$(q)3.5$(q) fill=$(q)#30d158$(q)/>")
        end
        println(io, "<circle cx=$(q)$(round(sx(pk.N), digits=1))$(q) cy=$(q)$(round(sy(pk.zeno_fpd), digits=1))$(q) r=$(q)6$(q) fill=$(q)#ffd60a$(q) stroke=$(q)#0b0b0c$(q) stroke-width=$(q)1.5$(q)/>")

        lx = left_m + plot_w - 225; ly = top_m + 18
        println(io, "<rect x=$(q)$lx$(q) y=$(q)$ly$(q) width=$(q)212$(q) height=$(q)74$(q) rx=$(q)5$(q) fill=$(q)#141416$(q) stroke=$(q)#3a3a3c$(q) stroke-width=$(q)1$(q)/>")
        println(io, "<line x1=$(q)$(lx+12)$(q) y1=$(q)$(ly+18)$(q) x2=$(q)$(lx+36)$(q) y2=$(q)$(ly+18)$(q) stroke=$(q)#30d158$(q) stroke-width=$(q)2.6$(q)/>")
        println(io, "<text x=$(q)$(lx+44)$(q) y=$(q)$(ly+22)$(q) fill=$(q)#f5f5f7$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>Kuantum Zeno (SNSPD)</text>")
        println(io, "<line x1=$(q)$(lx+12)$(q) y1=$(q)$(ly+39)$(q) x2=$(q)$(lx+36)$(q) y2=$(q)$(ly+39)$(q) stroke=$(q)#64d2ff$(q) stroke-width=$(q)1.5$(q) stroke-dasharray=$(q)6,4$(q)/>")
        println(io, "<text x=$(q)$(lx+44)$(q) y=$(q)$(ly+43)$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>Tek Fock Siniri ($(@sprintf("%.2f", fock_y_val)))</text>")
        println(io, "<line x1=$(q)$(lx+12)$(q) y1=$(q)$(ly+60)$(q) x2=$(q)$(lx+36)$(q) y2=$(q)$(ly+60)$(q) stroke=$(q)#ff6961$(q) stroke-width=$(q)1.5$(q) stroke-dasharray=$(q)4,4$(q)/>")
        println(io, "<text x=$(q)$(lx+44)$(q) y=$(q)$(ly+64)$(q) fill=$(q)#d1d1d6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)11$(q)>Classical Laser ($(@sprintf("%.2f", laser_y_val)))</text>")

        println(io, "<text x=$(q)$(left_m + div(plot_w, 2))$(q) y=$(q)$(h - 18)$(q) text-anchor=$(q)middle$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q)>Zeno Dongu Sayisi (N)</text>")
        ay = top_m + div(plot_h, 2)
        println(io, "<text x=$(q)22$(q) y=$(q)$ay$(q) text-anchor=$(q)middle$(q) fill=$(q)#a1a1a6$(q) font-family=$(q)sans-serif$(q) font-size=$(q)12$(q) transform=$(q)rotate(-90 22 $ay)$(q)>Fisher Information / Absorbed Photon</text>")
        println(io, "</svg>")
    end
end

end
