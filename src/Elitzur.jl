module Elitzur

include("physics_core.jl")
include("metrology.jl")
include("optimizer.jl")
include("phase_diagram.jl")
include("imaging_2d.jl")
include("reporting.jl")

using .ZenoCore
using .ZenoMetrology
using .ZenoOptimizer
using .ZenoPhaseDiagram
using .ZenoImaging2D
using .ZenoReporting

export ZenoCore, ZenoMetrology, ZenoOptimizer, ZenoPhaseDiagram, ZenoImaging2D, ZenoReporting,
       HardwareParams, ObjectParams, SimulationResult, run_zeno_protocol, observable_probabilities,
       fock_fisher_benchmark, coherent_laser_fisher_benchmark, zeno_fisher_metrics, zeno_fisher_matrix,
       mutual_information_bits, fock_shadow_benchmark, coherent_laser_shadow_benchmark,
       coherent_laser_interferometer_benchmark, zeno_shadow_metrics,
       OptimizationResult, MultiToneOptResult, JointOptResult,
       optimize_zeno_angles, optimize_multitone_zeno_angles,
       optimize_joint_N_and_angles, find_peak_cycle_count,
       LabProfile, GridCell, PhaseDiagramReport,
       load_lab_profile, run_phase_diagram_sweep, save_phase_diagram_csv,
       save_phase_diagram_svg, compare_lab_profiles, run_dephasing_sweep, save_dephasing_csv,
       ImagingMetrics, ImagingExperimentResult, MultiSeedSummary,
       create_cell_phantom, save_pgm, load_pgm,
       run_2d_imaging_experiment, run_multiseed_2d_experiment, save_comparison_svg,
       export_protocol_recipe_json, run_fisher_info_curve, save_fisher_info_csv, save_fisher_info_svg

end
