using Pkg
Pkg.activate(".")
Pkg.status()

import PowerModelsDistribution as _PMD
import PowerModelsDistributionStateEstimation as _PMDSE
import DataFrames as _DFS
import CSV as _CSV         
using LinearAlgebra
using Ipopt
using JuMP
using PowerPlots
using Random
using Statistics
using StatsPlots
using LaTeXStrings
using Measures
using Dates
using Printf
using Plots
using Serialization
using DataFrames
using PrettyTables
using PrettyTables: TextHighlighter
using Pliers

include(joinpath(dirname(@__DIR__), "lib", "network_setup.jl")) # Basic network setup (grounding, transformer taps, helper functions)
include(joinpath(dirname(@__DIR__), "lib", "topology_and_equivalents.jl")) # Topology processing and equivalent network/load construction
include(joinpath(dirname(@__DIR__), "lib", "measurements.jl")) # Measurement generation and modification (meas files, virtual measurements)
include(joinpath(dirname(@__DIR__), "lib", "analysis_plotting.jl")) # Result analysis and visualization (plots, tap evaluation)
include(joinpath(dirname(@__DIR__), "lib", "SE_run.jl")) 

Random.seed!(2)

TAP_STEPS = [0.95, 0.975, 1.0, 1.025, 1.05]

opt = optimizer_with_attributes(Ipopt.Optimizer,"max_iter" => 3000, "print_level" => 0, "sb" => "yes")

σ_base = 0.00334
σ_ptot = 0.00668
σ_qtot = 0.01336


base_dir = dirname(@__DIR__)
meas_dir = joinpath(base_dir, "meas")
plot_dir = joinpath(base_dir, "plot")
mkpath(meas_dir)
mkpath(plot_dir)


eng = _PMD.parse_file(master_file("Master_30.dss"), transformations = [_PMD.transform_loops!, _PMD.remove_all_bounds!])

math0 = _PMD.transform_data_model(eng, kron_reduce = false, phase_project = false)

_PMD.add_start_vrvi!(math0) 
ground_neutral_buses!(math0) 

#set_fixed_transformer_taps!(math0; tap = 0.95, tm_lb = 0.9, tm_ub = 1.1)
set_random_transformer_taps!(math0; tap_steps = TAP_STEPS, tm_lb = 0.9,tm_ub = 1.1, seed = 2)

pf = _PMD.solve_mc_opf(math0, _PMD.IVRENPowerModel, Ipopt.Optimizer)

math_true = deepcopy(math0)


# BASE MEASUREMENTS: TESTCASE 1 & 2
meas1 = joinpath(meas_dir, "meas1.csv")
_PMDSE.write_Testcase1_measurements(pf, math_true,meas1; σ = σ_base)

meas2 = joinpath(meas_dir, "meas2.csv")
_PMDSE.write_Testcase2_measurements(pf, math_true, meas2; σ = σ_base)

# EQUIVALENT NETWORK FOR TESTCASE 3.1 / 4.1
math_equiv = deepcopy(math0)

tr_ids_equiv = find_even_transformers(math_equiv)

println("\n================= COLLECT EQUIVALENT LOAD INFO =================")
equiv_infos = collect_equiv_load_info(math_equiv, pf; print_info = true)

println("\n================= CLEAR ORIGINAL LOADS =================")
clear_loads!(math_equiv)

println("\n================= ADD EQUIVALENT LOADS =================")
add_equiv_loads_from_info!(math_equiv, equiv_infos)

pf_ext = make_equivalent_load_pf_solution(pf, equiv_infos)
println("pf_ext['solution']['load'] keys = ", collect(keys(pf_ext["solution"]["load"])))

meas3_1 = joinpath(meas_dir, "meas3_1.csv")
_PMDSE.write_Testcase3_measurements(pf_ext, math_equiv, meas3_1; σ = σ_base)

meas4_1 = joinpath(meas_dir, "meas4_1.csv")
_PMDSE.write_Testcase4_measurements(pf_ext, math_equiv, meas4_1; σ = σ_base)


# ORIGINAL NETWORK + INSERTED LV MEASUREMENT BRANCHES -> TESTCASE 3.2
math_meas3_2 = deepcopy(math_true)
meas3_2 = joinpath(meas_dir, "meas3_2.csv")

_PMDSE.write_Testcase3_2_measurements(pf, math_meas3_2, meas3_2; σ = σ_base)

append_gen_bus_vm!(meas3_2, math_meas3_2, pf; gen_ids = ["1"],σ_bus = σ_base)

tr_ids_meas3_2 = find_even_transformers(math_meas3_2)
println("Even transformatoren testcase 3.2 = ", tr_ids_meas3_2)

tr_to_meas_branch3_2 = insert_lv_measurement_branch!(math_meas3_2; tr_ids = tr_ids_meas3_2)

#append_inserted_branch_pqtot!(meas3_2, math_meas3_2, pf; tr_to_branch = tr_to_meas_branch3_2, pf_math = math_true,σ_ptot = σ_ptot,σ_qtot = σ_qtot)

#append_lv_bus_vm!(meas3_2, math_meas3_2, pf; tr_ids = tr_ids_meas3_2, σ_bus = σ_base, drop_neutral = true)

append_branch_pqtot_and_lv_bus_vmn!( meas3_2, math_meas3_2, pf; tr_ids = tr_ids_meas3_2, tr_to_branch = tr_to_meas_branch3_2, pf_math = math_true, σ_ptot = σ_ptot, σ_qtot = σ_qtot, σ_bus = σ_base, drop_neutral = true )

# ORIGINAL NETWORK + INSERTED LV MEASUREMENT BRANCHES -> TESTCASE 4.2

math_meas4_2 = deepcopy(math_true)
meas4_2 = joinpath(meas_dir, "meas4_2.csv")

_PMDSE.write_Testcase4_2_measurements(pf, math_meas4_2, meas4_2; σ = σ_base)

append_gen_bus_vm!(meas4_2, math_meas4_2, pf; gen_ids = ["1"], σ_bus = σ_base)

tr_ids_meas4_2 = find_even_transformers(math_meas4_2)
println("Even transformatoren testcase 4.2 = ", tr_ids_meas4_2)

tr_to_meas_branch4_2 = insert_lv_measurement_branch!(math_meas4_2;tr_ids = tr_ids_meas4_2)

#append_inserted_branch_pqtot!(meas4_2, math_meas4_2, pf; tr_to_branch = tr_to_meas_branch4_2, pf_math = math_true, σ_ptot = σ_ptot, σ_qtot = σ_qtot)

#append_lv_bus_vm!(meas4_2, math_meas4_2, pf; tr_ids = tr_ids_meas4_2, σ_bus = σ_base, drop_neutral = true)

append_branch_pqtot_and_lv_bus_vmn!( meas4_2, math_meas4_2, pf; tr_ids = tr_ids_meas4_2, tr_to_branch = tr_to_meas_branch4_2, pf_math = math_true, σ_ptot = σ_ptot, σ_qtot = σ_qtot, σ_bus = σ_base, drop_neutral = true )

# TESTCASE 1

println("\n================= TESTCASE 1 =================")
math1 = deepcopy(math_true)

res1 = solve_se_case(math1, meas1; rescaler = 100, actual_meas= false)

plot_tc1 = save_tap_plot(math_true, math1, res1; plot_path = joinpath(plot_dir, "Testcase1.png"), test_id = 1, scenario = "Testcase 1 - σ =  0.00334")

print_correct_tap_estimations(math_true, res1; tap_steps = TAP_STEPS)




# TESTCASE 2
println("\n================= TESTCASE 2 =================")
math2 = deepcopy(math_true)

res2 = solve_se_case(math2, meas2; rescaler = 400, actual_meas= false)

plot_tc2 = save_tap_plot(math_true, math2, res2; plot_path = joinpath(plot_dir, "Testcase2.png"), test_id = 2, scenario = "Testcase 2 - σ =  0.00334")

print_correct_tap_estimations(math_true, res2; tap_steps = TAP_STEPS)

# TESTCASE 3.1 (EQUIVALENT NETWORK)

println("\n================= TESTCASE 3.1 =================")
math3_1 = deepcopy(math_equiv)

res3_1 = solve_se_case(math3_1, meas3_1; rescaler = 1, actual_meas= false)

plot_tc3_1 = save_tap_plot(math_true, math3_1, res3_1; plot_path = joinpath(plot_dir, "Testcase3_1.png"), test_id = "3.1", scenario = "Testcase 3.1 - σ =  0.00334")

print_correct_tap_estimations(math_true, res3_1; tap_steps = TAP_STEPS)

# TESTCASE 3.2 (ORIGINAL NETWORK + MEASUREMENT BRANCH)

println("\n================= TESTCASE 3.2 =================")
case_math3_2 = deepcopy(math_meas3_2)

res3_2 = solve_se_case(case_math3_2, meas3_2; rescaler = 1, actual_meas= false)

plot_tc3_2 = save_tap_plot(math_true, case_math3_2, res3_2; plot_path = joinpath(plot_dir, "Testcase3_2.png"), test_id = "3.2", scenario = "Testcase 3.2 - σ =  0.00334")

print_correct_tap_estimations(math_true, res3_2; tap_steps = TAP_STEPS)


# TESTCASE 4.1 (EQUIVALENT NETWORK)
println("\n================= TESTCASE 4.1 =================")
math4_1 = deepcopy(math_equiv)

res4_1 = solve_se_case(math4_1,meas4_1;rescaler = 1, actual_meas= false)

plot_tc4_1 = save_tap_plot(math_true, math4_1, res4_1; plot_path = joinpath(plot_dir, "Testcase4_1.png"), test_id = "4.1", scenario = "Testcase 4.1 - σ =  0.00334")

print_correct_tap_estimations(math_true, res4_1 ; tap_steps = TAP_STEPS)


# TESTCASE 4.2 (ORIGINAL NETWORK + MEASUREMENT BRANCH)
println("\n================= TESTCASE 4.2 =================")
case_math4_2 = deepcopy(math_meas4_2)

res4_2 = solve_se_case(case_math4_2, meas4_2 ;rescaler = 1, actual_meas= false)

plot_tc4_2 = save_tap_plot(math_true, case_math4_2, res4_2; plot_path = joinpath(plot_dir, "Testcase4_2.png"), test_id = "4.2", scenario = "Testcase 4.2 - σ =  0.00334")

print_correct_tap_estimations(math_true, res4_2; tap_steps = TAP_STEPS)



kpi_mape_u(res3_1,pf,math3_1)

kpi_mape_u(res3_2,pf,math_meas3_2)












using Pliers.PMDUtils
using Pliers.PMDGraph
using Pliers.Makie
using Pliers.WGLMakie
WGLMakie.activate!()

# Distances computed once per math topology (KRN has different bus IDs after kron reduction)
distances_en  = PMDUtils.find_path_distances_math(math1;          distance=:length, eng=eng)
#distances_krn = PMDUtils.find_path_distances_math(math_inspect_krn; distance=:length, eng=eng)

# Merge solutions into their respective math dicts (sets bus["vm"] needed by _distance_voltage_array_math)
math_gt_plot = deepcopy(math1)
PMDUtils.merge_solution_into_math!(pf,          math_gt_plot)
PMDUtils.merge_solution_into_math!(res1,     math1)
#PMDUtils.merge_solution_into_math!(se_inspect_krn, math_inspect_krn)

phase_names = Dict(1 => "a", 2 => "b", 3 => "c")
sources_and_dists = [
    (math_gt_plot,     distances_en,  "Ground Truth (OPF)",        :black),
    (math1,     distances_en,  "SE — EN (rwlav, noisy SM)", :steelblue),
#    (math_inspect_krn, distances_krn, "SE — KRN (rwlav, noisy SM)",:tomato),
]

fig_vp = Figure(size = (600,600))
axs    = Axis[]

for i in 1:3
    ax = Axis(fig_vp[i, 1];
        xlabel = i == 3 ? "Distance [m]" : "",
        ylabel = "Voltage [p.u.]",
        title  = "Phase $(phase_names[i])",
    )
    push!(axs, ax)
    for (src, dists, lab, col) in sources_and_dists
        _, xs, ys = PMDUtils._distance_voltage_array_math(src, dists, i)
        isempty(xs) && continue
        Makie.scatter!(ax, xs, ys; color=col, markersize=5, label=lab)
    end
end


for i in [4] # Neutral plot only for EN and GT (KRN doesn't have neutral bus after reduction)
    ax = Axis(fig_vp[i, 1];
        xlabel = "Distance [m]",
        ylabel = "Neutral Voltage [p.u.]",
        title  = "Neutral (EN & GT only)",
    )
    push!(axs, ax)
    for (src, dists, lab, col) in sources_and_dists[1:2] # Only EN and GT
        _, xs, ys = PMDUtils._distance_voltage_array_math(src, dists, 4) # Neutral is phase 4 in EN
        isempty(xs) && continue
        Makie.scatter!(ax, xs, ys; color=col, markersize=5, label=lab)
    end
end


linkxaxes!(axs...)
#Legend(fig_vp[5, 1], axs[1];orientation=:horizontal, framevisible=false, tellwidth=false)
#CairoMakie.save(joinpath(FIG_DIR, "case0_voltage_profile.pdf"), fig_vp)

fig_vp
 

function print_vs(math_en, se_sol, pf_sol; component = "bus", save_file=true)

    haskey(pf_sol, "solution") ? pf_sol = pf_sol["solution"] : nothing
    haskey(se_sol, "solution") ? se_sol = se_sol["solution"] : nothing

    dictify_solution!(pf_sol, math_en)
    dictify_solution!(se_sol, math_en)

    df = DataFrame(
        var = String[],
        pf_val = Float64[],
        se_val = Float64[],
        abs_error = Float64[],
        rel_error = Float64[],
        percent_error = Float64[],
    )

    for (idx, cmp_dict) in se_sol[component]
        pf_val = pf_sol[component][idx]["vm"][1] 
        se_val = cmp_dict["vm"][1]
        push!(df, (
            var = "$(component)_$(idx)",
            pf_val = pf_val,
            se_val = se_val,
            abs_error = abs(pf_val - se_val),
            rel_error = abs(pf_val - se_val) / abs(pf_val),
            percent_error = 100 * (abs(pf_val - se_val) / abs(pf_val)),
        ))
    end 

    if save_file
        _CSV.write("$(component)_comparison.csv", df)
        @info "Saved $(component) comparison to $(component)_comparison.csv"
    end
    return df

end



df_bus = print_vs(math1, res1, pf; component="bus")



sort!(df_bus, :percent_error, rev=true)