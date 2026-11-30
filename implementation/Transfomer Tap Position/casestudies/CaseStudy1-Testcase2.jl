using Pkg
Pkg.activate(".")
Pkg.status()

import PowerModelsDistribution as _PMD
import PowerModelsDistributionStateEstimation as _PMDSE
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

include(joinpath(dirname(@__DIR__), "lib", "network_setup.jl"))
include(joinpath(dirname(@__DIR__), "lib", "topology_and_equivalents.jl"))
include(joinpath(dirname(@__DIR__), "lib", "measurements.jl"))
include(joinpath(dirname(@__DIR__), "lib", "analysis_plotting.jl"))
include(joinpath(dirname(@__DIR__), "lib", "SE_run.jl")) 

TAP_STEPS = [0.95, 0.975, 1.0, 1.025, 1.05]

opt = optimizer_with_attributes(
    Ipopt.Optimizer,
    "max_iter" => 3000,
    "print_level" => 0,
    "sb" => "yes"
)

SIGMA_VALUES = [0.00334, 0.00667, 0.01000, 0.01334, 0.01667]
N_RUNS = 50

SAVE_MEAS = false
SAVE_PLOTS = true

base_dir = dirname(@__DIR__)

case_dir = joinpath(base_dir, "Casestudy1", "Testcase2")
results_all_dir = joinpath(case_dir, "results_all")
tmp_dir = joinpath(case_dir, "_tmp")

mkpath(case_dir)
mkpath(results_all_dir)
mkpath(tmp_dir)

eng = _PMD.parse_file(
    master_file("Master_30.dss"),
    transformations = [_PMD.transform_loops!, _PMD.remove_all_bounds!]
)

math0 = _PMD.transform_data_model(
    eng,
    kron_reduce = false,
    phase_project = false
)

_PMD.add_start_vrvi!(math0)
ground_neutral_buses!(math0)


all_results_df = empty_results_dataframe()

for σ_base in SIGMA_VALUES
    sigma_tag = replace(string(σ_base), "." => "p")
    println("START SIGMA = $σ_base")

    sigma_dir = joinpath(case_dir, "sigma_$(sigma_tag)")
    meas_dir = joinpath(sigma_dir, "meas")
    plot_dir = joinpath(sigma_dir, "plot")
    results_dir = joinpath(sigma_dir, "results")

    SAVE_MEAS && mkpath(meas_dir)
    SAVE_PLOTS && mkpath(plot_dir)
    mkpath(results_dir)

    results_df = empty_results_dataframe()

    for run in 1:N_RUNS
        println("SIGMA $σ_base - RUN $run")

        Random.seed!(run)

        math_run = deepcopy(math0)

        set_random_transformer_taps!(
            math_run;
            tap_steps = TAP_STEPS,
            tm_lb = first(TAP_STEPS),
            tm_ub = last(TAP_STEPS),
            seed = run
        )

        pf = _PMD.solve_mc_opf(
            math_run,
            _PMD.IVRENPowerModel,
            Ipopt.Optimizer
        )

        pf_termination_status = string(get(pf, "termination_status", "missing"))
        pf_primal_status = string(get(pf, "primal_status", "missing"))
        pf_solved = is_solved_status(pf_termination_status)

        math_true = deepcopy(math_run)

        meas_filename = "meas2_run_$(run)_sigma_$(sigma_tag).csv"
        meas2 = SAVE_MEAS ? joinpath(meas_dir, meas_filename) : joinpath(tmp_dir, meas_filename)

        _PMDSE.write_Testcase2_measurements(
            pf,
            math_true,
            meas2;
            σ = σ_base
        )

        println("Testcase 2 - sigma $σ_base - run $run")

        math2 = deepcopy(math_true)

        res2 = solve_se_case(
            math2,
            meas2;
            rescaler = 100,
            actual_meas = false
        )

        if SAVE_PLOTS
            plot_filename = "Testcase2_run_$(run)_sigma_$(sigma_tag).png"
            plot_file = joinpath(plot_dir, plot_filename)

            save_tap_plot(
                math_true,
                math2,
                res2;
                plot_path = plot_file,
                test_id = 2,
                scenario = "Testcase 2 - run $run - σ = $(σ_base)"
            )
        end

        correct, total = print_correct_tap_estimations(
            math_true,
            res2;
            tap_steps = TAP_STEPS
        )

        accuracy_pct = total == 0 ? NaN : 100.0 * correct / total
        mape_u = kpi_mape_u(res2, pf, math2)

        objective = try
            Float64(get(res2, "objective", NaN))
        catch
            NaN
        end

        solve_time = try
            Float64(get(res2, "solve_time", get(res2, "solution_time", NaN)))
        catch
            NaN
        end

        termination_status = string(get(res2, "termination_status", "missing"))
        primal_status = string(get(res2, "primal_status", "missing"))
        solved = is_solved_status(termination_status)

        row = (
            run,
            run,
            Float64(σ_base),

            correct,
            total,
            accuracy_pct,
            Float64(mape_u),

            objective,
            solve_time,

            pf_termination_status,
            pf_primal_status,
            pf_solved,

            termination_status,
            primal_status,
            solved
        )

        push!(results_df, row)
        push!(all_results_df, row)

        if !SAVE_MEAS
            isfile(meas2) && rm(meas2; force = true)
        end
    end

    results_csv = joinpath(
        results_dir,
        "results_Testcase2_$(N_RUNS)runs_sigma_$(sigma_tag).csv"
    )

    _CSV.write(results_csv, results_df)

    println("SIGMA $σ_base FINISHED")
    println("Results saved at:")
    println(results_csv)

    display(results_df)
end

if !SAVE_MEAS && !SAVE_PLOTS
    isdir(tmp_dir) && rm(tmp_dir; recursive = true, force = true)
end

all_results_csv = joinpath(
    results_all_dir,
    "results_Testcase2_$(N_RUNS)runs_all_sigmas.csv"
)

_CSV.write(all_results_csv, all_results_df)

println("All results saved at:")
println(all_results_csv)

display(all_results_df)