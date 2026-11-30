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
SIGMA_VALUES = [0.00334, 0.00667, 0.01000, 0.01334, 0.01667]
N_RUNS = 50
SAVE_MEAS = false


RUN_PF_WRONG_TAPS = true
RUN_SE_WITHOUT_TAP_EST = false
MEASUREMENT_SEED = 0

RESCALER_FALLBACKS = [100, 50, 25, 3, 1]

opt = optimizer_with_attributes(
    Ipopt.Optimizer,
    "max_iter" => 3000,
    "print_level" => 0,
    "sb" => "yes"
)

base_dir = dirname(@__DIR__)
case3_dir = joinpath(base_dir, "Casestudy3")
results_all_dir = joinpath(case3_dir, "results_all")
tmp_dir = joinpath(case3_dir, "_tmp")

mkpath(case3_dir)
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

function empty_results_dataframe()
    return DataFrame(
        case_variant = String[],
        run = Int[],
        seed = Int[],
        sigma = Float64[],
        mape_u = Float64[],
        objective = Float64[],
        solve_time = Float64[],
        rescaler = Float64[],
        n_rescaler_tries = Int[],
        termination_status = String[],
        primal_status = String[],
        solved = Bool[]
    )
end

function fix_all_taps_at_start!(math::Dict)
    reset_transformer_taps!(math)
    fix_transformer_taps!(math)
    return math
end

function make_true_run(run::Int)
    math_true = deepcopy(math0)

    set_random_transformer_taps!(
        math_true;
        tap_steps = TAP_STEPS,
        tm_lb = first(TAP_STEPS),
        tm_ub = last(TAP_STEPS),
        seed = run
    )

    pf_true = _PMD.solve_mc_opf(math_true, _PMD.IVRENPowerModel, Ipopt.Optimizer)

    return deepcopy(math_true), pf_true
end

function write_testcase1_meas(run::Int, sigma::Float64, sigma_tag::String, math_true::Dict, pf_true::Dict)
    meas_file = joinpath(tmp_dir, "meas1_run_$(run)_sigma_$(sigma_tag).csv")
    _PMDSE.write_Testcase1_measurements(pf_true, math_true, meas_file; σ = sigma)
    return meas_file
end

function result_status(res::Dict)
    termination_status = string(get(res, "termination_status", "missing"))
    primal_status = string(get(res, "primal_status", "missing"))
    return termination_status, primal_status, is_solved_status(termination_status)
end

function result_solve_time(res::Dict)
    return try
        Float64(get(res, "solve_time", get(res, "solution_time", NaN)))
    catch
        NaN
    end
end

function result_objective(res::Dict)
    return try
        Float64(get(res, "objective", NaN))
    catch
        NaN
    end
end

function apply_measured_load_pq!(math::Dict, meas_file::String)

    _PMDSE.add_measurements!(
        math,
        meas_file;
        actual_meas = false,
        seed = MEASUREMENT_SEED
    )

    assigned = Set{Tuple{String, Symbol}}()
    for measurement in values(math["meas"])
        measurement["cmp"] == :load || continue
        variable = measurement["var"]
        variable in (:pd, :qd) || continue

        load_id = string(measurement["cmp_id"])
        haskey(math["load"], load_id) || error("Load $load_id uit metingen ontbreekt in netwerk")

        measured_values = Float64.(mean.(measurement["dst"]))
        expected_length = length(math["load"][load_id][string(variable)])
        length(measured_values) == expected_length || error(
            "Load $load_id/$variable heeft $(length(measured_values)) metingen, " *
            "maar verwacht $expected_length waarden"
        )

        math["load"][load_id][string(variable)] = measured_values
        push!(assigned, (load_id, variable))
    end

    expected = 2 * length(math["load"])
    length(assigned) == expected || error(
        "Niet alle P/Q-loadmetingen zijn toegewezen: $(length(assigned)) van $expected"
    )

    delete!(math, "meas")
    return math
end

function pf_wrong_taps_row(
    run::Int,
    sigma::Float64,
    math_true::Dict,
    pf_true::Dict,
    meas_file::String
)
    math_wrong = deepcopy(math_true)
    apply_measured_load_pq!(math_wrong, meas_file)
    fix_all_taps_at_start!(math_wrong)

    pf_wrong = _PMD.solve_mc_opf(
        math_wrong,
        _PMD.IVRENPowerModel,
        Ipopt.Optimizer
    )

    mape_u = try
        kpi_mape_u(pf_wrong, pf_true, math_wrong)
    catch err
        @warn "MAPE failed PF_wrong_taps sigma $sigma run $run" exception = (err, catch_backtrace())
        NaN
    end

    termination_status, primal_status, solved = result_status(pf_wrong)

    return (
        "PF_wrong_taps",
        run,
        run,
        Float64(sigma),
        Float64(mape_u),
        NaN,
        result_solve_time(pf_wrong),
        NaN,
        0,
        termination_status,
        primal_status,
        solved
    )
end

function se_without_tap_est_row(run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String)
    best_res = nothing
    best_math_case = nothing
    selected_rescaler = NaN
    n_rescaler_tries = 0
    final_termination_status = "missing"
    final_primal_status = "missing"
    final_solved = false

    for rescaler in RESCALER_FALLBACKS
        n_rescaler_tries += 1
        math_case = deepcopy(math_true)

        setup_se!(math_case, meas_file; actual_meas = false, rescaler = rescaler)
        fix_all_taps_at_start!(math_case)

        res = _PMDSE.solve_mc_se_oltc(
            math_case,
            _PMD.IVRENPowerModel,
            opt
        )

        termination_status, primal_status, solved = result_status(res)

        best_res = res
        best_math_case = math_case
        selected_rescaler = Float64(rescaler)
        final_termination_status = termination_status
        final_primal_status = primal_status
        final_solved = solved

        println("SE without tap est - sigma $sigma - run $run - rescaler $rescaler - status $termination_status")

        solved && break
    end

    mape_u = try
        kpi_mape_u(best_res, pf_true, best_math_case)
    catch err
        @warn "MAPE failed SE_without_tap_est sigma $sigma run $run" exception = (err, catch_backtrace())
        NaN
    end

    return (
        "SE_without_tap_est",
        run,
        run,
        Float64(sigma),
        Float64(mape_u),
        result_objective(best_res),
        result_solve_time(best_res),
        selected_rescaler,
        n_rescaler_tries,
        final_termination_status,
        final_primal_status,
        final_solved
    )
end

all_file = joinpath(
    results_all_dir,
    "results_Casestudy3_$(N_RUNS)runs_all_sigmas.csv"
)

all_results = isfile(all_file) ? _CSV.read(all_file, DataFrame) : empty_results_dataframe()

function replace_selected_results(
    existing::DataFrame,
    replacement::DataFrame,
    case_variant::String
)
    kept = filter(existing) do row
        selected_sigma = any(isapprox(row.sigma, sigma; atol = 1e-10) for sigma in SIGMA_VALUES)
        selected_run = row.run in 1:N_RUNS
        !(row.case_variant == case_variant && selected_sigma && selected_run)
    end
    return vcat(kept, replacement; cols = :setequal)
end

function write_case3_results(all_results::DataFrame)
    sort!(all_results, [:sigma, :run, :case_variant])
    _CSV.write(all_file, all_results)

    for sigma in SIGMA_VALUES
        sigma_tag = replace(string(sigma), "." => "p")
        results_dir = joinpath(case3_dir, "sigma_$(sigma_tag)", "results")
        mkpath(results_dir)
        sigma_file = joinpath(
            results_dir,
            "results_Casestudy3_$(N_RUNS)runs_sigma_$(sigma_tag).csv"
        )
        sigma_results = filter(
            row -> isapprox(row.sigma, sigma; atol = 1e-10),
            all_results
        )
        _CSV.write(sigma_file, sigma_results)
        println("Saved: ", sigma_file)
    end
end

if RUN_PF_WRONG_TAPS
    println("\nSTART CASESTUDY3 - WRONG PF MET GEMETEN P/Q")
    new_pf_results = empty_results_dataframe()

    for sigma in SIGMA_VALUES
        sigma_tag = replace(string(sigma), "." => "p")
        println("START WRONG PF - SIGMA = $sigma")

        for run in 1:N_RUNS
            println("Wrong PF met gemeten P/Q - sigma $sigma - run $run")
            math_true, pf_true = make_true_run(run)
            meas_file = write_testcase1_meas(run, sigma, sigma_tag, math_true, pf_true)

            push!(new_pf_results, pf_wrong_taps_row(
                run, sigma, math_true, pf_true, meas_file
            ))

            SAVE_MEAS || (isfile(meas_file) && rm(meas_file; force = true))
        end
    end

    expected_rows = length(SIGMA_VALUES) * N_RUNS
    nrow(new_pf_results) == expected_rows || error(
        "Onvolledige wrong-PF-run: $(nrow(new_pf_results)) van $expected_rows rijen"
    )
    all_results = replace_selected_results(
        all_results,
        new_pf_results,
        "PF_wrong_taps"
    )
    write_case3_results(all_results)
    send_telegram_message("Casestudy3: wrong PF met gemeten P/Q is klaar")
end

if RUN_SE_WITHOUT_TAP_EST
    println("\nSTART CASESTUDY3 - SE WITHOUT TAP EST")
    new_se_results = empty_results_dataframe()

    for sigma in SIGMA_VALUES
        sigma_tag = replace(string(sigma), "." => "p")
        println("START SE WITHOUT TAP EST - SIGMA = $sigma")

        for run in 1:N_RUNS
            println("SE without tap est - sigma $sigma - run $run")
            math_true, pf_true = make_true_run(run)
            meas_file = write_testcase1_meas(run, sigma, sigma_tag, math_true, pf_true)

            push!(new_se_results, se_without_tap_est_row(
                run, sigma, math_true, pf_true, meas_file
            ))

            SAVE_MEAS || (isfile(meas_file) && rm(meas_file; force = true))
        end
    end

    expected_rows = length(SIGMA_VALUES) * N_RUNS
    nrow(new_se_results) == expected_rows || error(
        "Onvolledige SE-run: $(nrow(new_se_results)) van $expected_rows rijen"
    )
    all_results = replace_selected_results(
        all_results,
        new_se_results,
        "SE_without_tap_est"
    )
    write_case3_results(all_results)
    send_telegram_message("Casestudy3: SE without tap est is klaar")
end

if !RUN_PF_WRONG_TAPS && !RUN_SE_WITHOUT_TAP_EST
    println("Geen methode geselecteerd; bestaande resultaten zijn niet gewijzigd.")
end

SAVE_MEAS || (isdir(tmp_dir) && rm(tmp_dir; recursive = true, force = true))

println("\nFinished Casestudy3.")
println("Outputs staan in:")
println(case3_dir)
send_telegram_message("Casestudy3: volledige code is klaar")
