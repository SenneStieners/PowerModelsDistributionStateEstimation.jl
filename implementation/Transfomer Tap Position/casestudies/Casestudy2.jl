using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

import PowerModelsDistribution as _PMD
import PowerModelsDistributionStateEstimation as _PMDSE
import CSV as _CSV

using LinearAlgebra
using Ipopt
using JuMP
using Random
using Statistics
using Measures
using Plots
using DataFrames
using PrettyTables
using PrettyTables: TextHighlighter

include(joinpath(dirname(@__DIR__), "lib", "network_setup.jl"))
include(joinpath(dirname(@__DIR__), "lib", "topology_and_equivalents.jl"))
include(joinpath(dirname(@__DIR__), "lib", "measurements.jl"))
include(joinpath(dirname(@__DIR__), "lib", "analysis_plotting.jl"))
include(joinpath(dirname(@__DIR__), "lib", "SE_run.jl"))
using Juniper

TAP_STEPS = [0.95, 0.975, 1.0, 1.025, 1.05]
SIGMA_VALUES = [0.00334, 0.00667, 0.01000, 0.01334, 0.01667]
RUN_RANGE = 1:50
RUN_TAG = "runs$(first(RUN_RANGE))to$(last(RUN_RANGE))"

SAVE_MEAS = true
RUN_CONTINUOUS_SVA = false
RUN_BRUTE_FORCE = false
RUN_GREEDY = false
RUN_MINLP = true
RUN_MINLP_WARM_START = true

(RUN_MINLP || RUN_MINLP_WARM_START) && !isdefined(_PMDSE, :solve_mc_se_oltc_minlp) &&
    error("Load solve_mc_se_oltc_minlp in PMDSE first.")

SE_RESCALER = 100.0
MINLP_RESCALER = 100.0 
GREEDY_TOL = 1e-6

opt = optimizer_with_attributes(
    Ipopt.Optimizer,
    "max_iter" => 3000,
    "print_level" => 0,
    "sb" => "yes"
)


opt_minlp = optimizer_with_attributes(
    Juniper.Optimizer,
    "nl_solver" => opt,
    "time_limit" => 10800.0
)
base_dir = dirname(@__DIR__)
case_dir = joinpath(base_dir, "Casestudy2")
tmp_dir = joinpath(case_dir, "_tmp")

mkpath(case_dir)
mkpath(tmp_dir)

eng = _PMD.parse_file(
    master_file("Master_3.dss"),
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
        method = String[],
        run = Int[],
        seed = Int[],
        sigma = Float64[],
        correct_taps = Int[],
        total_taps = Int[],
        accuracy_pct = Float64[],
        mape_u = Float64[],
        objective = Float64[],
        solve_time = Float64[],
        n_se_solves = Int[],
        termination_status = String[],
        primal_status = String[],
        solved = Bool[]
    )
end

function objective_value(res::Dict)
    return try
        Float64(get(res, "objective", NaN))
    catch
        NaN
    end
end

function solve_time_value(res::Dict)
    return try
        Float64(get(res, "solve_time", get(res, "solution_time", NaN)))
    catch
        NaN
    end
end

function status_values(res::Dict)
    termination_status = string(get(res, "termination_status", "missing"))
    primal_status = string(get(res, "primal_status", "missing"))
    return termination_status, primal_status, is_solved_status(termination_status)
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
    isfile(meas_file) && return meas_file
    _PMDSE.write_Testcase1_measurements(pf_true, math_true, meas_file; σ = sigma)
    return meas_file
end

function set_candidate_taps!(math::Dict, tr_ids::Vector{String}, candidate::Vector{Float64})
    for (i, tr_id) in enumerate(tr_ids)
        math["transformer"][tr_id]["tm_set"] = fill(candidate[i], 3)
    end
    return math
end

function count_correct_candidate_taps(math_true::Dict, tr_ids::Vector{String}, candidate::Vector{Float64})
    truth = [tap_scalar(math_true["transformer"][tr_id]["tm_set"]) for tr_id in tr_ids]
    correct = count(i -> isapprox(truth[i], candidate[i]; atol = 1e-6), eachindex(tr_ids))
    total = length(tr_ids)
    return correct, total
end

function run_fixed_tap_se(math_model::Dict, meas_file::String, tr_ids::Vector{String}, candidate::Vector{Float64})
    math_case = deepcopy(math_model)

    setup_se!(math_case, meas_file; actual_meas = false, rescaler = SE_RESCALER)
    set_candidate_taps!(math_case, tr_ids, candidate)
    fix_transformer_taps!(math_case)

    elapsed = @elapsed res = _PMDSE.solve_mc_se_oltc(
        math_case,
        _PMD.IVRENPowerModel,
        opt
    )

    return res, math_case, elapsed
end

function continuous_sva_row(run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String)
    math_case = deepcopy(math_true)

    elapsed = @elapsed res = solve_se_case(
        math_case,
        meas_file;
        rescaler = SE_RESCALER,
        actual_meas = false
    )

    correct, total = count_correct_tap_estimations(
        math_true,
        res;
        tap_steps = TAP_STEPS
    )

    accuracy_pct = total == 0 ? NaN : 100.0 * correct / total
    mape_u = kpi_mape_u(res, pf_true, math_case)
    termination_status, primal_status, solved = status_values(res)

    return (
        "Continuous SVA",
        run,
        run,
        Float64(sigma),
        correct,
        total,
        accuracy_pct,
        Float64(mape_u),
        objective_value(res),
        elapsed,
        1,
        termination_status,
        primal_status,
        solved
    )
end

function minlp_row(run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String; warm_start::Bool)
    math_case = deepcopy(math_true)


    step = TAP_STEPS[2] - TAP_STEPS[1]
    all(isapprox.(diff(TAP_STEPS), step)) || error("MINLP requires equally spaced TAP_STEPS.")
    for id in find_even_transformers(math_case)
        tr = math_case["transformer"][id]
        n = length(tr["tm_set"])
        tr["tm_lb"] = fill(first(TAP_STEPS), n)
        tr["tm_ub"] = fill(last(TAP_STEPS), n)
        tr["tm_step"] = fill(step, n)
    end


    elapsed = @elapsed res = solve_discrete_case(
        math_case,
        meas_file;
        rescaler = MINLP_RESCALER,
        actual_meas = false,
        warm_start = warm_start,
        nlp_optimizer = opt,
        minlp_optimizer = opt_minlp
    )

    termination_status, primal_status, solved = status_values(res)
    tr_ids = find_even_transformers(math_true)
    total = length(tr_ids)
    correct = 0
    accuracy_pct = NaN
    mape_u = NaN
    if primal_status == "FEASIBLE_POINT"
        estimated = [tap_scalar(res["solution"]["transformer"][id]["tap"]) for id in tr_ids]
        correct, total = count_correct_candidate_taps(math_true, tr_ids, estimated)
        accuracy_pct = total == 0 ? NaN : 100.0 * correct / total
        mape_u = kpi_mape_u(res, pf_true, math_case)
    else
        solved = false
    end

    return (
        warm_start ? "Juniper MINLP with warm start" : "Juniper MINLP",
        run,
        run,
        Float64(sigma),
        correct,
        total,
        accuracy_pct,
        Float64(mape_u),
        objective_value(res),
        elapsed,
        res["n_se_solves"],
        termination_status,
        primal_status,
        solved
    )
end

function brute_force_row(run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String)
    tr_ids = find_even_transformers(math_true)
    n_tr = length(tr_ids)

    best_candidate = Float64[]
    best_res = nothing
    best_math = nothing
    best_objective = Inf
    total_solve_time = 0.0
    n_se_solves = 0

    for combo in Iterators.product(ntuple(_ -> TAP_STEPS, n_tr)...)
        candidate = Float64.(collect(combo))
        res, math_case, elapsed = run_fixed_tap_se(math_true, meas_file, tr_ids, candidate)

        obj = objective_value(res)
        total_solve_time += elapsed
        n_se_solves += 1

        if obj < best_objective
            best_objective = obj
            best_candidate = candidate
            best_res = res
            best_math = math_case
        end
    end

    correct, total = count_correct_candidate_taps(math_true, tr_ids, best_candidate)
    accuracy_pct = total == 0 ? NaN : 100.0 * correct / total
    mape_u = kpi_mape_u(best_res, pf_true, best_math)
    termination_status, primal_status, solved = status_values(best_res)

    return (
        "Brute-force search",
        run,
        run,
        Float64(sigma),
        correct,
        total,
        accuracy_pct,
        Float64(mape_u),
        best_objective,
        total_solve_time,
        n_se_solves,
        termination_status,
        primal_status,
        solved
    )
end

function neighbour_tap(current_tap::Float64, direction::Int)
    idx = findfirst(t -> isapprox(t, current_tap; atol = 1e-8), TAP_STEPS)
    idx === nothing && error("Current tap $current_tap not found in TAP_STEPS")

    new_idx = idx + direction
    new_idx < firstindex(TAP_STEPS) && return nothing
    new_idx > lastindex(TAP_STEPS) && return nothing

    return TAP_STEPS[new_idx]
end

function greedy_row(run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String)
    tr_ids = find_even_transformers(math_true)
    current_candidate = fill(1.0, length(tr_ids))

    tried_candidates = Dict{Tuple{Vararg{Float64}}, Tuple{Dict, Dict, Float64, Float64}}()

    function solve_candidate(candidate::Vector{Float64})
        key = Tuple(candidate)

        if haskey(tried_candidates, key)
            return tried_candidates[key], false
        end

        res, math_case, elapsed = run_fixed_tap_se(math_true, meas_file, tr_ids, candidate)
        obj = objective_value(res)
        solve_time = elapsed

        tried_candidates[key] = (res, math_case, obj, solve_time)
        return tried_candidates[key], true
    end

    (current_res, current_math, current_objective, start_solve_time), did_solve =
        solve_candidate(current_candidate)

    total_solve_time = did_solve ? start_solve_time : 0.0
    n_se_solves = did_solve ? 1 : 0
    improved = true

    while improved
        improved = false

        best_candidate = current_candidate
        best_res = current_res
        best_math = current_math
        best_objective = current_objective

        for tr_index in eachindex(tr_ids)
            for direction in (-1, 1)
                new_tap = neighbour_tap(current_candidate[tr_index], direction)
                new_tap === nothing && continue

                candidate = copy(current_candidate)
                candidate[tr_index] = new_tap

                (res, math_case, obj, solve_time), did_solve = solve_candidate(candidate)

                if did_solve
                    total_solve_time += solve_time
                    n_se_solves += 1
                end

                if obj + GREEDY_TOL < best_objective
                    best_candidate = candidate
                    best_res = res
                    best_math = math_case
                    best_objective = obj
                    improved = true
                end
            end
        end

        current_candidate = best_candidate
        current_res = best_res
        current_math = best_math
        current_objective = best_objective
    end

    correct, total = count_correct_candidate_taps(math_true, tr_ids, current_candidate)
    accuracy_pct = total == 0 ? NaN : 100.0 * correct / total
    mape_u = kpi_mape_u(current_res, pf_true, current_math)
    termination_status, primal_status, solved = status_values(current_res)

    return (
        "Greedy search",
        run,
        run,
        Float64(sigma),
        correct,
        total,
        accuracy_pct,
        Float64(mape_u),
        current_objective,
        total_solve_time,
        n_se_solves,
        termination_status,
        primal_status,
        solved
    )
end

function save_method_results(df::DataFrame, method_folder::String)
    results_all_dir = joinpath(case_dir, method_folder, "results_all")
    mkpath(results_all_dir)

    out_file = joinpath(
        results_all_dir,
        "results_Casestudy2_$(method_folder)_$(RUN_TAG)_all_sigmas.csv"
    )

    _CSV.write(out_file, df)
    println("Saved: ", out_file)
end

methods = [
    (RUN_CONTINUOUS_SVA, "Continuous SVA", "Continuous_SVA", continuous_sva_row),
    (RUN_BRUTE_FORCE, "Brute-force search", "Brute_Force", brute_force_row),
    (RUN_GREEDY, "Greedy search", "Greedy", greedy_row),
    (RUN_MINLP, "Juniper MINLP", "Juniper_MINLP", (args...) -> minlp_row(args...; warm_start = false)),
    (RUN_MINLP_WARM_START, "Juniper MINLP with warm start", "Juniper_MINLP_Warm_Start", (args...) -> minlp_row(args...; warm_start = true))
]

for (enabled, method, folder, run_method) in methods
    enabled || continue
    results = empty_results_dataframe()
    results_dir = joinpath(case_dir, folder, "results_all")
    if isdir(results_dir)
        for file in sort(readdir(results_dir; join = true))
            occursin(r"^results_Casestudy2_.*_runs\d+to\d+_all_sigmas\.csv$", basename(file)) || continue
            append!(results, _CSV.read(file, DataFrame); cols = :setequal)
        end
        unique!(results, [:method, :run, :sigma])
    end

    for sigma in SIGMA_VALUES
        sigma_tag = replace(string(sigma), "." => "p")
        for run in RUN_RANGE
            any(row -> row.method == method && row.run == run &&
                isapprox(row.sigma, sigma; atol = 1e-10), eachrow(results)) && continue
            println("$method - sigma $sigma - run $run")
            math_true, pf_true = make_true_run(run)
            meas_file = write_testcase1_meas(run, sigma, sigma_tag, math_true, pf_true)
            push!(results, run_method(run, sigma, math_true, pf_true, meas_file))
            save_method_results(results, folder)
            SAVE_MEAS || (isfile(meas_file) && rm(meas_file; force = true))
        end
    end
end

println("\nFinished Casestudy2.")
println("Outputs: ", case_dir)
