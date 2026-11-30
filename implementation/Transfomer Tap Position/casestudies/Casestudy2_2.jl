using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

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
using Juniper

TAP_STEPS = [0.95, 0.975, 1.0, 1.025, 1.05]
SIGMA = 0.00334
NETWORK_SIZES = [1,2,3,4,5, 30]
RUN_RANGE = 1:10
N_RUNS = length(RUN_RANGE)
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
MINLP_RESCALER = 100.0 # Same scaling as the successful Juniper test.
GREEDY_TOL = 1e-6
SEARCH_TIME_LIMIT_S = 3.0 * 60.0 * 60.0

function format_duration(seconds::Real)
    total = max(0, round(Int, seconds))
    hours, remainder = divrem(total, 3600)
    minutes, secs = divrem(remainder, 60)
    return @sprintf("%02d:%02d:%02d", hours, minutes, secs)
end

function send_case_update(message::String)
    try
        send_telegram_message(message)
    catch err
        @warn "Telegram-update kon niet worden verzonden; berekening gaat verder." exception = (err, catch_backtrace())
    end
end

function send_iteration_update(method::String, master_name::String, run::Int,
        iteration::Int, objective::Real, elapsed::Real, limit::Real)
    remaining = max(0.0, limit - elapsed)
    message = "Casestudy2.2 | $(master_name) | $(method) | run $(run) | " *
              "iteratie $(iteration) | objective $(objective) | " *
              "verstreken $(format_duration(elapsed)) | resterend $(format_duration(remaining))"
    send_case_update(message)
end

opt = optimizer_with_attributes(
    Ipopt.Optimizer,
    "max_iter" => 3000,
    "print_level" => 0,
    "sb" => "yes"
)

# Juniper MINLP with Ipopt for the nonlinear subproblems.
opt_minlp = optimizer_with_attributes(
    Juniper.Optimizer,
    "nl_solver" => opt,
    "time_limit" => 10800.0
)
base_dir = dirname(@__DIR__)
case_dir = joinpath(base_dir, "Casestudy2_2")
tmp_dir = joinpath(case_dir, "_tmp")

mkpath(case_dir)
mkpath(tmp_dir)

function empty_results_dataframe()
    return DataFrame(
        method = String[],
        n_transformers = Int[],
        master_file = String[],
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
        solved = Bool[],
        exceeded_limit = Bool[]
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

function build_base_network(master_name::String)
    eng = _PMD.parse_file(
        master_file(master_name),
        transformations = [_PMD.transform_loops!, _PMD.remove_all_bounds!]
    )

    math0 = _PMD.transform_data_model(
        eng,
        kron_reduce = false,
        phase_project = false
    )

    _PMD.add_start_vrvi!(math0)
    ground_neutral_buses!(math0)

    return math0
end

function make_true_run(math0::Dict, run::Int)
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

function write_testcase1_meas(run::Int, sigma::Float64, sigma_tag::String, n_transformers::Int, math_true::Dict, pf_true::Dict)
    meas_file = joinpath(tmp_dir, "meas_master$(n_transformers)_run_$(run)_sigma_$(sigma_tag).csv")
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

function continuous_sva_row(n_transformers::Int, master_name::String, run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String)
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
        n_transformers,
        master_name,
        run,
        run,
        Float64(sigma),
        correct,
        total,
        accuracy_pct,
        Float64(mape_u),
        objective_value(res),
        max(solve_time_value(res), elapsed),
        1,
        termination_status,
        primal_status,
        solved,
        false
    )
end

function minlp_row(n_transformers::Int, master_name::String, run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String; warm_start::Bool)
    math_case = deepcopy(math_true)

    # Same discrete candidates as brute force and greedy.
    step = TAP_STEPS[2] - TAP_STEPS[1]
    all(isapprox.(diff(TAP_STEPS), step)) || error("MINLP requires equally spaced TAP_STEPS.")
    for id in find_even_transformers(math_case)
        tr = math_case["transformer"][id]
        n = length(tr["tm_set"])
        tr["tm_lb"] = fill(first(TAP_STEPS), n)
        tr["tm_ub"] = fill(last(TAP_STEPS), n)
        tr["tm_step"] = fill(step, n)
    end

    # Time the entire call, including its own extra continuous warm-start solve.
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
        n_transformers,
        master_name,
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
        solved,
        false
    )
end

function exceeded_limit_row(method::String, n_transformers::Int, master_name::String, run::Int, sigma::Float64, n_se_solves::Int, elapsed::Float64)
    return (
        method, n_transformers, master_name, run, run, Float64(sigma),
        0, n_transformers, NaN, NaN, NaN, elapsed, n_se_solves,
        "EXCEEDED_LIMIT", "EXCEEDED_LIMIT", false, true
    )
end

function brute_force_row(n_transformers::Int, master_name::String, run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String; time_budget_s::Float64)
    tr_ids = find_even_transformers(math_true)
    n_tr = length(tr_ids)

    best_candidate = Float64[]
    best_res = nothing
    best_math = nothing
    best_objective = Inf
    total_solve_time = 0.0
    n_se_solves = 0
    started_at = time()

    for combo in Iterators.product(ntuple(_ -> TAP_STEPS, n_tr)...)
        if time() - started_at >= time_budget_s
            println("Brute-force search: Exceeded limit (3 h) voor $master_name")
            send_case_update("Casestudy2.2 | $master_name | Brute-force search | run $run | EXCEEDED LIMIT (3 h)")
            return exceeded_limit_row(
                "Brute-force search", n_transformers, master_name, run,
                sigma, n_se_solves, time() - started_at
            )
        end

        candidate = Float64.(collect(combo))
        res, math_case, elapsed = run_fixed_tap_se(math_true, meas_file, tr_ids, candidate)

        obj = objective_value(res)
        total_solve_time += max(solve_time_value(res), elapsed)
        n_se_solves += 1
        send_iteration_update(
            "Brute-force search", master_name, run, n_se_solves,
            obj, time() - started_at, time_budget_s
        )

        if time() - started_at >= time_budget_s
            println("Brute-force search: Exceeded limit (3 h) voor $master_name")
            send_case_update("Casestudy2.2 | $master_name | Brute-force search | run $run | EXCEEDED LIMIT (3 h)")
            return exceeded_limit_row(
                "Brute-force search", n_transformers, master_name, run,
                sigma, n_se_solves, time() - started_at
            )
        end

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
        n_transformers,
        master_name,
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
        solved,
        false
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

function greedy_row(n_transformers::Int, master_name::String, run::Int, sigma::Float64, math_true::Dict, pf_true::Dict, meas_file::String; time_budget_s::Float64)
    tr_ids = find_even_transformers(math_true)
    current_candidate = fill(1.0, length(tr_ids))

    tried_candidates = Dict{Tuple{Vararg{Float64}}, Tuple{Dict, Dict, Float64, Float64}}()
    started_at = time()

    function solve_candidate(candidate::Vector{Float64})
        key = Tuple(candidate)

        if haskey(tried_candidates, key)
            return tried_candidates[key], false
        end

        time() - started_at >= time_budget_s && return nothing, false

        res, math_case, elapsed = run_fixed_tap_se(math_true, meas_file, tr_ids, candidate)
        obj = objective_value(res)
        solve_time = max(solve_time_value(res), elapsed)

        tried_candidates[key] = (res, math_case, obj, solve_time)
        return tried_candidates[key], true
    end

    (current_res, current_math, current_objective, start_solve_time), did_solve =
        solve_candidate(current_candidate)

    total_solve_time = did_solve ? start_solve_time : 0.0
    n_se_solves = did_solve ? 1 : 0
    did_solve && send_iteration_update(
        "Greedy search", master_name, run, n_se_solves,
        current_objective, time() - started_at, time_budget_s
    )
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

                candidate_result, did_solve = solve_candidate(candidate)
                if candidate_result === nothing
                    println("Greedy search: Exceeded limit (3 h) voor $master_name")
                    send_case_update("Casestudy2.2 | $master_name | Greedy search | run $run | EXCEEDED LIMIT (3 h)")
                    return exceeded_limit_row(
                        "Greedy search", n_transformers, master_name, run,
                        sigma, n_se_solves, time() - started_at
                    )
                end
                res, math_case, obj, solve_time = candidate_result

                if did_solve
                    total_solve_time += solve_time
                    n_se_solves += 1
                    send_iteration_update(
                        "Greedy search", master_name, run, n_se_solves,
                        obj, time() - started_at, time_budget_s
                    )
                end

                if time() - started_at >= time_budget_s
                    println("Greedy search: Exceeded limit (3 h) voor $master_name")
                    send_case_update("Casestudy2.2 | $master_name | Greedy search | run $run | EXCEEDED LIMIT (3 h)")
                    return exceeded_limit_row(
                        "Greedy search", n_transformers, master_name, run,
                        sigma, n_se_solves, time() - started_at
                    )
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
        n_transformers,
        master_name,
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
        solved,
        false
    )
end

function load_existing_network_results(network_dir::String, n_transformers::Int)
    result = empty_results_dataframe()
    isdir(network_dir) || return result

    for filename in sort(readdir(network_dir; join = true))
        endswith(lowercase(filename), ".csv") || continue
        occursin("results_Casestudy2_2_Master_$(n_transformers)_", basename(filename)) || continue
        old = _CSV.read(filename, DataFrame)
        :exceeded_limit in propertynames(old) || (old.exceeded_limit = fill(false, nrow(old)))
        append!(result, old; cols = :setequal)
    end

    isempty(result) && return result
    unique!(result, [:method, :n_transformers, :run, :sigma])
    return result
end

already_done(df::DataFrame, method::String, run::Int) = any(
    (df.method .== method) .& (df.run .== run) .& isapprox.(df.sigma, SIGMA; atol = 1e-10)
)

function write_network_summary(network_results::DataFrame, network_dir::String, n_transformers::Int)
    summary = DataFrame(
        method = String[],
        n_transformers = Int[],
        n_runs = Int[],
        n_exceeded_limit = Int[],
        n_within_limit = Int[],
        mean_solve_time_within_limit_s = Float64[]
    )

    for method in ("Continuous SVA", "Brute-force search", "Greedy search", "Juniper MINLP", "Juniper MINLP with warm start")
        sub = filter(
            row -> row.method == method && row.run in RUN_RANGE &&
                   isapprox(row.sigma, SIGMA; atol = 1e-10),
            network_results
        )
        exceeded = count(row -> row.exceeded_limit, eachrow(sub))
        within_limit_times = Float64[
            row.solve_time for row in eachrow(sub)
            if !row.exceeded_limit && !ismissing(row.solve_time) && isfinite(row.solve_time)
        ]

        push!(summary, (
            method,
            n_transformers,
            nrow(sub),
            exceeded,
            length(within_limit_times),
            isempty(within_limit_times) ? NaN : mean(within_limit_times)
        ))
    end

    summary_file = joinpath(
        network_dir,
        "summary_Casestudy2_2_Master_$(n_transformers)_$(RUN_TAG)_sigma_$(sigma_tag).csv"
    )
    _CSV.write(summary_file, summary)
    println(summary)
    println("Saved network summary: ", summary_file)
end

send_telegram_message("Casestudy2.2: scalability run $(RUN_TAG) is gestart")

sigma_tag = replace(string(SIGMA), "." => "p")

for n_transformers in NETWORK_SIZES
    master_name = "Master_$(n_transformers).dss"

    println("\n============================================================")
    println("START CASESTUDY2.2 - $master_name")
    println("============================================================")

    network_dir = joinpath(case_dir, "Master_$(n_transformers)", "results_all")
    mkpath(network_dir)
    network_file = joinpath(
        network_dir,
        "results_Casestudy2_2_Master_$(n_transformers)_$(RUN_TAG)_sigma_$(sigma_tag).csv"
    )

    network_results = load_existing_network_results(network_dir, n_transformers)
    println("Bestaande rijen voor Master_$n_transformers: ", nrow(network_results))
    math0 = build_base_network(master_name)

    for run in RUN_RANGE
        println("Master $n_transformers - sigma $SIGMA - run $run")

        methods_pending = String[]
        RUN_CONTINUOUS_SVA && !already_done(network_results, "Continuous SVA", run) && push!(methods_pending, "Continuous SVA")
        RUN_BRUTE_FORCE && !already_done(network_results, "Brute-force search", run) && push!(methods_pending, "Brute-force search")
        RUN_GREEDY && !already_done(network_results, "Greedy search", run) && push!(methods_pending, "Greedy search")
        RUN_MINLP && !already_done(network_results, "Juniper MINLP", run) && push!(methods_pending, "Juniper MINLP")
        RUN_MINLP_WARM_START && !already_done(network_results, "Juniper MINLP with warm start", run) && push!(methods_pending, "Juniper MINLP with warm start")
        isempty(methods_pending) && continue

        math_true, pf_true = make_true_run(math0, run)
        meas_file = write_testcase1_meas(run, SIGMA, sigma_tag, n_transformers, math_true, pf_true)

        if "Continuous SVA" in methods_pending
            push!(
                network_results,
                continuous_sva_row(n_transformers, master_name, run, SIGMA, math_true, pf_true, meas_file)
            )
            _CSV.write(network_file, network_results)
            send_case_update(
                "Casestudy2.2 | $master_name | Continuous SVA | run $run klaar | " *
                "objective $(network_results.objective[end])"
            )
        end

        for (method, warm_start) in (("Juniper MINLP", false), ("Juniper MINLP with warm start", true))
            if method in methods_pending
                push!(network_results,
                    minlp_row(n_transformers, master_name, run, SIGMA, math_true, pf_true, meas_file;
                        warm_start = warm_start))
                _CSV.write(network_file, network_results)
            end
        end

        if "Brute-force search" in methods_pending
            push!(
                network_results,
                brute_force_row(
                    n_transformers, master_name, run, SIGMA, math_true, pf_true,
                    meas_file; time_budget_s = SEARCH_TIME_LIMIT_S
                )
            )
            _CSV.write(network_file, network_results)
        end

        if "Greedy search" in methods_pending
            push!(
                network_results,
                greedy_row(
                    n_transformers, master_name, run, SIGMA, math_true, pf_true,
                    meas_file; time_budget_s = SEARCH_TIME_LIMIT_S
                )
            )
            _CSV.write(network_file, network_results)
        end

        SAVE_MEAS || (isfile(meas_file) && rm(meas_file; force = true))
    end

    _CSV.write(network_file, network_results)
    write_network_summary(network_results, network_dir, n_transformers)
    println("Saved network results: ", network_file)
    send_telegram_message("Casestudy2.2: Master $(n_transformers) is klaar")
end

println("\nFinished Casestudy2.2.")
println("Outputs: ", case_dir)
send_telegram_message("Casestudy2.2: volledige scalability run $(RUN_TAG) is klaar")
