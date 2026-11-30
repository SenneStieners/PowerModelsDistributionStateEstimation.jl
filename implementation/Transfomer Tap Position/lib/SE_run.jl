function solve_se_case(
    case_math::Dict,
    meas_file::String;
    rescaler::Real,
    reset_taps::Bool = true,
    actual_meas::Bool = false
)
    setup_se!(case_math, meas_file, actual_meas = actual_meas, rescaler = rescaler)
    free_transformer_taps!(case_math)

    if reset_taps
        reset_transformer_taps!(case_math)
    end

    res = _PMDSE.solve_mc_se_oltc(case_math, _PMD.IVRENPowerModel, opt)
    return res
end

function solve_discrete_case(
    case_math::Dict,
    meas_file::String;
    rescaler::Real,
    reset_taps::Bool = true,
    actual_meas::Bool = false,
    warm_start::Bool = true,
    tap_steps = TAP_STEPS,
    nlp_optimizer = opt,
    minlp_optimizer = opt_minlp
)
    started = time_ns()
    setup_se!(
        case_math, meas_file;
        actual_meas = actual_meas,
        rescaler = rescaler
    )
    free_transformer_taps!(case_math)

    
    length(tap_steps) >= 2 || error("At least two tap steps are required.")
    step = tap_steps[2] - tap_steps[1]
    step > 0 && all(isapprox.(diff(tap_steps), step)) ||
        error("MINLP requires ascending, equally spaced tap steps.")
    for (_, tr) in case_math["transformer"]
        all(tr["tm_fix"]) && continue
        n = length(tr["tm_set"])
        tr["tm_lb"] = fill(first(tap_steps), n)
        tr["tm_ub"] = fill(last(tap_steps), n)
        tr["tm_step"] = fill(step, n)
    end

    if reset_taps
        reset_transformer_taps!(case_math)
    end

    original_taps = Dict(id => copy(tr["tm_set"]) for (id, tr) in case_math["transformer"])
    warmstart_taps = Dict{String,Any}()
    warm_start_time = 0.0
    if warm_start
        warm_start_time = @elapsed warmstart_discrete_taps!(case_math;
            nlp_optimizer = nlp_optimizer, warmstart_taps = warmstart_taps)
    end

    minlp_time = @elapsed result = _PMDSE.solve_mc_se_oltc_minlp(
        case_math,
        _PMD.IVRENPowerModel,
        minlp_optimizer
    )
    result["tap_initialization"] = Dict(
        "original" => original_taps,
        "warm_start" => warmstart_taps
    )

    result["minlp_solver_time"] = get(result, "solve_time", get(result, "solution_time", NaN))
    result["warm_start_time"] = warm_start_time
    result["minlp_time"] = minlp_time
    result["n_se_solves"] = warm_start ? 2 : 1
    result["solve_time"] = (time_ns() - started) / 1e9
    return result
end

function warmstart_discrete_taps!(
    case_math::Dict;
    nlp_optimizer = opt,
    warmstart_taps = nothing
)
    continuous = _PMDSE.solve_mc_se_oltc(
        deepcopy(case_math),
        _PMD.IVRENPowerModel,
        nlp_optimizer
    )

    status = get(continuous, "termination_status", nothing)
    primal = get(continuous, "primal_status", nothing)

    if !(string(status) in ("LOCALLY_SOLVED", "OPTIMAL")) ||
       string(primal) != "FEASIBLE_POINT"
        @warn "Continue SE gaf geen bruikbare oplossing; MINLP gebruikt oorspronkelijke startwaarden." status primal
        return case_math
    end

    transformer_sol = get(
        get(continuous, "solution", Dict()),
        "transformer",
        Dict()
    )

    for (id, tr) in case_math["transformer"]
        all(tr["tm_fix"]) && continue

   
        any(tr["tm_fix"]) &&
            error("Transformator $id heeft gedeeltelijk vaste fasen.")

        sol = get(transformer_sol, id, Dict())
        if !haskey(sol, "tap")
            @warn "Geen continue tap gevonden; behoud startwaarde." transformer=id
            continue
        end

        n = length(tr["tm_set"])
        lb = tr["tm_lb"]
        ub = tr["tm_ub"]
        step = tr["tm_step"]

        length(lb) == length(ub) == length(step) == n ||
            error("Tapgegevens van transformator $id hebben verkeerde lengtes.")

        all(step .> 0) && all(ub .>= lb) ||
            error("Ongeldige tapgrenzen of stapgrootte voor transformator $id.")

   
        all(isapprox.(lb, lb[1])) &&
        all(isapprox.(step, step[1])) ||
            error("Deze helper verwacht gelijke tapondergrenzen en stappen per fase.")

        tap = sol["tap"]
        length(tap) == n && all(isfinite, tap) ||
            error("Ongeldige continue taps voor transformator $id.")

        max_step = minimum(
            floor.(Int, (ub .- lb) ./ step .+ 1e-9)
        )

        
        start_step = clamp(
            round(Int, (tap[1] - lb[1]) / step[1]),
            0,
            max_step
        )

        
        tr["tm_set"] = lb .+ start_step .* step
        if warmstart_taps !== nothing
            warmstart_taps[id] = copy(tr["tm_set"])
        end

        @info "Tap-warmstart ingesteld" transformer=id start_step
    end

    return case_math
end
