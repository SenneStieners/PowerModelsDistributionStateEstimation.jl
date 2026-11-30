const _N_IDX = 4

function get_solution_transformers(se_results::Dict)
    sol = se_results["solution"]

    if haskey(sol, "transformer")
        return sol["transformer"]
    elseif haskey(sol, "nw") && haskey(sol["nw"], "1") && haskey(sol["nw"]["1"], "transformer")
        return sol["nw"]["1"]["transformer"]
    else
        error("Could not find transformer solution in se_results.")
    end
end

function plot_tap_estimation(
    math::Dict,
    math_update::Dict,
    se_results::Dict;
    tap_steps = [0.95, 0.975, 1.0, 1.025, 1.05],
    test::Union{Int,String} = "",
    scenario::AbstractString = "",
    title = nothing,
    guidefontsize::Int = 15,
    tickfontsize::Int = 14,
    legendfontsize::Int = 15,
    size = (1100, 700)
)
    names    = String[]
    tap_true = Float64[]
    tap_err  = Float64[]
    tap_est  = Float64[]

    sol_tr = get_solution_transformers(se_results)

    initialization = get(se_results, "tap_initialization", nothing)
    is_minlp = initialization !== nothing

    even_ids = sort([id for (id, _) in math["transformer"]
                     if (x = tryparse(Int, id)) !== nothing &&
                        iseven(x) &&
                        haskey(sol_tr, id)];
                    by = x -> parse(Int, x))

    for id in even_ids
        tr_math = math["transformer"][id]
        push!(names, tr_name(id, tr_math))
        push!(tap_true, tap_scalar(tr_math["tm_set"]))
        start_tap = is_minlp ? initialization["original"][id] : math_update["transformer"][id]["tm_set"]
        push!(tap_err, tap_scalar(start_tap))
        push!(tap_est,  tap_scalar(sol_tr[id]["tap"]))
    end

    tap_est_disc = [tap_steps[argmin(abs.(tap_steps .- t))] for t in tap_est]

    n = length(names)
    x = 1:n

    yl = (0.90, 1.10)
    yt = [0.90, 0.925, 0.95, 0.975, 1.0, 1.025, 1.05, 1.075, 1.10]


    auto_title = begin
        s = isempty(scenario) ? "" : " $scenario"
        isempty(s) ? "Tap estimation" : "Tap estimation ($s)"
    end
    plot_title = title === nothing ? auto_title : title

    obj = get(se_results, "objective", missing)
    solve_time = get(se_results, "solve_time", get(se_results, "solution_time", missing))
    status = string(get(se_results, "termination_status", "unknown"))

    local_ok = lowercase(status) in ["locally_solved", "locally solved", "optimal", "optimal solution found"]
    correct, total = count_correct_tap_estimations(math, se_results; tap_steps=tap_steps)

    obj_str   = ismissing(obj) ? "missing" : string(round(obj, sigdigits=5))
    time_str  = ismissing(solve_time) ? "missing" : string(round(solve_time, sigdigits=4))
    local_str = local_ok ? "yes" : "no"

    info_txt_1 = "Objective = $obj_str   |   Solve time = $time_str s"
    info_txt_2 = "Locally solved = $local_str   |   Correct taps = $correct / $total"

    p = Plots.scatter(
        x, tap_true;
        label = "True",
        ms = 10,
        mc = :white,
        msc = :black,
        msw = 2,
        markershape = :circle,
    )

    Plots.scatter!(p, x, tap_est;
        label = is_minlp ? "Discrete solution" : "Estimated",
        ms = 10,
        msw = 4,
        color = :grey,
        markershape = :cross,
    )

    if !is_minlp
        Plots.scatter!(p, x, tap_est_disc;
        label = "Nearest discrete",
        ms = 8,
        color = :green,
        markershape = :circle,
        msw = 0,
        )
    end

    Plots.scatter!(p, x, tap_err;
        label = is_minlp ? "Original start" : "Start",
        ms = 6,
        msw = 3,
        color = :black,
        markershape = :diamond,
    )

    if is_minlp
        warm_taps = initialization["warm_start"]
        warm_indices = [i for (i, id) in enumerate(even_ids) if haskey(warm_taps, id)]
        if !isempty(warm_indices)
            Plots.scatter!(p, warm_indices,
                [tap_scalar(warm_taps[even_ids[i]]) for i in warm_indices];
                label = "Warm start", markershape = :utriangle,
                ms = 8, msw = 2, markercolor = :transparent,
                markerstrokecolor = :orange
            )
        end
    end

    Plots.plot!(p;
        xticks = (x, names),
        xrotation = 90,
        ylabel = "Tap value",
        xlabel = "Transformer",
        title = plot_title,
        titlefontsize = 20,
        ylims = yl,
        yticks = yt,
        xlims = (0.5, n + 0.5),
        legend = :outertop,
        legend_columns = 4,
        foreground_color_legend = nothing,
        background_color_legend = nothing,
        grid = :y,
        size = size,
        guidefontsize = guidefontsize,
        tickfontsize = tickfontsize,
        legendfontsize = legendfontsize,
        fontfamily = "Computer Modern",
        left_margin = 18mm,
        bottom_margin = 35mm,
        top_margin = 4mm
    )

    xmid = (n + 1) / 2

    xmid = (n + 1) / 2
    info_offset_1 = 0.066
    info_offset_2 = 0.08
    Plots.annotate!(p, xmid, yl[1] - info_offset_1,
        Plots.text(info_txt_1, legendfontsize, :black, :center, "Computer Modern"))

    Plots.annotate!(p, xmid, yl[1] - info_offset_2,
        Plots.text(info_txt_2, legendfontsize, :black, :center, "Computer Modern"))
    return p
end


function count_correct_tap_estimations(
    math::Dict,
    se_results::Dict;
    tap_steps = [0.95, 0.975, 1.0, 1.025, 1.05]
)
    sol_tr = get_solution_transformers(se_results)

    correct = 0
    total = 0

    for (id, tr) in math["transformer"]
        x = tryparse(Int, id)
        x === nothing && continue
        iseven(x) || continue
        haskey(sol_tr, id) || continue

        total += 1

        tap_true = mean(Float64.(tr["tm_set"]))
        tap_est  = mean(Float64.(sol_tr[id]["tap"]))
        tap_est_disc = tap_steps[argmin(abs.(tap_steps .- tap_est))]

        if isapprox(tap_true, tap_est_disc; atol=1e-6)
            correct += 1
        end
    end

    return correct, total
end

tap_scalar(x) = x isa Number ? float(x) : mean(Float64.(x))
function print_correct_tap_estimations(
    math::Dict,
    se_results::Dict;
    tap_steps = [0.95, 0.975, 1.0, 1.025, 1.05]
)
    sol_tr = get_solution_transformers(se_results)

    correct = 0
    total = 0

    for (id, tr) in math["transformer"]
        x = tryparse(Int, id)
        x === nothing && continue
        iseven(x) || continue
        haskey(sol_tr, id) || continue

        total += 1

        tap_true = mean(Float64.(tr["tm_set"]))
        tap_est  = mean(Float64.(sol_tr[id]["tap"]))

        tap_est_disc = tap_steps[argmin(abs.(tap_steps .- tap_est))]

        if isapprox(tap_true, tap_est_disc; atol=1e-6)
            correct += 1
        end
    end

    println("Correct tap estimations: $correct / $total")

    return correct, total
end


function print_transformer_lv_branch_check(math::Dict, pf::Dict; tr_ids=nothing)
    if tr_ids === nothing
        tr_ids = find_even_transformers(math)
    end

    for tr_id in tr_ids
        tr = math["transformer"][tr_id]
        lv_side, lv_bus, lv_vbase = lv_side_and_bus(tr)

        println("════════════════════════════════════════════")
        println("Transformer $tr_id")
        println("  LV-side = $lv_side")
        println("  LV-bus  = $lv_bus  (vbase = $lv_vbase)")

        branches = find_all_branches_at_bus(math, lv_bus)
        println("  Aantal branches aan LV-bus = $(length(branches))")

        for (br_id, br) in branches
            nbr_bus = neighbor_bus_of_branch(br, lv_bus)
            side = string(br["f_bus"]) == lv_bus ? :f : :t
            terms, P_phase, Q_phase = branch_flows_at_bus(pf, br_id, br, lv_bus)

            println("  ─ Branch $br_id")
            println("      LV-bus is $(side)_bus")
            println("      neighbor_bus = $nbr_bus")
            println("      phases       = $terms")
            println("      P_phase      = $P_phase")
            println("      Q_phase      = $Q_phase")
        end

        terms_sum, P_sum, Q_sum = total_branch_flows_at_bus(pf, math, lv_bus)
        println("  ----------------------------------------")
        println("  SOM over alle branches")
        println("      phases  = $terms_sum")
        println("      P_total = $P_sum")
        println("      Q_total = $Q_sum")
    end
end

function save_tap_plot(
    math_ref::Dict,
    math_case::Dict,
    se_result::Dict;
    plot_path::String,
    scenario::String,
    test_id = "",
    tap_steps = TAP_STEPS
)
    plt = plot_tap_estimation(
        math_ref,
        math_case,
        se_result;
        tap_steps = tap_steps,
        test = test_id,
        scenario = scenario
    )

    savefig(plt, plot_path)
    return plt
end



function viz_residuals(SE_en, math_en, PF_en; show_legend=false, kwargs...)

    MAPE, APEs_df, _ = _calculate_MAPE(SE_en, PF_en, math_en)
    MAPE_N, _ , _ = _calculate_MAPE_toNeutral(SE_en, PF_en, math_en)
    viz_residuals(SE_en, math_en; show_legend = show_legend, mape = MAPE, APEs_df = APEs_df, MAPE_N=MAPE_N, kwargs...)

end

function _calculate_MAPE(SE_RES, PF_RES, math)

    se_sol  = deepcopy(SE_RES["solution"])
    pf_sol = deepcopy(PF_RES["solution"])

    dictify_solution!(pf_sol, math)
    dictify_solution!(se_sol, math)

    APEs = [] 
    Errors = [] 

    Errors_df = DataFrame(Bus = String[], Terminal = String[], Error = ComplexF64[])
    APEs_df = DataFrame(Bus = String[], Terminal = String[], APE = Float64[])
    for (b,bus) in se_sol["bus"]

        for (term,Vse) in bus["voltage"] 
            if term == "4"
                continue
            end
            Vpf = pf_sol["bus"][b]["voltage"][term]
            APE = (abs.(Vse .- Vpf) ./ abs.(Vpf) ) * 100
            Error = Vse - Vpf
            push!(APEs,APE)
            push!(Errors,Error)


            push!(APEs_df, (b, term, APE))
            push!(Errors_df, (b, term, Error))

        end

    end
    
    APEs_nonan = filter(x -> !isnan(x), APEs)
    mean_APE = mean(APEs_nonan)
    return mean_APE, APEs_df, Errors_df

end


function _calculate_MAPE_toNeutral(SE_RES, PF_RES, math)

    se_sol  = deepcopy(SE_RES["solution"])
    pf_sol = deepcopy(PF_RES["solution"])

    dictify_solution!(pf_sol, math)
    dictify_solution!(se_sol, math)

    APEs = [] 
    Errors = [] 

    Errors_df = DataFrame(Bus = String[], Terminal = String[], Error = ComplexF64[])
    APEs_df = DataFrame(Bus = String[], Terminal = String[], APE = Float64[])
    for (b,bus) in se_sol["bus"]

        for (term,Vse) in bus["voltage"] 
            if term == "4"
                continue
            end
            Vpf = haskey(pf_sol["bus"][b]["voltage"], "4")  ?  pf_sol["bus"][b]["voltage"][term] -  pf_sol["bus"][b]["voltage"]["4"]   : pf_sol["bus"][b]["voltage"][term] 
            Vse = haskey(bus["voltage"] , "4") ? Vse - bus["voltage"]["4"] : Vse
            APE = (abs.(Vse .- Vpf) ./ abs.(Vpf) ) * 100
            Error = Vse - Vpf
            push!(APEs,APE)
            push!(Errors,Error)


            push!(APEs_df, (b, term, APE))
            push!(Errors_df, (b, term, Error))

        end

    end
    
    APEs_nonan = filter(x -> !isnan(x), APEs)
    mean_APE = mean(APEs_nonan)
    return mean_APE, APEs_df, Errors_df

end


function viz_residuals(SE_en, math_en; show_legend = false, mape = nothing, MAPE_N = nothing, APEs_df = nothing)

    se_sol_en = SE_en["solution"]
    solve_time = SE_en["solve_time"]
    objective = SE_en["objective"]
    termination_status = SE_en["termination_status"]
    primal_status = SE_en["primal_status"]
    

    printstyled(" %%%%%%%%%%%%%%%%%% STATS %%%%%%%%%%%%%%%%%% \n", color=:blue, underline = true)
    printstyled(" Solve time : $(solve_time) \n", color=:green)
    isapprox(objective, 0, atol = 0.05) ? printstyled(" objective : $(objective) \n", color=:green) : printstyled(" objective : $(objective) \n", color=:red)
    string(termination_status) == "LOCALLY_SOLVED" ? printstyled(" termination : $(termination_status) \n", color=:green) : printstyled(" termination : $(termination_status) \n", color=:red)
    string(primal_status) == "FEASIBLE_POINT" ? printstyled(" primal : $(primal_status) \n", color=:green) : printstyled(" primal : $(primal_status) \n", color=:red)
    !isnothing(mape) ? isapprox(mape, 0, atol=0.05)  ? printstyled(" MAPE : $(mape) \n", color=:green) : printstyled(" MAPE : $(mape) \n", color=:red) : nothing
    !isnothing(MAPE_N) ? isapprox(MAPE_N, 0, atol=0.05)  ? printstyled(" MAPE_N : $(MAPE_N) \n", color=:green) : printstyled(" MAPE_N : $(MAPE_N) \n", color=:red) : nothing
    
    m,n, dof = get_m_n_dof(math_en)
    printstyled(" m : $(m) \n", color=:green)
    printstyled(" n : $(n) \n", color=:green)
    dof > 0 ? printstyled(" Degrees of freedom : $(dof) \n", color=:green) : printstyled(" Degrees of freedom : $(dof) \n", color=:red)
    


    if !isapprox(mape, 0, atol=0.05)
        if !isnothing(APEs_df)
            println("APEs_df:")
            display(APEs_df)
        end
    end

    for (m, meas) in se_sol_en["meas"]
        math_en["meas"][m]["res"] = meas["res"]
    end


    rows = String[]
    res1 = Float64[]
    res2 = Float64[]
    res3 = Float64[]
    res4 = Float64[]

    for (key, value) in math_en["meas"]
        cmp = value["cmp"]
        cmp_id = value["cmp_id"]
        var = value["var"]
        name = math_en[string(cmp)][string(cmp_id)]["name"]
        row_name = "$(cmp)_$(cmp_id)_$(var)"
        push!(rows, row_name)
        res_values = value["res"]
        push!(res1, get(res_values, 1, NaN))
        push!(res2, get(res_values, 2, NaN))
        push!(res3, get(res_values, 3, NaN))
        push!(res4, get(res_values, 4, NaN))
    end

    df_meas_res = DataFrame(Meas = rows, Res1 = res1, Res2 = res2, Res3 = res3, Res4 = res4)
    sort!(df_meas_res, :Meas)

    non_nan_res1 = filter(!isnan, df_meas_res.Res1)
    non_nan_res2 = filter(!isnan, df_meas_res.Res2)
    non_nan_res3 = filter(!isnan, df_meas_res.Res3)
    non_nan_res4 = filter(!isnan, df_meas_res.Res4)

    min_val = minimum(vcat(non_nan_res1, non_nan_res2, non_nan_res3, non_nan_res4))
    max_val = maximum(vcat(non_nan_res1, non_nan_res2, non_nan_res3, non_nan_res4))

    num_intervals = 6
    lowerBounds = [[min_val + i * (0.01 - min_val) / 3 for i in 0:3]..., 1e-1, 1]
    uppoerBounds = [[0.00333332833981672 + i * (0.1 - 0.00333332833981672) / 3 for i in 0:3]..., 1, max_val + 1e-6]

    colors = [crayon"green bold", crayon"cyan bold", crayon"blue bold", crayon"magenta bold", crayon"yellow bold", crayon"red bold"]

    highlighters = TextHighlighter[]
    for i in 1:num_intervals
        lower_bound = lowerBounds[i]
        upper_bound = uppoerBounds[i]
        push!(highlighters, TextHighlighter(
            (data, row, col) -> col in 2:5 && data[row, col] >= lower_bound && data[row, col] < upper_bound,
            colors[i]
        ))
    end
    hideNan_hl = TextHighlighter(       
        (data, i, j) -> (j ∈ collect(2:5) && isnan(data[i, j])),
        crayon"dark_gray conceal"
    )
    push!(highlighters, hideNan_hl)

    header = ["Meas", "Res1", "Res2", "Res3", "Res4"]
    try
        res_heatmap = pretty_table(df_meas_res; column_labels=header, highlighters=highlighters)
    catch
        display(df_meas_res)
    end
    df_legend = DataFrame(
        Lower_Bound = lowerBounds,
        Upper_Bound = uppoerBounds,
    )

    legend_highlighters = TextHighlighter[]
    for i in 1:num_intervals
        push!(legend_highlighters, TextHighlighter(
            (data, row, col) -> (row == i),
            colors[i]
        ))
    end
    if show_legend
        println("Legend:") 
        legend = pretty_table(df_legend, header=["Lower Bound", "Upper Bound"], header_crayon=crayon"fg:yellow", highlighters=legend_highlighters)
        println(legend)
    end


    return solve_time, objective, termination_status, primal_status, mape, m, n, dof

end

function _get_bus_voltages(sol_dict::Dict{String,Any}, math::Dict{String,Any})
    buses = haskey(sol_dict, "bus") ? sol_dict["bus"] : sol_dict["solution"]["bus"]
    result = Dict{String, Dict{String, ComplexF64}}()
    for (b, bus_data) in buses
        if haskey(bus_data, "voltage")
            result[b] = Dict{String, ComplexF64}(
                string(k) => ComplexF64(v) for (k, v) in bus_data["voltage"]
            )
        elseif haskey(bus_data, "vr") && haskey(bus_data, "vi")
            terms = math["bus"][b]["terminals"]
            vr = bus_data["vr"]
            vi = bus_data["vi"]
            volt_dict = Dict{String, ComplexF64}()
            for (i, t) in enumerate(terms)
                if i <= length(vr)
                    volt_dict[string(t)] = ComplexF64(vr[i], vi[i])
                end
            end
            result[b] = volt_dict
        end
    end
    return result
end

function kpi_mape_u(
    se_sol::Dict{String,Any},
    pf_sol::Dict{String,Any},
    math::Dict{String,Any},
)::Float64

    se_voltages = _get_bus_voltages(se_sol, math)
    pf_voltages = _get_bus_voltages(pf_sol, math)

    apes = Float64[]
    for (b, se_volts) in se_voltages
        haskey(pf_voltages, b) || continue
        pf_volts = pf_voltages[b]
        for phase in ("1", "2", "3")
            (haskey(se_volts, phase) && haskey(pf_volts, phase)) || continue
            Vse = abs(se_volts[phase])
            Vpf = abs(pf_volts[phase])
            Vpf == 0.0 && continue
            push!(apes, abs(Vse - Vpf) / Vpf * 100.0)
        end
    end
    isempty(apes) && return NaN
    return mean(filter(!isnan, apes))
end

function is_solved_status(status)
    return lowercase(string(status)) in [
        "locally_solved",
        "locally solved",
        "optimal",
        "optimal solution found"
    ]
end

function empty_results_dataframe()
    return DataFrame(
        run = Int[],
        seed = Int[],
        sigma = Float64[],

        correct_taps = Int[],
        total_taps = Int[],
        accuracy_pct = Float64[],
        mape_u = Float64[],

        objective = Float64[],
        solve_time = Float64[],

        pf_termination_status = String[],
        pf_primal_status = String[],
        pf_solved = Bool[],

        termination_status = String[],
        primal_status = String[],
        solved = Bool[]
    )
end
