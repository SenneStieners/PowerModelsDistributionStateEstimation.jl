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
include(joinpath(dirname(@__DIR__), "lib", "network_setup.jl"))
include(joinpath(dirname(@__DIR__), "lib", "topology_and_equivalents.jl"))
include(joinpath(dirname(@__DIR__), "lib", "measurements.jl"))
include(joinpath(dirname(@__DIR__), "lib", "analysis_plotting.jl"))
include(joinpath(dirname(@__DIR__), "lib", "SE_run.jl"))


MASTER_FILE = "Master_30.dss"

MASTER_TAG = splitext(
    basename(MASTER_FILE)
)[1]
TAP_STEPS = [
    0.95,
    0.975,
    1.00,
    1.025,
    1.05
]

TRUE_TAP = 1.05

MEASUREMENT_SEED = 10_000

SIGMA = 0.01

SE_RESCALER = 100.0

VMIN = 0.90
VMAX = 1.10

LV_VBASE_MAX = 1.0

START_LOAD_KW = 1.0
LOAD_STEP_KW = 1.0
MAX_LOAD_KW = 100.0
LOAD_SEARCH_TOL_KW = 0.01

IMPEDANCE_SCALES_TO_TRY = [
    1.0,
    1.25,
    1.50,
    2.00
]

INTERVAL_MINUTES = 15
N_TIMESTEPS = div(24 * 60, INTERVAL_MINUTES)

SAVE_MEASUREMENTS = false


opt = optimizer_with_attributes(
    Ipopt.Optimizer,
    "max_iter" => 3000,
    "print_level" => 0,
    "sb" => "yes"
)


base_dir = dirname(@__DIR__)

case_dir = joinpath(
    base_dir,
    "Casestudy4"
)

results_dir = joinpath(
    case_dir,
    "results"
)

plot_dir = joinpath(
    case_dir,
    "plots"
)

tmp_dir = joinpath(
    case_dir,
    "_tmp"
)

mkpath(case_dir)
mkpath(results_dir)
mkpath(plot_dir)
mkpath(tmp_dir)


function result_status(result::Dict)
    termination_status = string(
        get(result, "termination_status", "missing")
    )

    primal_status = string(
        get(result, "primal_status", "missing")
    )

    solved = is_solved_status(
        termination_status
    )

    return termination_status, primal_status, solved
end


function result_objective(result::Dict)
    return try
        Float64(get(result, "objective", NaN))
    catch
        NaN
    end
end


function result_solve_time(result::Dict)
    return try
        Float64(
            get(
                result,
                "solve_time",
                get(result, "solution_time", NaN)
            )
        )
    catch
        NaN
    end
end


function solve_pf(math::Dict)
    result = _PMD.solve_mc_opf(
        math,
        _PMD.IVRENPowerModel,
        Ipopt.Optimizer
    )

    termination_status = string(
        get(result, "termination_status", "")
    )

    if termination_status == string(_PMD.OTHER_ERROR)
        _PMD.add_start_vrvi!(math)

        result = _PMD.solve_mc_opf(
            math,
            _PMD.IVRENPowerModel,
            Ipopt.Optimizer
        )
    end

    return result
end


function save_base_loads(math::Dict)
    saved_loads = Dict{String, NamedTuple}()

    for (load_id, load) in math["load"]
        saved_loads[load_id] = (
            pd = deepcopy(load["pd"]),
            qd = deepcopy(load["qd"])
        )
    end

    return saved_loads
end


function set_all_loads_kw!(
    math::Dict,
    saved_loads::Dict,
    load_kw::Real
)
    multiplier = Float64(load_kw)

    for (load_id, original_load) in saved_loads
        math["load"][load_id]["pd"] =
            original_load.pd .* multiplier

        math["load"][load_id]["qd"] =
            original_load.qd .* multiplier
    end

    return math
end


function is_lv_bus(
    math::Dict,
    bus_id::String
)
    haskey(math["bus"], bus_id) || return false

    bus = math["bus"][bus_id]

    haskey(bus, "vbase") || return false

    return Float64(bus["vbase"]) <= LV_VBASE_MAX
end


function find_lv_buses(math::Dict)
    lv_buses = String[]

    for bus_id in keys(math["bus"])
        bus_id_string = string(bus_id)

        if is_lv_bus(math, bus_id_string)
            push!(lv_buses, bus_id_string)
        end
    end

    sort!(lv_buses)

    isempty(lv_buses) &&
        error("Geen LV-bussen gevonden.")

    return lv_buses
end


function bus_phase_voltages(
    math::Dict,
    result::Dict,
    bus_id::String
)
    voltages = Dict(
        1 => NaN,
        2 => NaN,
        3 => NaN
    )

    haskey(result, "solution") || return voltages
    haskey(result["solution"], "bus") || return voltages
    haskey(result["solution"]["bus"], bus_id) || return voltages
    haskey(math["bus"], bus_id) || return voltages

    bus_data = math["bus"][bus_id]
    bus_solution = result["solution"]["bus"][bus_id]

    terminals = Int.(bus_data["terminals"])
    vr = Float64.(bus_solution["vr"])
    vi = Float64.(bus_solution["vi"])

    number_of_values = min(
        length(terminals),
        length(vr),
        length(vi)
    )

    number_of_values == 0 && return voltages

    terminals = terminals[1:number_of_values]

    complex_voltages =
        vr[1:number_of_values] .+
        im .* vi[1:number_of_values]

    neutral_index = findfirst(
        ==(4),
        terminals
    )

    if neutral_index === nothing
        neutral_index = findfirst(
            ==(5),
            terminals
        )
    end

    neutral_voltage =
        neutral_index === nothing ?
        0.0 + 0.0im :
        complex_voltages[neutral_index]

    for phase in 1:3
        phase_index = findfirst(
            ==(phase),
            terminals
        )

        phase_index === nothing && continue

        voltages[phase] = abs(
            complex_voltages[phase_index] -
            neutral_voltage
        )
    end

    return voltages
end


function find_feeder_path_buses(math::Dict, critical_bus::String)
    adjacency = Dict{String,Vector{String}}()
    for branch in values(math["branch"])
        from_bus = string(branch["f_bus"])
        to_bus = string(branch["t_bus"])
        push!(get!(adjacency, from_bus, String[]), to_bus)
        push!(get!(adjacency, to_bus, String[]), from_bus)
    end

    function shortest_path(start_bus::String, target_bus::String)
        start_bus == target_bus && return [start_bus]
        queue = [start_bus]
        parent = Dict{String,String}()
        visited = Set([start_bus])
        cursor = 1

        while cursor <= length(queue)
            current = queue[cursor]
            cursor += 1
            for neighbour in get(adjacency, current, String[])
                neighbour in visited && continue
                push!(visited, neighbour)
                parent[neighbour] = current
                if neighbour == target_bus
                    path = [target_bus]
                    while last(path) != start_bus
                        push!(path, parent[last(path)])
                    end
                    reverse!(path)
                    return path
                end
                push!(queue, neighbour)
            end
        end
        return nothing
    end

    candidates = NamedTuple[]
    for (transformer_id, transformer) in math["transformer"]
        transformer_number = tryparse(Int, transformer_id)
        (transformer_number === nothing || !iseven(transformer_number)) && continue
        _, lv_bus, _ = lv_side_and_bus(transformer)
        path = shortest_path(lv_bus, critical_bus)
        path === nothing && continue
        push!(candidates, (transformer_id=transformer_id, lv_bus=lv_bus, path=path))
    end

    isempty(candidates) && error("Geen voedende MV/LV-transformator gevonden voor bus $critical_bus.")
    feeder = candidates[argmin(length.(getproperty.(candidates, :path)))]
    midpoint_bus = feeder.path[cld(length(feeder.path), 2)]

    println("Voedende transformator: ", feeder.transformer_id)
    println("LV-bus transformator: ", feeder.lv_bus)
    println("Kortste pad: ", join(feeder.path, " -> "))
    println("Middenbus: ", midpoint_bus)

    return feeder.transformer_id, feeder.lv_bus, midpoint_bus, feeder.path
end


function evaluate_lv_voltages(
    math::Dict,
    result::Dict,
    lv_buses::Vector{String}
)
    voltage_values = NamedTuple[]

    for bus_id in lv_buses
        phase_voltages = bus_phase_voltages(
            math,
            result,
            bus_id
        )

        for phase in 1:3
            voltage = phase_voltages[phase]

            isnan(voltage) && continue

            push!(
                voltage_values,
                (
                    bus = bus_id,
                    phase = phase,
                    voltage = voltage
                )
            )
        end
    end

    isempty(voltage_values) &&
        error("Geen geldige LV-spanningen gevonden.")

    minimum_value = voltage_values[
        argmin([
            value.voltage
            for value in voltage_values
        ])
    ]

    maximum_value = voltage_values[
        argmax([
            value.voltage
            for value in voltage_values
        ])
    ]

    undervoltage =
        minimum_value.voltage < VMIN

    overvoltage =
        maximum_value.voltage > VMAX

    return (
        vm_min = minimum_value.voltage,
        vm_max = maximum_value.voltage,
        undervoltage = undervoltage,
        overvoltage = overvoltage,
        voltage_issue = undervoltage || overvoltage,
        critical_bus = minimum_value.bus,
        critical_phase = minimum_value.phase,
        critical_voltage = minimum_value.voltage
    )
end


function scale_lv_impedances!(
    math::Dict,
    impedance_scale::Real
)
    scale = Float64(impedance_scale)

    for (_, branch) in math["branch"]
        from_bus = string(branch["f_bus"])
        to_bus = string(branch["t_bus"])

        if is_lv_bus(math, from_bus) &&
           is_lv_bus(math, to_bus)

            if haskey(branch, "br_r")
                branch["br_r"] =
                    branch["br_r"] .* scale
            end

            if haskey(branch, "br_x")
                branch["br_x"] =
                    branch["br_x"] .* scale
            end
        end
    end

    return math
end


function set_and_fix_taps!(
    math::Dict,
    tap_value::Real
)
    for (transformer_id, transformer) in
        math["transformer"]

        transformer_number = tryparse(
            Int,
            transformer_id
        )

        transformer_number === nothing && continue
        iseven(transformer_number) || continue

        transformer["tm_lb"] = fill(
            minimum(TAP_STEPS),
            3
        )

        transformer["tm_ub"] = fill(
            maximum(TAP_STEPS),
            3
        )

        transformer["tm_set"] = fill(
            Float64(tap_value),
            3
        )

        transformer["tm_fix"] = fill(
            true,
            3
        )
    end

    return math
end


function set_taps_to_one_and_free!(
    math::Dict
)
    for (transformer_id, transformer) in
        math["transformer"]

        transformer_number = tryparse(
            Int,
            transformer_id
        )

        transformer_number === nothing && continue
        iseven(transformer_number) || continue

        transformer["tm_lb"] = fill(
            minimum(TAP_STEPS),
            3
        )

        transformer["tm_ub"] = fill(
            maximum(TAP_STEPS),
            3
        )

        transformer["tm_set"] = fill(
            1.0,
            3
        )

        transformer["tm_fix"] = fill(
            false,
            3
        )
    end

    return math
end


function test_load_level(
    math_template::Dict,
    saved_loads::Dict,
    lv_buses::Vector{String},
    load_kw::Float64
)
    math_test = deepcopy(math_template)

    set_all_loads_kw!(
        math_test,
        saved_loads,
        load_kw
    )

    pf_result = solve_pf(math_test)

    termination_status, primal_status, solved =
        result_status(pf_result)

    if !solved
        return (
            solved = false,
            vm_min = NaN,
            vm_max = NaN,
            undervoltage = false,
            overvoltage = false,
            critical_bus = "",
            critical_phase = 0,
            critical_voltage = NaN,
            termination_status = termination_status,
            primal_status = primal_status
        )
    end

    evaluation = evaluate_lv_voltages(
        math_test,
        pf_result,
        lv_buses
    )

    return (
        solved = true,
        vm_min = evaluation.vm_min,
        vm_max = evaluation.vm_max,
        undervoltage = evaluation.undervoltage,
        overvoltage = evaluation.overvoltage,
        critical_bus = evaluation.critical_bus,
        critical_phase = evaluation.critical_phase,
        critical_voltage = evaluation.critical_voltage,
        termination_status = termination_status,
        primal_status = primal_status
    )
end


function find_critical_load(
    math_with_true_taps::Dict,
    saved_loads::Dict
)
    lv_buses = find_lv_buses(
        math_with_true_taps
    )

    println()
    println("============================================================")
    println("FASE 1: KRITIEKE LOAD ZOEKEN")
    println("============================================================")
    println("Aantal LV-bussen: ", length(lv_buses))
    println("Werkelijke taps: ", TRUE_TAP)

    for impedance_scale in IMPEDANCE_SCALES_TO_TRY
        println()
        println(
            "Probeer impedantiefactor: ",
            impedance_scale
        )

        math_template = deepcopy(
            math_with_true_taps
        )

        scale_lv_impedances!(
            math_template,
            impedance_scale
        )

        start_result = test_load_level(
            math_template,
            saved_loads,
            lv_buses,
            START_LOAD_KW
        )

        if !start_result.solved
            println(
                "PF niet opgelost bij ",
                START_LOAD_KW,
                " kW."
            )

            continue
        end

        println(
            "Load = ",
            START_LOAD_KW,
            " kW | Vmin = ",
            round(start_result.vm_min, digits = 5),
            " | Vmax = ",
            round(start_result.vm_max, digits = 5)
        )

        if start_result.undervoltage
            return (
                critical_load_kw = START_LOAD_KW,
                safe_load_kw = 0.0,
                impedance_scale = Float64(impedance_scale),
                critical_bus = start_result.critical_bus,
                critical_phase = start_result.critical_phase,
                critical_voltage = start_result.critical_voltage,
                math_template = math_template,
                lv_buses = lv_buses
            )
        end

        safe_load_kw = START_LOAD_KW
        unsafe_result = nothing

        load_kw =
            START_LOAD_KW + LOAD_STEP_KW

        while load_kw <= MAX_LOAD_KW
            test_result = test_load_level(
                math_template,
                saved_loads,
                lv_buses,
                Float64(load_kw)
            )

            if !test_result.solved
                println(
                    "PF niet opgelost bij ",
                    load_kw,
                    " kW."
                )

                break
            end

            println(
                "Load = ",
                load_kw,
                " kW | Vmin = ",
                round(test_result.vm_min, digits = 5),
                " | Vmax = ",
                round(test_result.vm_max, digits = 5)
            )

            if test_result.undervoltage
                unsafe_result = test_result
                break
            end

            safe_load_kw = Float64(load_kw)
            load_kw += LOAD_STEP_KW
        end

        unsafe_result === nothing && continue

        unsafe_load_kw = Float64(load_kw)
        best_unsafe_result = unsafe_result

        println()
        println(
            "Onderspanning gevonden tussen ",
            safe_load_kw,
            " en ",
            unsafe_load_kw,
            " kW."
        )

        while unsafe_load_kw - safe_load_kw >
              LOAD_SEARCH_TOL_KW

            middle_load_kw =
                (safe_load_kw + unsafe_load_kw) / 2.0

            middle_result = test_load_level(
                math_template,
                saved_loads,
                lv_buses,
                middle_load_kw
            )

            if !middle_result.solved
                unsafe_load_kw = middle_load_kw
                continue
            end

            if middle_result.undervoltage
                unsafe_load_kw = middle_load_kw
                best_unsafe_result = middle_result
            else
                safe_load_kw = middle_load_kw
            end
        end

        println()
        println("Kritieke load gevonden:")
        println(
            "Laatste veilige load = ",
            round(safe_load_kw, digits = 4),
            " kW/load"
        )
        println(
            "Eerste onveilige load = ",
            round(unsafe_load_kw, digits = 4),
            " kW/load"
        )
        println(
            "Kritieke bus = ",
            best_unsafe_result.critical_bus
        )
        println(
            "Kritieke fase = ",
            best_unsafe_result.critical_phase
        )
        println(
            "Kritieke spanning = ",
            round(
                best_unsafe_result.critical_voltage,
                digits = 6
            ),
            " pu"
        )

        return (
            critical_load_kw = unsafe_load_kw,
            safe_load_kw = safe_load_kw,
            impedance_scale = Float64(impedance_scale),
            critical_bus = best_unsafe_result.critical_bus,
            critical_phase = best_unsafe_result.critical_phase,
            critical_voltage =
                best_unsafe_result.critical_voltage,
            math_template = math_template,
            lv_buses = lv_buses
        )
    end

    error(
        "Geen onderspanning gevonden tot " *
        "$(MAX_LOAD_KW) kW/load."
    )
end


function smoothstep(x::Float64)
    x_clamped = clamp(x, 0.0, 1.0)

    return x_clamped^2 *
           (3.0 - 2.0 * x_clamped)
end


function smooth_profile_value(
    hour::Float64,
    anchor_hours::Vector{Float64},
    anchor_factors::Vector{Float64}
)
    for index in 1:(length(anchor_hours) - 1)
        left_hour = anchor_hours[index]
        right_hour = anchor_hours[index + 1]

        if left_hour <= hour <= right_hour
            fraction =
                (hour - left_hour) /
                (right_hour - left_hour)

            smoothed_fraction = smoothstep(
                fraction
            )

            return anchor_factors[index] +
                   smoothed_fraction *
                   (
                       anchor_factors[index + 1] -
                       anchor_factors[index]
                   )
        end
    end

    return last(anchor_factors)
end


function create_household_profile(
    critical_load_kw::Float64
)
    source_file = joinpath(case_dir, "profiles", "day_profiles", "profile_319_day.csv")
    isfile(source_file) || error(
        "Geselecteerd profiel ontbreekt: $source_file. Voer eerst explore_casestudy4_profiles.jl uit."
    )

    source = _CSV.read(source_file, DataFrame; types=Dict(:Datetime => DateTime))
    nrow(source) == N_TIMESTEPS || error(
        "Het geselecteerde profiel moet $N_TIMESTEPS kwartierpunten bevatten; gevonden: $(nrow(source))."
    )
    :P_kW in propertynames(source) || error("Kolom P_kW ontbreekt in $source_file")

    original_kw = Float64.(source.P_kW)
    all(isfinite, original_kw) || error("Het geselecteerde profiel bevat ongeldige waarden.")
    maximum(original_kw) > 0.0 || error("Het geselecteerde profiel heeft geen positieve piek.")

    target_peak_kw = 1.20 * critical_load_kw
    load_values_kw = original_kw .* (target_peak_kw / maximum(original_kw))
    factors = load_values_kw ./ critical_load_kw
    times = DateTime.(source.Datetime)
    hours = collect(0:N_TIMESTEPS-1) .* (INTERVAL_MINUTES / 60.0)

    return (
        times = DateTime.(times),
        hours = Float64.(hours),
        factors = Float64.(factors),
        load_values_kw = Float64.(load_values_kw)
    )
end


function write_measurements(
    timestep::Int,
    math_true::Dict,
    pf_true::Dict
)
    Random.seed!(
        MEASUREMENT_SEED + timestep
    )

    sigma_tag = replace(
        string(SIGMA),
        "." => "p"
    )

    measurement_file = joinpath(
        tmp_dir,
        "meas_t$(timestep)_sigma_$(sigma_tag).csv"
    )

    _PMDSE.write_Testcase1_measurements(
        pf_true,
        math_true,
        measurement_file;
        σ = SIGMA
    )

    return measurement_file
end


function solve_se_with_tap_estimation(
    math_true::Dict,
    measurement_file::String
)
    println(
        "  [SE taps] Kopie van netwerk maken..."
    )

    math_se = deepcopy(
        math_true
    )

    println(
        "  [SE taps] Metingen en SE-model voorbereiden..."
    )

    setup_se!(
        math_se,
        measurement_file;
        actual_meas = false,
        rescaler = SE_RESCALER
    )

    println(
        "  [SE taps] Taps vrijzetten..."
    )

    set_taps_to_one_and_free!(
        math_se
    )

    println(
        "  [SE taps] Model opbouwen en Ipopt starten..."
    )

    result = _PMDSE.solve_mc_se_oltc(
        math_se,
        _PMD.IVRENPowerModel,
        opt
    )

    println(
        "  [SE taps] Berekening voltooid."
    )

    return result, math_se
end


function solve_se_only_taps_one(
    math_true::Dict,
    measurement_file::String
)
    math_se = deepcopy(math_true)

    setup_se!(
        math_se,
        measurement_file;
        actual_meas = false,
        rescaler = SE_RESCALER
    )

    set_and_fix_taps!(
        math_se,
        1.0
    )

    result = _PMDSE.solve_mc_se_oltc(
        math_se,
        _PMD.IVRENPowerModel,
        opt
    )

    return result, math_se
end


function estimated_taps_from_result(
    result::Dict
)
    taps = Dict{String, Float64}()

    solution_transformers = try
        get_solution_transformers(result)
    catch
        Dict()
    end

    for (transformer_id, transformer_solution) in
        solution_transformers

        transformer_number = tryparse(
            Int,
            transformer_id
        )

        transformer_number === nothing && continue
        iseven(transformer_number) || continue
        haskey(transformer_solution, "tap") || continue

        taps[transformer_id] =
            tap_scalar(transformer_solution["tap"])
    end

    return taps
end


function true_taps_from_math(math::Dict)
    taps = Dict{String, Float64}()

    for (transformer_id, transformer) in
        math["transformer"]

        transformer_number = tryparse(
            Int,
            transformer_id
        )

        transformer_number === nothing && continue
        iseven(transformer_number) || continue

        taps[transformer_id] =
            tap_scalar(transformer["tm_set"])
    end

    return taps
end


function taps_to_string(
    taps::Dict{String, Float64}
)
    isempty(taps) && return ""

    sorted_taps = sort(
        collect(taps);
        by = item -> parse(Int, item[1])
    )

    return join(
        [
            "$(transformer_id)=" *
            "$(round(tap, digits = 6))"
            for (transformer_id, tap) in sorted_taps
        ],
        " | "
    )
end


function empty_results_dataframe()
    return DataFrame(
        timestep = Int[],
        time = DateTime[],
        hour = Float64[],
        load_factor = Float64[],
        load_kw_per_load = Float64[],
        method = String[],
        critical_bus = String[],
        critical_phase = Int[],
        vm_a = Float64[],
        vm_b = Float64[],
        vm_c = Float64[],
        feeder_lv_bus = String[],
        feeder_vm_a = Float64[],
        feeder_vm_b = Float64[],
        feeder_vm_c = Float64[],
        midpoint_bus = String[],
        midpoint_vm_a = Float64[],
        midpoint_vm_b = Float64[],
        midpoint_vm_c = Float64[],
        vm_min_lv = Float64[],
        vm_max_lv = Float64[],
        undervoltage = Bool[],
        overvoltage = Bool[],
        voltage_issue = Bool[],
        estimated_taps = String[],
        correct_taps = Union{Missing, Int}[],
        total_taps = Union{Missing, Int}[],
        objective = Float64[],
        solve_time = Float64[],
        termination_status = String[],
        primal_status = String[],
        solved = Bool[]
    )
end


function add_result_row!(
    results::DataFrame,
    timestep::Int,
    time::DateTime,
    hour::Float64,
    load_factor::Float64,
    load_kw::Float64,
    method::String,
    math::Dict,
    result::Dict,
    critical_bus::String,
    critical_phase::Int,
    feeder_lv_bus::String,
    midpoint_bus::String,
    lv_buses::Vector{String};
    taps_string::String = "",
    correct_taps = missing,
    total_taps = missing
)
    termination_status, primal_status, solved =
        result_status(result)

    phase_voltages = bus_phase_voltages(
        math,
        result,
        critical_bus
    )
    feeder_phase_voltages = bus_phase_voltages(math, result, feeder_lv_bus)
    midpoint_phase_voltages = bus_phase_voltages(math, result, midpoint_bus)

    if solved
        evaluation = evaluate_lv_voltages(
            math,
            result,
            lv_buses
        )

        vm_min_lv = evaluation.vm_min
        vm_max_lv = evaluation.vm_max
        undervoltage = evaluation.undervoltage
        overvoltage = evaluation.overvoltage
        voltage_issue = evaluation.voltage_issue
    else
        vm_min_lv = NaN
        vm_max_lv = NaN
        undervoltage = false
        overvoltage = false
        voltage_issue = false
    end

    push!(
        results,
        (
            timestep,
            time,
            hour,
            load_factor,
            load_kw,
            method,
            critical_bus,
            critical_phase,
            phase_voltages[1],
            phase_voltages[2],
            phase_voltages[3],
            feeder_lv_bus,
            feeder_phase_voltages[1],
            feeder_phase_voltages[2],
            feeder_phase_voltages[3],
            midpoint_bus,
            midpoint_phase_voltages[1],
            midpoint_phase_voltages[2],
            midpoint_phase_voltages[3],
            vm_min_lv,
            vm_max_lv,
            undervoltage,
            overvoltage,
            voltage_issue,
            taps_string,
            correct_taps,
            total_taps,
            result_objective(result),
            result_solve_time(result),
            termination_status,
            primal_status,
            solved
        )
    )

    return results
end


function violation_indicator(values)
    return [
        !isnan(value) &&
        (value < VMIN || value > VMAX) ?
        1.0 : 0.0
        for value in values
    ]
end


function make_voltage_plots(
    results::DataFrame,
    location_specs,
    output_file::String
)
    phase_names = [
        "Fase A",
        "Fase B",
        "Fase C"
    ]

    phase_file_names = [
        "phase_A",
        "phase_B",
        "phase_C"
    ]

    x_ticks = [
        0.0,
        6.0,
        12.0,
        18.0,
        24.0
    ]

    x_tick_labels = [
        "00h",
        "06h",
        "12h",
        "18h",
        "24h"
    ]

    output_root, output_extension =
        splitext(output_file)

    figures = Any[]

    for location in location_specs
      phase_columns = location.columns
      for phase_index in 1:3
        phase_column =
            phase_columns[phase_index]

        phase_name =
            phase_names[phase_index]

        pf_truth = filter(
            row -> row.method == "PF ground truth",
            results
        )

        pf_wrong = filter(
            row -> row.method == "PF taps = 1.0",
            results
        )

        se_with_taps = filter(
            row -> row.method == "SE with tap estimation",
            results
        )

        se_only = filter(
            row -> row.method == "SE only, taps = 1.0",
            results
        )

        sort!(pf_truth, :timestep)
        sort!(pf_wrong, :timestep)
        sort!(se_with_taps, :timestep)
        sort!(se_only, :timestep)

        hours = Float64.(pf_truth.hour)

        voltage_pf_truth =
            Float64.(pf_truth[!, phase_column])

        voltage_pf_wrong =
            Float64.(pf_wrong[!, phase_column])

        voltage_se_with_taps =
            Float64.(se_with_taps[!, phase_column])

        voltage_se_only =
            Float64.(se_only[!, phase_column])

        all_voltages = vcat(
            voltage_pf_truth,
            voltage_pf_wrong,
            voltage_se_with_taps,
            voltage_se_only
        )

        valid_voltages = filter(
            value -> !isnan(value),
            all_voltages
        )

        isempty(valid_voltages) &&
            error("Geen geldige spanningen voor $phase_name.")

        y_limits = (
            min(minimum(valid_voltages), VMIN) - 0.01,
            max(maximum(valid_voltages), VMAX) + 0.01
        )


        pf_plot = Plots.plot(
            hours,
            voltage_pf_wrong;
            label = "PF taps = 1.0",
            color = :lightgray,
            linestyle = :dot,
            linewidth = 2.0,
            xlabel = "",
            ylabel = "Spanningsmagnitude [pu]",
            title = "Power-flowvergelijking",
            xlims = (0.0, 24.0),
            ylims = y_limits,
            xticks = (x_ticks, x_tick_labels),
            legend = :topright,
            legend_background_color = :white,
            grid = true,
            gridalpha = 0.20,
            framestyle = :box
        )

        Plots.plot!(
            pf_plot,
            hours,
            voltage_pf_truth;
            label = "PF ground truth (taps = 1.05)",
            color = :black,
            linestyle = :dash,
            linewidth = 2.3
        )

        Plots.hline!(
            pf_plot,
            [VMIN];
            label = "Ondergrens",
            color = :orange,
            linewidth = 1.4
        )

        Plots.hline!(
            pf_plot,
            [VMAX];
            label = "Bovengrens",
            color = :darkred,
            linestyle = :dash,
            linewidth = 1.2
        )

        pf_indicator = Plots.plot(
            hours,
            violation_indicator(voltage_pf_wrong);
            label = false,
            color = :red,
            fillrange = 0.0,
            fillcolor = :red,
            fillalpha = 0.40,
            seriestype = :steppost,
            xlabel = "Tijd",
            xlims = (0.0, 24.0),
            ylims = (-0.05, 1.05),
            xticks = (x_ticks, x_tick_labels),
            yticks = ([0.0, 1.0], ["0", "1"]),
            legend = false,
            grid = false,
            framestyle = :box
        )

        Plots.plot!(
            pf_indicator,
            hours,
            violation_indicator(voltage_pf_truth);
            label = false,
            color = :black,
            seriestype = :steppost,
            linewidth = 1.2
        )

        pf_combined = Plots.plot(
            pf_plot,
            pf_indicator;
            layout = Plots.grid(
                2,
                1;
                heights = [0.86, 0.14]
            ),
            link = :x
        )


        se_plot = Plots.plot(
            hours,
            voltage_pf_truth;
            label = "PF ground truth",
            color = :black,
            linestyle = :dash,
            linewidth = 2.3,
            xlabel = "",
            ylabel = "Spanningsmagnitude [pu]",
            title = "State-estimationvergelijking",
            xlims = (0.0, 24.0),
            ylims = y_limits,
            xticks = (x_ticks, x_tick_labels),
            legend = :topright,
            legend_background_color = :white,
            grid = true,
            gridalpha = 0.20,
            framestyle = :box
        )

        Plots.plot!(
            se_plot,
            hours,
            voltage_se_with_taps;
            label = "SE with tap estimation",
            color = :gray,
            linestyle = :solid,
            linewidth = 2.2
        )

        Plots.plot!(
            se_plot,
            hours,
            voltage_se_only;
            label = "SE only, taps = 1.0",
            color = :red,
            linestyle = :dot,
            linewidth = 1.8,
            marker = :circle,
            markersize = 1.6,
            markerstrokewidth = 0
        )

        Plots.hline!(
            se_plot,
            [VMIN];
            label = "Ondergrens",
            color = :orange,
            linewidth = 1.4
        )

        Plots.hline!(
            se_plot,
            [VMAX];
            label = "Bovengrens",
            color = :darkred,
            linestyle = :dash,
            linewidth = 1.2
        )

        se_indicator = Plots.plot(
            hours,
            violation_indicator(voltage_se_only);
            label = false,
            color = :red,
            fillrange = 0.0,
            fillcolor = :red,
            fillalpha = 0.40,
            seriestype = :steppost,
            xlabel = "Tijd",
            xlims = (0.0, 24.0),
            ylims = (-0.05, 1.05),
            xticks = (x_ticks, x_tick_labels),
            yticks = ([0.0, 1.0], ["0", "1"]),
            legend = false,
            grid = false,
            framestyle = :box
        )

        Plots.plot!(
            se_indicator,
            hours,
            violation_indicator(voltage_se_with_taps);
            label = false,
            color = :green,
            fillrange = 0.0,
            fillcolor = :green,
            fillalpha = 0.35,
            seriestype = :steppost
        )

        se_combined = Plots.plot(
            se_plot,
            se_indicator;
            layout = Plots.grid(
                2,
                1;
                heights = [0.86, 0.14]
            ),
            link = :x
        )

        complete_plot = Plots.plot(
            pf_combined,
            se_combined;
            layout = (1, 2),
            size = (1400, 560),
            plot_title =
                "$phase_name op $(location.label) $(location.bus)",
            margin = 5 * Plots.mm
        )

        phase_output_file =
            "$(output_root)_$(location.file_tag)_$(phase_file_names[phase_index])" *
            "$(output_extension)"

        Plots.savefig(
            complete_plot,
            phase_output_file
        )

        println(
            "Figuur opgeslagen: ",
            phase_output_file
        )

        push!(
            figures,
            complete_plot
        )
      end
    end

    return figures
end


println()
println("============================================================")
println("CASE STUDY 4 START")
println("============================================================")
println("Netwerk: ", MASTER_FILE)
println("Werkelijke taps: ", TRUE_TAP)
println("Sigma: ", SIGMA)
println(
    "Tijdstappen: ",
    N_TIMESTEPS,
    " van ",
    INTERVAL_MINUTES,
    " minuten"
)

engineering_model = _PMD.parse_file(
    master_file(MASTER_FILE),
    transformations = [
        _PMD.transform_loops!,
        _PMD.remove_all_bounds!
    ]
)

math_base = _PMD.transform_data_model(
    engineering_model,
    kron_reduce = false,
    phase_project = false
)

_PMD.add_start_vrvi!(math_base)
ground_neutral_buses!(math_base)


math_true_template = deepcopy(
    math_base
)

set_and_fix_taps!(
    math_true_template,
    TRUE_TAP
)

true_taps = true_taps_from_math(
    math_true_template
)

println()
println("Echte tapstanden:")
println(taps_to_string(true_taps))


saved_loads = save_base_loads(
    math_true_template
)

println(
    "Aantal loads: ",
    length(saved_loads)
)


critical_setup = find_critical_load(
    math_true_template,
    saved_loads
)

critical_load_kw =
    critical_setup.critical_load_kw

safe_load_kw =
    critical_setup.safe_load_kw

selected_impedance_scale =
    critical_setup.impedance_scale

critical_bus =
    critical_setup.critical_bus

critical_phase =
    critical_setup.critical_phase

critical_voltage =
    critical_setup.critical_voltage

math_profile_template =
    critical_setup.math_template

lv_buses =
    critical_setup.lv_buses

feeder_transformer, feeder_lv_bus, midpoint_bus, feeder_path =
    find_feeder_path_buses(math_profile_template, critical_bus)


profile = create_household_profile(
    critical_load_kw
)

profile_file = joinpath(
    results_dir,
    "casestudy4_load_profile_$(MASTER_TAG)_15min.csv"
)

profile_table = DataFrame(
    timestep = collect(1:N_TIMESTEPS),
    time = profile.times,
    hour = profile.hours,
    load_factor = profile.factors,
    load_kw_per_load = profile.load_values_kw
)

_CSV.write(
    profile_file,
    profile_table
)

println()
println("============================================================")
println("FASE 2: 15-MINUTENPROFIEL")
println("============================================================")
println("Aantal punten: ", N_TIMESTEPS)
println(
    "Maximum load: ",
    round(maximum(profile.load_values_kw), digits = 4),
    " kW/load"
)
println("Profiel opgeslagen: ", profile_file)


println()
println("============================================================")
println("FASE 3: 24-UURSIMULATIE")
println("============================================================")


RESUME_RUN = false


START_TIMESTEP = nothing


EXPECTED_METHODS = Set([
    "PF ground truth",
    "PF taps = 1.0",
    "SE with tap estimation",
    "SE only, taps = 1.0"
])


results_file = joinpath(
    results_dir,
    "casestudy4_timeseries_$(MASTER_TAG)_15min_tap1p05_sigma0p01_three_locations.csv"
)

temporary_results_file =
    results_file * ".tmp"


function save_results_safely(
    results::DataFrame,
    results_file::String,
    temporary_results_file::String
)
    _CSV.write(
        temporary_results_file,
        results
    )

    mv(
        temporary_results_file,
        results_file;
        force = true
    )

    return nothing
end


function load_completed_results(
    results_file::String
)
    if !isfile(results_file)
        println(
            "Geen bestaand resultatenbestand gevonden."
        )
        println(
            "De simulatie begint bij timestep 1."
        )

        return empty_results_dataframe()
    end

    println(
        "Bestaande resultaten worden ingelezen:"
    )
    println(results_file)

    loaded_results = _CSV.read(
        results_file,
        DataFrame;
        types = Dict(
            :time => DateTime,
            :method => String,
            :critical_bus => String,
            :feeder_lv_bus => String,
            :midpoint_bus => String,
            :estimated_taps => String,
            :termination_status => String,
            :primal_status => String
        )
    )

    expected_columns = propertynames(empty_results_dataframe())
    missing_columns = setdiff(expected_columns, propertynames(loaded_results))
    isempty(missing_columns) || error(
        "Bestaande resultaten missen kolommen: $(join(missing_columns, ", "))"
    )
    loaded_results = select(loaded_results, expected_columns)

    completed_timesteps = Int[]

    for timestep_group in groupby(
        loaded_results,
        :timestep
    )
        timestep_number = Int(
            first(timestep_group.timestep)
        )

        methods_in_timestep = Set(
            String.(timestep_group.method)
        )

        correct_number_of_rows =
            nrow(timestep_group) ==
            length(EXPECTED_METHODS)

        all_methods_present =
            methods_in_timestep ==
            EXPECTED_METHODS

        if correct_number_of_rows &&
           all_methods_present

            push!(
                completed_timesteps,
                timestep_number
            )
        else
            println(
                "Onvolledige timestep gevonden: ",
                timestep_number,
                ". Deze timestep wordt opnieuw berekend."
            )
        end
    end

    completed_set = Set(
        completed_timesteps
    )

    filter!(
        row ->
            Int(row.timestep) in completed_set,
        loaded_results
    )

    sort!(
        loaded_results,
        [:timestep, :method]
    )

    println(
        "Aantal volledig opgeslagen tijdstappen: ",
        length(completed_timesteps)
    )

    return loaded_results
end


results = if RESUME_RUN
    load_completed_results(
        results_file
    )
else
    println(
        "RESUME_RUN = false: resultaten worden opnieuw opgebouwd."
    )

    empty_results_dataframe()
end


completed_timesteps = Set(
    Int.(results.timestep)
)


first_timestep = if START_TIMESTEP === nothing
    first_missing_timestep = findfirst(
        timestep ->
            !(timestep in completed_timesteps),
        1:N_TIMESTEPS
    )

    if first_missing_timestep === nothing
        N_TIMESTEPS + 1
    else
        first_missing_timestep
    end
else
    clamp(
        Int(START_TIMESTEP),
        1,
        N_TIMESTEPS + 1
    )
end


if nrow(results) > 0 &&
   any(results.timestep .>= first_timestep)

    filter!(
        row ->
            row.timestep < first_timestep,
        results
    )

    save_results_safely(
        results,
        results_file,
        temporary_results_file
    )
end


println()
println(
    "Eerste te berekenen timestep: ",
    first_timestep
)


timesteps_to_run = if first_timestep <= N_TIMESTEPS
    first_timestep:N_TIMESTEPS
else
    1:0
end


if first_timestep > N_TIMESTEPS
    println(
        "Alle ",
        N_TIMESTEPS,
        " tijdstappen zijn al volledig berekend."
    )
end


for timestep in timesteps_to_run
    current_time =
        profile.times[timestep]

    current_hour =
        profile.hours[timestep]

    current_factor =
        profile.factors[timestep]

    current_load_kw =
        profile.load_values_kw[timestep]

    println()
    println(
        "Timestep ",
        timestep,
        "/",
        N_TIMESTEPS,
        " | ",
        Dates.format(current_time, "HH:MM"),
        " | factor = ",
        round(current_factor, digits = 4),
        " | load = ",
        round(current_load_kw, digits = 4),
        " kW/load"
    )


    math_true = deepcopy(
        math_profile_template
    )

    set_all_loads_kw!(
        math_true,
        saved_loads,
        current_load_kw
    )

    set_and_fix_taps!(
        math_true,
        TRUE_TAP
    )

    pf_true = solve_pf(
        math_true
    )

    _, _, pf_true_solved =
        result_status(pf_true)

    pf_true_solved ||
        error(
            "PF ground truth niet opgelost op timestep $timestep."
        )


    math_pf_wrong = deepcopy(
        math_true
    )

    set_and_fix_taps!(
        math_pf_wrong,
        1.0
    )

    pf_wrong = solve_pf(
        math_pf_wrong
    )


    measurement_file = write_measurements(
        timestep,
        math_true,
        pf_true
    )


    se_with_taps, math_se_with_taps =
        solve_se_with_tap_estimation(
            math_true,
            measurement_file
        )

    estimated_taps =
        estimated_taps_from_result(
            se_with_taps
        )

    correct_taps, total_taps =
        count_correct_tap_estimations(
            math_true,
            se_with_taps;
            tap_steps = TAP_STEPS
        )


    se_only, math_se_only =
        solve_se_only_taps_one(
            math_true,
            measurement_file
        )


    add_result_row!(
        results,
        timestep,
        current_time,
        current_hour,
        current_factor,
        current_load_kw,
        "PF ground truth",
        math_true,
        pf_true,
        critical_bus,
        critical_phase,
        feeder_lv_bus,
        midpoint_bus,
        lv_buses;
        taps_string = "all=$(TRUE_TAP)"
    )

    add_result_row!(
        results,
        timestep,
        current_time,
        current_hour,
        current_factor,
        current_load_kw,
        "PF taps = 1.0",
        math_pf_wrong,
        pf_wrong,
        critical_bus,
        critical_phase,
        feeder_lv_bus,
        midpoint_bus,
        lv_buses;
        taps_string = "all=1.0"
    )

    add_result_row!(
        results,
        timestep,
        current_time,
        current_hour,
        current_factor,
        current_load_kw,
        "SE with tap estimation",
        math_se_with_taps,
        se_with_taps,
        critical_bus,
        critical_phase,
        feeder_lv_bus,
        midpoint_bus,
        lv_buses;
        taps_string =
            taps_to_string(estimated_taps),
        correct_taps = correct_taps,
        total_taps = total_taps
    )

    add_result_row!(
        results,
        timestep,
        current_time,
        current_hour,
        current_factor,
        current_load_kw,
        "SE only, taps = 1.0",
        math_se_only,
        se_only,
        critical_bus,
        critical_phase,
        feeder_lv_bus,
        midpoint_bus,
        lv_buses;
        taps_string = "all=1.0"
    )


    if !SAVE_MEASUREMENTS &&
       isfile(measurement_file)

        rm(
            measurement_file;
            force = true
        )
    end


    save_results_safely(
        results,
        results_file,
        temporary_results_file
    )

    println(
        "  Checkpoint veilig opgeslagen na timestep ",
        timestep,
        "."
    )


    if timestep % 12 == 0
        println(
            "  Geschatte taps: ",
            taps_to_string(estimated_taps)
        )

        println(
            "  Correcte taps: ",
            correct_taps,
            "/",
            total_taps
        )
    end
end


save_results_safely(
    results,
    results_file,
    temporary_results_file
)

println()
println(
    "Definitieve resultaten opgeslagen:"
)
println(results_file)


tap_estimation_rows = filter(
    row -> row.method == "SE with tap estimation",
    results
)

number_correct_timesteps = count(
    row ->
        !ismissing(row.correct_taps) &&
        !ismissing(row.total_taps) &&
        row.correct_taps == row.total_taps,
    eachrow(tap_estimation_rows)
)

summary = DataFrame(
    master_file = [MASTER_FILE],
    true_tap = [TRUE_TAP],
    sigma = [SIGMA],
    measurement_seed = [MEASUREMENT_SEED],
    interval_minutes = [INTERVAL_MINUTES],
    total_timesteps = [N_TIMESTEPS],
    vmin = [VMIN],
    vmax = [VMAX],
    safe_load_kw_per_load = [safe_load_kw],
    critical_load_kw_per_load = [critical_load_kw],
    impedance_scale = [selected_impedance_scale],
    critical_bus = [critical_bus],
    critical_phase = [critical_phase],
    critical_voltage = [critical_voltage],
    feeder_transformer = [feeder_transformer],
    feeder_lv_bus = [feeder_lv_bus],
    midpoint_bus = [midpoint_bus],
    feeder_path = [join(feeder_path, " -> ")],
    profile_max_factor = [maximum(profile.factors)],
    profile_max_kw_per_load = [
        maximum(profile.load_values_kw)
    ],
    true_taps = [
        taps_to_string(true_taps)
    ],
    timesteps_all_taps_correct = [
        number_correct_timesteps
    ]
)

summary_file = joinpath(
    results_dir,
    "casestudy4_summary_$(MASTER_TAG)_15min_tap1p05_sigma0p01_three_locations.csv"
)

_CSV.write(
    summary_file,
    summary
)


plot_file = joinpath(
    plot_dir,
    "casestudy4_voltage_$(MASTER_TAG)_15min_tap1p05_sigma0p01_three_locations.png"
)

voltage_plots = make_voltage_plots(
    results,
    [
        (label="kritieke bus", bus=critical_bus, file_tag="critical_bus", columns=[:vm_a, :vm_b, :vm_c]),
        (label="middenbus", bus=midpoint_bus, file_tag="midpoint_bus", columns=[:midpoint_vm_a, :midpoint_vm_b, :midpoint_vm_c]),
        (label="LV-bus van voedende transfo", bus=feeder_lv_bus, file_tag="feeder_lv_bus", columns=[:feeder_vm_a, :feeder_vm_b, :feeder_vm_c])
    ],
    plot_file
)

for voltage_plot in voltage_plots
    display(voltage_plot)
end


if !SAVE_MEASUREMENTS &&
   isdir(tmp_dir)

    rm(
        tmp_dir;
        recursive = true,
        force = true
    )
end


println()
println("============================================================")
println("CASE STUDY 4 KLAAR")
println("============================================================")
println("Echte taps: ", TRUE_TAP)
println("Sigma: ", SIGMA)
println(
    "Interval: ",
    INTERVAL_MINUTES,
    " minuten"
)
println(
    "Aantal tijdstippen: ",
    N_TIMESTEPS
)
println(
    "Kritieke load: ",
    round(critical_load_kw, digits = 4),
    " kW/load"
)
println(
    "Kritieke bus/fase: ",
    critical_bus,
    " / ",
    critical_phase
)
println(
    "Tijdstippen met alle taps correct: ",
    number_correct_timesteps,
    "/",
    N_TIMESTEPS
)
println("Profiel: ", profile_file)
println("Resultaten: ", results_file)
println("Summary: ", summary_file)
println("Figuren staan in: ", plot_dir)
