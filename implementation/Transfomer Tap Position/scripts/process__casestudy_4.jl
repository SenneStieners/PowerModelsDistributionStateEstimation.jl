using Pkg
Pkg.activate(".")

using CSV
using DataFrames
using Plots
using Measures
using LaTeXStrings
using Printf

base_dir = dirname(@__DIR__)
results_dir = joinpath(base_dir, "Casestudy4", "results")
out_dir = joinpath(base_dir, "ProcessedResults")
mkpath(out_dir)

process_master_tag = "Master_5"

function newest_matching_file(folder::String, parts::Vector{String})
    files = String[]
    for (root, _, names) in walkdir(folder), name in names
        if endswith(lowercase(name), ".csv") && all(part -> occursin(part, name), parts)
            push!(files, joinpath(root, name))
        end
    end
    isempty(files) && error("Geen passend CSV-bestand gevonden in $folder")
    return files[argmax(mtime.(files))]
end

results_path = newest_matching_file(results_dir, ["casestudy4_timeseries", process_master_tag, "15min", "three_locations"])
summary_path = newest_matching_file(results_dir, ["casestudy4_summary", process_master_tag, "15min", "three_locations"])
df = CSV.read(results_path, DataFrame)
summary = CSV.read(summary_path, DataFrame)

lower_limit = Float64(first(summary.vmin))
upper_limit = Float64(first(summary.vmax))

locations = [
    (label="Critical bus", bus=string(first(summary.critical_bus)), file_tag="critical_bus", column_prefix="vm_"),
    (label="Midpoint bus", bus=string(first(summary.midpoint_bus)), file_tag="midpoint_bus", column_prefix="midpoint_vm_"),
    (label="Transformer LV-side bus", bus=string(first(summary.feeder_lv_bus)), file_tag="feeder_lv_bus", column_prefix="feeder_vm_")
]

phases = [(name="A", suffix="a"), (name="B", suffix="b"), (name="C", suffix="c")]

methods = [
    (source="PF taps = 1.0", label="PF with wrong taps", short="PF wrong", color="#D62728", style=:solid, width=2.7),
    (source="PF ground truth", label="PF ground truth", short="PF true", color="#2CA02C", style=:solid, width=2.7),
    (source="SE with tap estimation", label="SE with tap estimation", short="SE tap", color="#1F77B4", style=:solid, width=2.7),
    (source="SE only, taps = 1.0", label="SE without tap estimation", short="SE no tap", color="#9467BD", style=:solid, width=2.7)
]

violation(values) = [isfinite(v) && (v < lower_limit || v > upper_limit) ? 1.0 : 0.0 for v in values]

default(fontfamily="Computer Modern", framestyle=:box, grid=true, gridalpha=0.18,
    tickfontsize=16, guidefontsize=20, legendfontsize=14, titlefontsize=24)

for location in locations
    main_plots = Any[]
    detection_plots = Any[]

    for (phase_index, phase) in enumerate(phases)
        voltage_column = Symbol(location.column_prefix * phase.suffix)
        voltage_column in propertynames(df) || error(
            "Kolom $voltage_column ontbreekt. Voer Casestudy4.jl opnieuw uit."
        )

        main_plot = plot(
            xlabel="", ylabel=phase_index == 1 ? "Voltage magnitude |U| [p.u.]" : "",
            title="($(('a', 'b', 'c')[phase_index]))\nPhase $(phase.name)\n ",
            titlefontvalign=:bottom,
            titlevspan=0.15,
            xlims=(0.0, 24.0), ylims=(0.8, 1.2), yticks=0.8:0.05:1.2,
            xticks=false, legend=phase_index == 3 ? :topright : false,
            left_margin=phase_index == 1 ? 10mm : 2mm, right_margin=1mm, top_margin=12mm
        )
        indicator_plot = plot(
            xlabel="Time [h]", ylabel=phase_index == 1 ? "Limit detection" : "",
            xlims=(0.0, 24.0), ylims=(0.8, 4.8), xticks=0:3:24,
            yticks=phase_index == 1 ? (1:4, [method.short for method in methods]) : false,
            legend=false,
            grid=false, left_margin=phase_index == 1 ? 10mm : 1mm,
            right_margin=1mm, bottom_margin=12mm
        )
        hline!(indicator_plot, 1:4; color=:gray85, linewidth=1.0, label=false)

        for (method_index, method) in enumerate(methods)
            sub = sort(filter(row -> row.method == method.source, df), :timestep)
            hours = Float64.(sub.hour)
            voltages = Float64.(sub[!, voltage_column])
            finite = isfinite.(hours) .& isfinite.(voltages)
            plot!(main_plot, hours[finite], voltages[finite]; label=method.label,
                color=method.color, linestyle=method.style, linewidth=method.width)

            detection_level = method_index .+ 0.65 .* violation(voltages)
            plot!(indicator_plot, hours, detection_level;
                label=false, color=method.color, linestyle=:solid,
                linewidth=2.3, seriestype=:steppost,
                fillrange=method_index, fillcolor=method.color,
                fillalpha=0.30)
        end

        hline!(main_plot, [lower_limit, upper_limit];
            label="Voltage limits ($(lower_limit)–$(upper_limit) p.u.)",
            color=:black, linestyle=:dot, linewidth=3.5)

        push!(main_plots, main_plot)
        push!(detection_plots, indicator_plot)
    end

    combined = plot(main_plots..., detection_plots...;
        layout=grid(2, 3; heights=[0.72, 0.28]), link=:x,
        size=(1800, 760))

    root = joinpath(out_dir, "casestudy4_voltage_limit_detection_$(location.file_tag)")
    savefig(combined, root * ".pdf")
    println("Opgeslagen: ", root, ".pdf")
end

critical_location = first(locations)
selected_phases = phases[2:3]
critical_main_plots = Any[]
critical_detection_plots = Any[]

for (phase_index, phase) in enumerate(selected_phases)
    voltage_column = Symbol(critical_location.column_prefix * phase.suffix)
    voltage_column in propertynames(df) || error(
        "Kolom $voltage_column ontbreekt. Voer Casestudy4.jl opnieuw uit."
    )

    main_plot = plot(
        xlabel="",
        ylabel=phase_index == 1 ? "Voltage magnitude |U| [p.u.]" : "",
        title="($(('a', 'b')[phase_index]))\nPhase $(phase.name)\n ",
        titlefontvalign=:bottom,
        titlevspan=0.15,
        xlims=(0.0, 24.0), ylims=(0.8, 1.2), yticks=0.8:0.05:1.2,
        xticks=false, legend=phase_index == 2 ? :topright : false,
        left_margin=phase_index == 1 ? 10mm : 2mm,
        right_margin=1mm, top_margin=12mm
    )

    indicator_plot = plot(
        xlabel="Time [h]",
        ylabel=phase_index == 1 ? "Limit detection" : "",
        xlims=(0.0, 24.0), ylims=(0.8, 4.8), xticks=0:3:24,
        yticks=phase_index == 1 ? (1:4, [method.short for method in methods]) : false,
        legend=false, grid=false,
        left_margin=phase_index == 1 ? 10mm : 1mm,
        right_margin=1mm, bottom_margin=12mm
    )
    hline!(indicator_plot, 1:4; color=:gray85, linewidth=1.0, label=false)

    for (method_index, method) in enumerate(methods)
        sub = sort(filter(row -> row.method == method.source, df), :timestep)
        hours = Float64.(sub.hour)
        voltages = Float64.(sub[!, voltage_column])
        finite = isfinite.(hours) .& isfinite.(voltages)

        plot!(main_plot, hours[finite], voltages[finite];
            label=method.label, color=method.color,
            linestyle=method.style, linewidth=method.width)

        detection_level = method_index .+ 0.65 .* violation(voltages)
        plot!(indicator_plot, hours, detection_level;
            label=false, color=method.color, linestyle=:solid,
            linewidth=2.3, seriestype=:steppost,
            fillrange=method_index, fillcolor=method.color,
            fillalpha=0.30)
    end

    hline!(main_plot, [lower_limit, upper_limit];
        label="Voltage limits ($(lower_limit)–$(upper_limit) p.u.)",
        color=:black, linestyle=:dot, linewidth=3.5)

    push!(critical_main_plots, main_plot)
    push!(critical_detection_plots, indicator_plot)
end

critical_bc_plot = plot(
    critical_main_plots...,
    critical_detection_plots...;
    layout=grid(2, 2; heights=[0.72, 0.28]),
    link=:x,
    size=(1250, 760)
)

critical_bc_file = joinpath(
    out_dir,
    "casestudy4_voltage_limit_detection_critical_bus_phases_BC.pdf"
)
savefig(critical_bc_plot, critical_bc_file)
println("Opgeslagen: ", critical_bc_file)

three_panel_specs = [
    (bus="LV feeder bus", phase="C", column=:feeder_vm_c),
    (bus="Critical bus", phase="B", column=:vm_b),
    (bus="Critical bus", phase="C", column=:vm_c)
]
three_panel_main_plots = Any[]
three_panel_detection_plots = Any[]
three_panel_voltage_ticks = collect(0.8:0.05:1.10)
three_panel_voltage_ticklabels = [@sprintf("%.2f", tick) for tick in three_panel_voltage_ticks]

for (panel_index, panel) in enumerate(three_panel_specs)
    panel.column in propertynames(df) || error(
        "Kolom $(panel.column) ontbreekt. Voer Casestudy4.jl opnieuw uit."
    )

    main_plot = plot(
        xlabel="",
        ylabel=panel_index == 1 ? "Voltage magnitude |U| [p.u.]" : "",
        title="($(('a', 'b', 'c')[panel_index]))\n$(panel.bus) – Phase $(panel.phase)\n ",
        titlefontvalign=:bottom,
        titlevspan=0.15,
        xlims=(0.0, 24.0), ylims=(0.8, 1.125),
        yticks=panel_index == 1 ?
            (three_panel_voltage_ticks, three_panel_voltage_ticklabels) :
            (three_panel_voltage_ticks, fill("", length(three_panel_voltage_ticks))),
        ytickfontsize=18,
        tick_direction=:in,
        xticks=false, legend=false,
        left_margin=panel_index == 1 ? 4mm : 0mm,
        right_margin=0mm, top_margin=15mm, bottom_margin=0mm
    )

    indicator_plot = plot(
        xlabel="Time [h]",
        ylabel="",
        xlims=(0.0, 24.0), ylims=(0.8, 4.8), xticks=0:3:24,
        yticks=panel_index == 1 ? (1:4, [method.short for method in methods]) : false,
        ytickfontsize=20,
        xtickfontsize=20,
        legend=false, grid=false,
        left_margin=panel_index == 1 ? 8mm : 0mm,
        right_margin=0mm, top_margin=0mm, bottom_margin=17mm
    )
    hline!(indicator_plot, 1:4; color=:gray85, linewidth=1.0, label=false)

    for (method_index, method) in enumerate(methods)
        sub = sort(filter(row -> row.method == method.source, df), :timestep)
        hours = Float64.(sub.hour)
        voltages = Float64.(sub[!, panel.column])
        finite = isfinite.(hours) .& isfinite.(voltages)

        plot!(main_plot, hours[finite], voltages[finite];
            label=method.label, color=method.color,
            linestyle=method.style, linewidth=method.width)

        detection_level = method_index .+ 0.65 .* violation(voltages)
        plot!(indicator_plot, hours, detection_level;
            label=false, color=method.color, linestyle=:solid,
            linewidth=2.3, seriestype=:steppost,
            fillrange=method_index, fillcolor=method.color,
            fillalpha=0.30)
    end

    hline!(main_plot, [lower_limit, upper_limit];
        label="Voltage limits ($(lower_limit)–$(upper_limit) p.u.)",
        color=:black, linestyle=:dot, linewidth=3.5)

    push!(three_panel_main_plots, main_plot)
    push!(three_panel_detection_plots, indicator_plot)
end

three_panel_legend = plot(
    axis=false,
    grid=false,
    framestyle=:none,
    legend=false,
    left_margin=-12mm,
    right_margin=0mm,
    xlims=(0.0, 1.0),
    ylims=(0.0, 1.0)
)

legend_entries = Any[
    (label=method.label, color=method.color,
     linestyle=method.style, linewidth=method.width)
    for method in methods
]
push!(legend_entries, (
    label="Voltage limits ($(lower_limit)–$(upper_limit) p.u.)",
    color=:black,
    linestyle=:dot,
    linewidth=3.5
))
legend_y = range(0.63, 0.37; length=length(legend_entries))


plot!(three_panel_legend,
    [0.01, 0.99, 0.99, 0.01, 0.01],
    [0.68, 0.68, 0.32, 0.32, 0.68];
    color=:black, linewidth=1.2, label=false)
for (entry, y) in zip(legend_entries, legend_y)
    plot!(three_panel_legend, [0.05, 0.27], [y, y];
        label=false,
        color=entry.color,
        linestyle=entry.linestyle,
        linewidth=entry.linewidth)
    annotate!(three_panel_legend, 0.31, y,
        text(entry.label, 20, "Computer Modern", :left))
end

three_panel_layout = @layout [grid(2, 3, heights=[0.72, 0.28]) legend_column{0.27w}]
three_panel_plot = plot(
    three_panel_main_plots...,
    three_panel_detection_plots...,
    three_panel_legend;
    layout=three_panel_layout,
    link=:x,
    size=(2520, 760)
)

three_panel_file = joinpath(
    out_dir,
    "casestudy4_voltage_limit_detection_feeder_C_critical_bus_phases_BC.pdf"
)
savefig(three_panel_plot, three_panel_file)
println("Opgeslagen: ", three_panel_file)
