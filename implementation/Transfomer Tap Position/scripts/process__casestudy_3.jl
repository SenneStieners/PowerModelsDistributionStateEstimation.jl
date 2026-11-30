using Pkg
Pkg.activate(".")
Pkg.status()

using CSV
using DataFrames
using Printf
using Plots
using StatsPlots
using Measures

base_dir = dirname(@__DIR__)
out_dir = joinpath(base_dir, "ProcessedResults")
mkpath(out_dir)

SIGMAS_FIG = [0.00334, 0.00667, 0.01000, 0.01334, 0.01667]

function sigma_label(sigma)
    return @sprintf("%.4f", sigma)
end

function find_all_sigmas_csv(folder; prefer_repaired::Bool = false)
    files = String[]

    for (root, _, fs) in walkdir(folder)
        for f in fs
            if endswith(f, ".csv") &&
               occursin("results_", f) &&
               occursin("all_sigmas", f)

                if prefer_repaired
                    occursin("complete_repaired", f) && push!(files, joinpath(root, f))
                else
                    !occursin("complete_repaired", f) && push!(files, joinpath(root, f))
                end
            end
        end
    end

    if isempty(files) && prefer_repaired
        return find_all_sigmas_csv(folder; prefer_repaired = false)
    end

    isempty(files) && error("Geen all_sigmas CSV gevonden in: $folder")
    return first(sort(files))
end

function valid_se_results(df)
    valid = filter(df) do r
        coalesce(r.termination_status == "LOCALLY_SOLVED", false) &&
        coalesce(r.primal_status == "FEASIBLE_POINT", false) &&
        !ismissing(r.mape_u) && isfinite(r.mape_u)
    end
    println("Geldige SE-resultaten: $(nrow(valid))/$(nrow(df))")
    isempty(valid) && error("Geen geldige SE-resultaten beschikbaar")
    return valid
end

function read_se_with_tap_from_casestudy1()
    folder = joinpath(base_dir, "Casestudy1", "Testcase1")
    csv_path = find_all_sigmas_csv(folder; prefer_repaired = true)

    println("SE with tap est uit: ", csv_path)

    df = valid_se_results(CSV.read(csv_path, DataFrame))

    return DataFrame(
        sigma = Float64.(df.sigma),
        mape_u = Float64.(df.mape_u),
        method = fill("SE with tap est", nrow(df))
    )
end

function read_se_without_tap_from_casestudy3()
    folder = joinpath(base_dir, "Casestudy3")
    csv_path = find_all_sigmas_csv(folder; prefer_repaired = false)

    println("SE without tap est uit: ", csv_path)

    df = CSV.read(csv_path, DataFrame)

    df = filter(
        r -> r.case_variant == "SE_without_tap_est",
        df
    )

    df = valid_se_results(df)

    return DataFrame(
        sigma = Float64.(df.sigma),
        mape_u = Float64.(df.mape_u),
        method = fill("SE without tap est", nrow(df))
    )
end

function make_plot_df()
    df_se_with = read_se_with_tap_from_casestudy1()
    df_other = read_se_without_tap_from_casestudy3()

    df = vcat(df_se_with, df_other; cols = :union)
    df = filter(r -> any(isapprox(r.sigma, sigma; atol = 1e-8) for sigma in SIGMAS_FIG), df)
    df.sigma_label = sigma_label.(df.sigma)

    return df
end

function plot_style!()
    default(
        fontfamily = "Computer Modern",
        linewidth = 1.2,
        grid = true,
        gridalpha = 0.18,
        framestyle = :box,
        foreground_color_axis = :black,
        foreground_color_border = :black,
        foreground_color_grid = :gray70,
        tickfontsize = 17,
        guidefontsize = 22,
        legendfontsize = 13,
        titlefontsize = 18,
        size = (950, 620)
    )
end

function save_mape_plot()
    plot_style!()

    methods = [
        "SE with tap est",
        "SE without tap est"
    ]

    df = make_plot_df()

    df = sort(
        df,
        [:sigma, :method],
        by = x -> x isa String && x in methods ? findfirst(==(x), methods) : x
    )


    method_colors = Dict(
        "SE with tap est" => "#1F77B4",
        "SE without tap est" => "#9467BD"
    )

    group_colors = [method_colors[method] for method in sort(unique(df.method))]

    plt = groupedboxplot(
        df.sigma_label,
        df.mape_u;
        group = df.method,
        yscale = :identity,
        ylims = (0, max(2.0, ceil(maximum(df.mape_u) * 1.05; digits = 1))),
        yticks = 0:0.25:max(2.0, ceil(maximum(df.mape_u) * 1.05; digits = 1)),
        xlabel = "Measurement-noise standard deviation σ [p.u.]",
        ylabel = "MAPE of |U| [%]",
        title = "",
        legend = :topleft,
        outliers = true,
        markerstrokecolor = :black,
        markerstrokewidth = 0.7,
        markercolor = :gray40,
        markersize = 3,
        bar_width = 0.58,
        linewidth = 1.6,
        fillalpha = 0.78,
        palette = group_colors,
        size = (1050, 650)
    )

    plot!(
        plt;
        framestyle = :box,
        tick_direction = :out,
        xgrid = false,
        ygrid = true,
        gridcolor = :gray,
        gridalpha = 0.30,
        gridlinewidth = 0.7,
        gridstyle = :dash,
        foreground_color_axis = :black,
        foreground_color_border = :black,
        left_margin = 12mm,
        bottom_margin = 12mm,
        top_margin = 5mm,
        right_margin = 6mm,
        tickfontsize = 15,
        guidefontsize = 19,
        legendfontsize = 12
    )

    path = joinpath(out_dir, "casestudy3_mape.png")
    savefig(plt, path)
    println("Opgeslagen: ", path)

    return plt
end

fig = save_mape_plot()

println("\nKlaar. Output staat in:")
println(out_dir)
println(" - casestudy3_mape.png")
