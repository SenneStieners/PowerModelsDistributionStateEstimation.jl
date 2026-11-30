using Pkg
Pkg.activate(".")
Pkg.status()

using CSV
using DataFrames
using Printf
using Plots
using StatsPlots
using Measures
using Statistics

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

function corrected_objective(df::DataFrame; default_rescaler::Float64 = 1.0)
    obj = Float64.(df.objective)

    rescaler = if :rescaler in propertynames(df)
        Float64.(coalesce.(df.rescaler, default_rescaler))
    else
        fill(default_rescaler, nrow(df))
    end

    rescaler = replace(rescaler, NaN => default_rescaler)


    return obj .* rescaler
end

function read_se_with_tap_from_casestudy1()
    folder = joinpath(base_dir, "Casestudy1", "Testcase1")
    csv_path = find_all_sigmas_csv(folder; prefer_repaired = true)

    println("SE with tap estimation uit: ", csv_path)

    df = CSV.read(csv_path, DataFrame)

    return DataFrame(
        sigma = Float64.(df.sigma),
        objective_corrected = corrected_objective(df; default_rescaler = 100.0),
        method = fill("SE with tap estimation", nrow(df))
    )
end

function read_se_wrong_taps_from_casestudy3()
    folder = joinpath(base_dir, "Casestudy3")
    csv_path = find_all_sigmas_csv(folder; prefer_repaired = false)

    println("SE with wrong taps uit: ", csv_path)

    df = CSV.read(csv_path, DataFrame)
    df = filter(r -> r.case_variant == "SE_without_tap_est", df)

    return DataFrame(
        sigma = Float64.(df.sigma),
        objective_corrected = corrected_objective(df; default_rescaler = 1.0),
        method = fill("SE with wrong taps", nrow(df))
    )
end

function make_plot_df()
    df_se_with = read_se_with_tap_from_casestudy1()
    df_wrong = read_se_wrong_taps_from_casestudy3()

    df = vcat(df_se_with, df_wrong; cols = :union)
    df = filter(r -> any(isapprox(r.sigma, sigma; atol = 1e-8) for sigma in SIGMAS_FIG), df)
    df = filter(r -> isfinite(r.objective_corrected), df)
    df.sigma_label = sigma_label.(df.sigma)

    return df
end

function print_objective_check(df::DataFrame)
    println("\nMean corrected objective per sigma:")

    for method in unique(df.method)
        println("\n", method)
        sub_method = filter(r -> r.method == method, df)

        for sigma in sort(unique(sub_method.sigma))
            sub = filter(r -> isapprox(r.sigma, sigma; atol = 1e-8), sub_method)
            println("  sigma = ", @sprintf("%.5f", sigma), " -> ", @sprintf("%.4f", mean(sub.objective_corrected)))
        end
    end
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

function save_objective_plot()
    plot_style!()

    methods = [
        "SE with tap estimation",
        "SE with wrong taps"
    ]

    df = make_plot_df()
    print_objective_check(df)

    df = sort(
        df,
        [:sigma, :method],
        by = x -> x isa String && x in methods ? findfirst(==(x), methods) : x
    )

    method_colors = [
        RGB(0.56, 0.72, 0.86),
        RGB(0.88, 0.63, 0.55)
    ]

    plt = groupedboxplot(
        df.sigma_label,
        df.objective_corrected;
        group = df.method,
        group_order = methods,
        xlabel = "Measurement-noise standard deviation σ [p.u.]",
        ylims = (0.0, 1.05 * maximum(df.objective_corrected)),
        ylabel = "DSSE objective value [-]",
        title = "",
        legend = :topright,
        outliers = true,
        markerstrokecolor = :black,
        markercolor = :gray40,
        markersize = 3,
        bar_width = 0.58,
        linewidth = 1.2,
        fillalpha = 0.78,
        palette = method_colors,
        size = (950, 620)
    )

    plot!(
        plt;
        left_margin = 16mm,
        bottom_margin = 17mm,
        top_margin = 4mm,
        right_margin = 7mm,
        tickfontsize = 17,
        guidefontsize = 22,
        legendfontsize = 13
    )

    csv_path = joinpath(out_dir, "casestudy3_2_objective_data.csv")
    png_path = joinpath(out_dir, "casestudy3_2_objective.png")
    pdf_path = joinpath(out_dir, "casestudy3_2_objective.pdf")

    CSV.write(csv_path, df)
    savefig(plt, png_path)
    savefig(plt, pdf_path)

    println("Opgeslagen:")
    println(csv_path)
    println(png_path)
    println(pdf_path)

    return plt
end

fig = save_objective_plot()

println("\nKlaar. Output staat in:")
println(out_dir)
println(" - casestudy3_2_objective.png")
println(" - casestudy3_2_objective.pdf")
