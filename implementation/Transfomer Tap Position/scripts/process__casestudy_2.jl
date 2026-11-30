using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using CSV
using DataFrames
using Statistics
using Printf
using PrettyTables
base_dir = dirname(@__DIR__)
case_dir = joinpath(base_dir, "Casestudy2")
out_dir = joinpath(base_dir, "ProcessedResults")

mkpath(out_dir)
SIGMAS_TABLE = [
    0.00334,
    0.00667,
    0.01000,
    0.01334,
    0.01667
]
METHOD_FILES = [
    ("Continuous SVA", "Continuous_SVA"),
    ("Brute-force search", "Brute_Force"),
    ("Greedy search", "Greedy"),
    ("Juniper MINLP", "Juniper_MINLP"),
    ("Juniper MINLP with warm start", "Juniper_MINLP_Warm_Start")
]
function find_method_csvs(method_folder::String)
    folder = joinpath(case_dir, method_folder)

    isdir(folder) || return String[]

    files = String[]

    for (root, _, filenames) in walkdir(folder)
        for filename in filenames
            is_result_file = occursin(
                r"^results_Casestudy2_.*_runs\d+to\d+_all_sigmas\.csv$", filename
            )

            if is_result_file
                push!(files, joinpath(root, filename))
            end
        end
    end

    sort!(files)

    return files
end
function accuracy_string(vals)
    x = Float64.(collect(skipmissing(vals)))
    x = filter(value -> !isnan(value), x)

    isempty(x) && return "--"

    mu = mean(x)
    sigma = length(x) > 1 ? std(x) : 0.0

    return @sprintf("%.1f ± %.1f", mu, sigma)
end
function mean_string(vals; digits::Int = 2)
    x = Float64.(collect(skipmissing(vals)))
    x = filter(value -> !isnan(value), x)

    isempty(x) && return "--"

    return @sprintf("%.*f", digits, mean(x))
end
sigma_col(sigma) = Symbol(@sprintf("σ = %.5f", sigma))
table = DataFrame(Method = String[])

for sigma in SIGMAS_TABLE
    table[!, sigma_col(sigma)] = String[]
end

table[!, Symbol("Mean solve time [s]")] = String[]
table[!, Symbol("Mean SE solves")] = String[]
for (method_name, method_folder) in METHOD_FILES
    csv_paths = find_method_csvs(method_folder)

    println("\nGebruik files voor $method_name:")

    for csv_path in csv_paths
        println("  - ", csv_path)
    end
    dataframes = [
        CSV.read(csv_path, DataFrame)
        for csv_path in csv_paths
    ]

    df = isempty(dataframes) ?
        DataFrame(method = String[], run = Int[], sigma = Float64[],
                  accuracy_pct = Float64[], solve_time = Float64[], n_se_solves = Int[]) :
        vcat(dataframes...; cols = :union)
    filter!(row -> row.method == method_name, df)
    unique!(df, [:method, :run, :sigma])

    println("Aantal ingelezen rijen voor $method_name: ", nrow(df))

    row = Dict{Symbol, Any}(
        :Method => method_name
    )
    for sigma in SIGMAS_TABLE
        sub = filter(
            result -> isapprox(
                Float64(result.sigma),
                sigma;
                atol = 1e-8
            ),
            df
        )

        row[sigma_col(sigma)] = accuracy_string(sub.accuracy_pct)
    end
    row[Symbol("Mean solve time [s]")] =
        mean_string(df.solve_time; digits = 2)

    row[Symbol("Mean SE solves")] =
        mean_string(df.n_se_solves; digits = 1)

    push!(table, row)
end
out_file = joinpath(
    out_dir,
    "casestudy2_benchmark_accuracy_solvetime_table.csv"
)

CSV.write(out_file, table)
pretty_table(table)

println("\nOpgeslagen:")
println(out_file)
