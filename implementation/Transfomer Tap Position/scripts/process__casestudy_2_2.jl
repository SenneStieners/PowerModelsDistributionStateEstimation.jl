using Pkg
Pkg.activate(joinpath(@__DIR__, "..", ".."))

using CSV
using DataFrames
using Statistics
using Printf
using PrettyTables
base_dir = dirname(@__DIR__)
case_dir = joinpath(base_dir, "Casestudy2_2")
out_dir = joinpath(base_dir, "ProcessedResults")

mkpath(out_dir)
METHODS = [
    "Continuous SVA",
    "Brute-force search",
    "Greedy search",
    "Juniper MINLP",
    "Juniper MINLP with warm start"
]
NETWORK_SIZES = [1, 2, 3, 4, 5, 30]

function find_results_csvs()
    files = String[]

    for master_number in NETWORK_SIZES
        results_folder = joinpath(
            case_dir,
            "Master_$(master_number)",
            "results_all"
        )

        isdir(results_folder) || error(
            "Resultatenmap bestaat niet: $results_folder"
        )

        master_files = String[]

        for filename in readdir(results_folder)
            filename_lower = lowercase(filename)

            is_result_file =
                endswith(filename_lower, ".csv") &&
                occursin(
                    lowercase("results_Casestudy2_2_Master_$(master_number)_"),
                    filename_lower
                ) &&
                occursin("sigma_0p00334", filename_lower)

            if is_result_file
                push!(
                    master_files,
                    joinpath(results_folder, filename)
                )
            end
        end

        sort!(master_files)

        isempty(master_files) && error("Geen CSV-bestand gevonden voor Master_$master_number")

        append!(files, master_files)
    end

    return files
end
function clean_values(vals)
    x = Float64.(collect(skipmissing(vals)))
    return filter(value -> !isnan(value), x)
end
function mean_string(vals; digits::Int = 2)
    x = clean_values(vals)

    isempty(x) && return "--"

    return @sprintf("%.*f", digits, mean(x))
end
function accuracy_string(vals)
    x = clean_values(vals)

    isempty(x) && return "--"

    return @sprintf("%.1f", mean(x))
end
function metric_value(
    df::DataFrame,
    method::String,
    n_transformers::Int,
    metric::String
)
    sub = filter(
        row ->
            row.method == method &&
            Int(row.n_transformers) == n_transformers,
        df
    )

    isempty(sub) && return "--"

    if :exceeded_limit in propertynames(sub) && any(coalesce.(sub.exceeded_limit, false))
        return "Exceeded limit"
    end

    if metric == "Accuracy [%]"
        return accuracy_string(sub.accuracy_pct)

    elseif metric == "Solve time [s]"
        return mean_string(sub.solve_time; digits = 2)

    elseif metric == "SE runs"
        return mean_string(sub.n_se_solves; digits = 1)

    else
        error("Onbekende metric: $metric")
    end
end
function network_col(n::Int)
    return Symbol(string(n))
end
function add_metric_row!(
    table::DataFrame,
    df::DataFrame,
    method::String,
    metric::String
)
    row = Dict{Symbol, Any}(
        :Method => method,
        :Metric => metric
    )

    for n in NETWORK_SIZES
        row[network_col(n)] = metric_value(
            df,
            method,
            n,
            metric
        )
    end

    push!(table, row)
end
csv_paths = find_results_csvs()

println("\nGebruik de volgende bestanden:")

for csv_path in csv_paths
    println("  - ", csv_path)
end

println("\nAantal gevonden bestanden: ", length(csv_paths))
dataframes = [
    CSV.read(csv_path, DataFrame)
    for csv_path in csv_paths
]
df = vcat(dataframes...; cols = :union)
unique!(df, [:method, :n_transformers, :run, :sigma])

println("Totaal aantal ingelezen rijen: ", nrow(df))
table = DataFrame(
    Method = String[],
    Metric = String[]
)

for n in NETWORK_SIZES
    table[!, network_col(n)] = String[]
end
for method in METHODS
    add_metric_row!(
        table,
        df,
        method,
        "Accuracy [%]"
    )

    add_metric_row!(
        table,
        df,
        method,
        "Solve time [s]"
    )

    if method == "Greedy search"

        add_metric_row!(
            table,
            df,
            method,
            "SE runs"
        )
    end
end
out_csv = joinpath(
    out_dir,
    "casestudy2_2_scalability_table.csv"
)

CSV.write(out_csv, table)
pretty_table(table)

println("\nOpgeslagen:")
println(out_csv)
