using Pkg
Pkg.activate(".")
Pkg.status()

using CSV
using DataFrames
using Statistics
using Printf
using PrettyTables

base_dir = dirname(@__DIR__)
out_dir = joinpath(base_dir, "ProcessedResults")

isdir(out_dir) && rm(out_dir; recursive = true, force = true)
mkpath(out_dir)

SIGMAS_TABLE = [0.00334, 0.00667, 0.01000, 0.01334, 0.01667]

function find_results_csv(folder; prefer_repaired::Bool = false)
    files = String[]

    for (root, _, fs) in walkdir(folder)
        for f in fs
            is_csv = endswith(f, ".csv")
            is_all_sigmas = occursin("results_", f) && occursin("all_sigmas", f)

            if is_csv && is_all_sigmas
                if prefer_repaired
                    occursin("complete_repaired", f) && push!(files, joinpath(root, f))
                else
                    !occursin("complete_repaired", f) && push!(files, joinpath(root, f))
                end
            end
        end
    end

    if isempty(files) && prefer_repaired
        error("Geen complete repaired all_sigmas CSV gevonden in: $folder")
    elseif isempty(files)
        error("Geen gewone all_sigmas CSV gevonden in: $folder")
    end

    return first(sort(files))
end

function accuracy_string(x)
    vals = Float64.(collect(skipmissing(x)))
    vals = filter(!isnan, vals)

    isempty(vals) && return "NaN"

    μ = mean(vals)
    σ = length(vals) > 1 ? std(vals) : 0.0

    return @sprintf("%.1f%% ± %.1f pp", μ, σ)
end

sigma_col(σ) = Symbol(@sprintf("σ = %.5f", σ))

function casestudy1_table()
    testcases = [
        ("Testcase1",   "Testcase 1", true),
        ("Testcase2",   "Testcase 2", true),
        ("Testcase3_1", "Testcase 3", false),
        ("Testcase4_1", "Testcase 4", false)
    ]

    table = DataFrame(Testcase = String[])

    for σ in SIGMAS_TABLE
        table[!, sigma_col(σ)] = String[]
    end

    for (folder_name, label, use_repaired) in testcases
        csv_path = find_results_csv(
            joinpath(base_dir, "Casestudy1", folder_name);
            prefer_repaired = use_repaired
        )

        println("Gebruik file voor $label: ", csv_path)

        df = CSV.read(csv_path, DataFrame)

        row = Dict{Symbol, Any}(:Testcase => label)

        for σ in SIGMAS_TABLE
            sub = filter(r -> isapprox(Float64(r.sigma), σ; atol = 1e-8), df)
            row[sigma_col(σ)] = accuracy_string(sub.accuracy_pct)
        end

        push!(table, row)
    end

    path = joinpath(out_dir, "casestudy1_accuracy_table_mixed_repaired.csv")
    CSV.write(path, table)

    pretty_table(table)
    println("Opgeslagen: $path")

    return table
end

table_cs1 = casestudy1_table()

println("\nKlaar. Output staat in:")
println(out_dir)
println(" - casestudy1_accuracy_table_mixed_repaired.csv")
