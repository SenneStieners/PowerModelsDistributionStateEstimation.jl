 
const _N_IDX = 4

const REPO_DIR = normpath(joinpath(@__DIR__, "..", ".."))
const MASTER_DIR = joinpath(REPO_DIR, "dss_masters")

master_file(name::AbstractString) = joinpath(MASTER_DIR, name)


function ground_neutral_buses!(math::Dict) 
    for (b, bus) in math["bus"]
        if 5 in bus["terminals"]
            display("Bus $b is grounded on neutral.")
            bus["grounded"][4] = true
        end
    end

    return math
end


function set_random_transformer_taps!(math::Dict; tap_steps, tm_lb=first(tap_steps), tm_ub=last(tap_steps), seed=2)

    Random.seed!(seed)

    for (tr_id, tr) in math["transformer"]
        id_int = tryparse(Int, tr_id)
        id_int === nothing && continue

        if iseven(id_int)
            tr["tm_lb"] = [tm_lb, tm_lb, tm_lb]
            tr["tm_ub"] = [tm_ub, tm_ub, tm_ub]
            tr["tm_step"] = fill(tap_steps[2] - tap_steps[1], length(tr["tm_set"]))

            r = rand(tap_steps)
            tr["tm_set"] = [r, r, r]

            println("Transformer $tr_id: tap=$r")
        end
    end

    return nothing
end


function set_fixed_transformer_taps!(math::Dict; tap=1.0, tm_lb=0.95, tm_ub=1.05)

    for (tr_id, tr) in math["transformer"]
        id_int = tryparse(Int, tr_id)
        id_int === nothing && continue

        if iseven(id_int)
            tr["tm_lb"] = [tm_lb, tm_lb, tm_lb]
            tr["tm_ub"] = [tm_ub, tm_ub, tm_ub]

            tr["tm_set"] = [tap, tap, tap]

            println("Transformer $tr_id: tap=$tap")
        end
    end

    return nothing
end


function reset_transformer_taps!(math::Dict)

    for (tr_id, tr) in math["transformer"]
        id_int = tryparse(Int, tr_id)
        id_int === nothing && continue

        if iseven(id_int)
            tr["tm_set"] = ones(3)
            println("Transformer $tr_id")
            println("reset")
        end
    end

    return math
end


function free_transformer_taps!(math::Dict)

    for (tr_id, tr) in math["transformer"]
        id_int = tryparse(Int, tr_id)
        id_int === nothing && continue

        if iseven(id_int)
            tr["tm_fix"] = [false, false, false]
            println("Transformer $tr_id")
            println("free")
        end
    end

    return math
end


function fix_transformer_taps!(math::Dict)

    for (tr_id, tr) in math["transformer"]
        id_int = tryparse(Int, tr_id)
        id_int === nothing && continue

        if iseven(id_int)
            tr["tm_fix"] = [true, true, true]
            println("Transformer $tr_id")
            println("fixed")
        end
    end

    return math
end
function find_even_transformers(math::Dict)
    even_trs = String[]
    for tr_id in keys(math["transformer"])
        id_int = tryparse(Int, tr_id)
        if id_int !== nothing && iseven(id_int)
            push!(even_trs, tr_id)
        end
    end
    return sort(even_trs, by = x -> parse(Int, x))
end
function lv_side_and_bus(tr::Dict)
    fv = Float64(tr["f_vbase"])
    tv = Float64(tr["t_vbase"])

    if fv ≤ tv
        return :f, string(tr["f_bus"]), fv
    else
        return :t, string(tr["t_bus"]), tv
    end
end


function tr_name(tr_id::String, tr::Dict)
    sid = string(get(tr, "source_id", tr_id))
    name = occursin("transformer.", sid) ? split(sid, "transformer.")[end] : sid
    name = replace(name, r"^_virtual_" => "")
    name = replace(name, r"\.\d+$" => "")
    return name
end
tap_scalar(x) = x isa Number ? float(x) : mean(Float64.(x))
