const _N_IDX = 4


function setup_se!(math::Dict, meas_path::String; actual_meas=true, criterion="rwlav", rescaler=10)
    math["se_settings"] = Dict{String,Any}("criterion" => criterion, "rescaler" => rescaler)
    _PMDSE.add_measurements!(math, meas_path, actual_meas=actual_meas)
end

function append_lv_bus_vm!(
    csv_path::String,
    data::Dict,
    pf::Dict;
    tr_ids::Vector{String},
    σ_bus::Float64 = 0.00334,
    drop_neutral::Bool = true
)
    df = _CSV.read(csv_path, _DFS.DataFrame)

    vecstr(v) = "[" * join(string.(v), ", ") * "]"

    next_id_int = isempty(df) ? 1 : (maximum(Int.(df.meas_id)) + 1)
    meas_id_T = eltype(df.meas_id)
    meas_id_val(i::Int) = meas_id_T <: Integer ? i : string(i)

    cmp_id_T = eltype(df.cmp_id)
    function cmp_id_val(bus_id_str::AbstractString)
        if cmp_id_T <: Integer
            x = tryparse(Int, bus_id_str)
            x === nothing && error("cmp_id column is Int, but bus id '$bus_id_str' is not parseable to Int")
            return x
        else
            return string(bus_id_str)
        end
    end

    function lv_bus_id(tr::Dict)::String
        fv = Float64(tr["f_vbase"])
        tv = Float64(tr["t_vbase"])
        return fv <= tv ? string(tr["f_bus"]) : string(tr["t_bus"])
    end

    function has_vmn_row(df, bus_id)
        any(r -> r.cmp_type == "bus" &&
                 r.cmp_id == bus_id &&
                 r.meas_var == "vmn", eachrow(df))
    end

    for tr_id in tr_ids
        tr = data["transformer"][tr_id]
        b_str = lv_bus_id(tr)

        terminals = data["bus"][b_str]["terminals"]
        phases = drop_neutral ? filter(t -> t != 4 && t != 5, terminals) : terminals
        isempty(phases) && continue

        vr = pf["solution"]["bus"][b_str]["vr"]
        vi = pf["solution"]["bus"][b_str]["vi"]

        V = vr .+ vi .* im

     
        neutral_idx = findfirst(isequal(_N_IDX), terminals)
        Vn = neutral_idx === nothing ? (0.0 + 0.0im) : V[neutral_idx]

        phase_idxs = [findfirst(isequal(t), terminals) for t in phases]
        vmn_vals = [abs(V[idx] - Vn) for idx in phase_idxs]

        sigs = _PMDSE.get_sigma(σ_bus, "vmn", phases)

        cmp_id = cmp_id_val(b_str)

   
        has_vmn_row(df, cmp_id) && continue

        row = Any[
            meas_id_val(next_id_int),
            "bus",
            cmp_id,
            "G",
            "vmn",
            string(phases),
            "Normal",
            vecstr(vmn_vals),
            vecstr(sigs),
            missing, missing, missing
        ]

        push!(df, row; promote=true)
        next_id_int += 1
    end

    _CSV.write(csv_path, df)
    return csv_path
end


function append_gen_bus_vm!(
    csv_path::String,
    data::Dict,
    pf::Dict;
    gen_ids::Vector{String},
    σ_bus::Float64 = 0.00334,
    drop_neutral::Bool = true   
)

    df = _CSV.read(csv_path, _DFS.DataFrame)

    vecstr(v) = "[" * join(string.(v), ", ") * "]"

    next_id_int = isempty(df) ? 1 : (maximum(Int.(df.meas_id)) + 1)
    meas_id_T = eltype(df.meas_id)
    meas_id_val(i::Int) = meas_id_T <: Integer ? i : string(i)

    
    cmp_id_T = eltype(df.cmp_id)
    function cmp_id_val(bus_id_str::AbstractString)
        if cmp_id_T <: Integer
            x = tryparse(Int, bus_id_str)
            x === nothing && error("cmp_id column is Int, but bus id '$bus_id_str' is not parseable to Int")
            return x
        else
            return string(bus_id_str)
        end
    end


    function expand_to_terminals(vals::AbstractVector, terminals::AbstractVector{<:Integer})
        nT = length(terminals)
        nV = length(vals)
        if nV == nT
            return Float64.(vals)
        elseif nV < nT
            return vcat(Float64.(vals), zeros(nT - nV))
        else
            return Float64.(vals[1:nT])
        end
    end

    
    function has_vmn_row(df, bus_id)
        any(r -> r.cmp_type == "bus" &&
                 r.cmp_id == bus_id &&
                 r.meas_var == "vmn", eachrow(df))
    end

    for gen_id in gen_ids
        gen = data["gen"][gen_id]

        b_str = string(gen["gen_bus"])

        terminals = data["bus"][b_str]["terminals"]
        phases = drop_neutral ? filter(t -> t != 4 && t != 5, terminals) : terminals
        isempty(phases) && continue

        vr = pf["solution"]["bus"][b_str]["vr"]
        vi = pf["solution"]["bus"][b_str]["vi"]

        V = vr .+ vi .* im

        neutral_idx = findfirst(isequal(_N_IDX), terminals)
        Vn = neutral_idx === nothing ? (0.0 + 0.0im) : V[neutral_idx]

        phase_idxs = [findfirst(isequal(t), terminals) for t in phases]
        vmn_vals = [abs(V[idx] - Vn) for idx in phase_idxs]  

        sigs = _PMDSE.get_sigma(σ_bus, "vmn", phases)

        cmp_id = cmp_id_val(b_str)

        has_vmn_row(df, cmp_id) && continue

        row = Any[
            meas_id_val(next_id_int),
            "bus",
            cmp_id,
            "G",
            "vmn",              
            string(phases),     
            "Normal",
            vecstr(vmn_vals),   
            vecstr(sigs),       
            missing, missing, missing
        ]

        push!(df, row; promote=true)
        next_id_int += 1
    end

    _CSV.write(csv_path, df)
    return csv_path
end