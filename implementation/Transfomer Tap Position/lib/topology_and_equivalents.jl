const _N_IDX = 4

function find_all_branches_at_bus(math::Dict, bus::String)
    branches = []

    for (br_id, br) in math["branch"]
        if string(br["f_bus"]) == bus || string(br["t_bus"]) == bus
            push!(branches, (br_id, br))
        end
    end

    isempty(branches) && error("Geen branches gevonden aan bus $bus")

    return branches
end


function neighbor_bus_of_branch(br::Dict, ref_bus::String)
    f_bus = string(br["f_bus"])
    t_bus = string(br["t_bus"])

    if f_bus == ref_bus
        return t_bus
    elseif t_bus == ref_bus
        return f_bus
    else
        error("Bus $ref_bus is geen eindpunt van deze branch")
    end
end

function branch_flows_at_bus(pf::Dict, br_id::String, br::Dict, ref_bus::String)
    br_sol = pf["solution"]["branch"][br_id]

    if string(br["f_bus"]) == ref_bus
        connections = br["f_connections"]
        p_arr = br_sol["pf"]
        q_arr = br_sol["qf"]
    elseif string(br["t_bus"]) == ref_bus
        connections = br["t_connections"]
        p_arr = br_sol["pt"]
        q_arr = br_sol["qt"]
    else
        error("Bus $ref_bus is geen eindpunt van branch $br_id")
    end

    phase_idxs = [(idx, t) for (idx, t) in enumerate(connections) if t != _N_IDX]
    isempty(phase_idxs) && error("Geen fase-terminals gevonden op branch $br_id aan kant $ref_bus")

    terms_phase = Int[]
    P_phase     = Float64[]
    Q_phase     = Float64[]

    for (idx, term) in phase_idxs
        push!(terms_phase, term)
        push!(P_phase, p_arr[idx])
        push!(Q_phase, q_arr[idx])
    end

    return terms_phase, P_phase, Q_phase
end


function total_branch_flows_at_bus(pf::Dict, math::Dict, bus::String)
    branches = find_all_branches_at_bus(math, bus)

    P_total = zeros(3)
    Q_total = zeros(3)
    terms_ref = nothing

    for (br_id, br) in branches
        terms, P, Q = branch_flows_at_bus(pf, br_id, br, bus)

        if terms_ref === nothing
            terms_ref = terms
        end

        for i in 1:length(P)
            P_total[i] += P[i]
            Q_total[i] += Q[i]
        end
    end

    return terms_ref, P_total, Q_total
end

function clear_loads!(math::Dict)
    println("Aantal loads vóór clear = ", length(math["load"]))
    empty!(math["load"])
    println("Aantal loads na clear   = ", length(math["load"]))
    return math
end


function add_equiv_3phase_load!(
    math::Dict,
    bus_id::String,
    vbase::Float64,
    P_phase::Vector{Float64},   
    Q_phase::Vector{Float64},  
    prefix::String = "EQ_LOAD"
)

    connections = [1,2,3,4]

    pd = [P_phase[1], P_phase[2], P_phase[3], 0.0]
    qd = [Q_phase[1], Q_phase[2], Q_phase[3], 0.0]

    load_id = string(length(math["load"]) + 1)

    math["load"][load_id] = Dict(
        "index"     => parse(Int, load_id),
        "model"         => "POWER",
        "status"        => 1,
        "configuration" => _PMD.WYE,
        "connections"   => connections,
        "load_bus"  => parse(Int, bus_id),
        "pd"            => pd,
        "qd"            => qd,
        "vbase"         => vbase,
        "vnom_kv"       => 1.0,
        "dispatchable"  => 0,
        "name"          => "$(prefix)_3phase",
        "source_id"     => "$(prefix)_3phase"
    )

    println("Toegevoegd 3-fase load op bus $bus_id met P=$pd en Q=$qd")
end

function make_equivalent_load_pf_solution(pf::Dict, equiv_infos::Vector{Dict{String,Any}})
    pf_ext = deepcopy(pf)
    pf_ext["solution"]["load"] = Dict{String,Any}()

    for info in equiv_infos
        new_id = string(length(pf_ext["solution"]["load"]) + 1)

        P_phase = info["P_phase"]
        Q_phase = info["Q_phase"]

        pf_ext["solution"]["load"][new_id] = Dict(
            "pd" => [P_phase[1], P_phase[2], P_phase[3], 0.0],
            "qd" => [Q_phase[1], Q_phase[2], Q_phase[3], 0.0]
        )
    end

    return pf_ext
end


function insert_lv_measurement_branch!(
    math::Dict;
    tr_ids::Vector{String},
    branch_prefix::String = "MEAS_BR",
    bus_prefix::String = "MEAS_BUS"
)
    tr_to_meas_branch = Dict{String,String}()

    max_bus_idx = maximum(bus["index"] for bus in values(math["bus"]))
    new_bus_idx = max_bus_idx + 1

    max_br_idx = maximum(br["index"] for br in values(math["branch"]))
    new_br_idx = max_br_idx + 1

    for tr_id in tr_ids
        tr = math["transformer"][tr_id]
        _, lv_bus_str, _ = lv_side_and_bus(tr)

        branches = find_all_branches_at_bus(math, lv_bus_str)

        old_bus = math["bus"][lv_bus_str]

        bus_ref_type = typeof(first(values(math["branch"]))["f_bus"])
        new_bus_ref = bus_ref_type <: Integer ? new_bus_idx : string(new_bus_idx)

        new_bus_id = string(new_bus_idx)   

        math["bus"][new_bus_id] = deepcopy(old_bus)
        math["bus"][new_bus_id]["index"] = new_bus_idx
        math["bus"][new_bus_id]["source_id"] = "$(bus_prefix)_from_$lv_bus_str"
        math["bus"][new_bus_id]["name"] = "$(bus_prefix)_from_$lv_bus_str"

        println("Nieuwe meet-bus $new_bus_id toegevoegd voor trafo $tr_id (oude LV-bus = $lv_bus_str)")

        
        old_bus_ref = old_bus["index"]

        
        for (br_id, br) in branches
            if br["f_bus"] == old_bus_ref
                br["f_bus"] = new_bus_ref
            end
            if br["t_bus"] == old_bus_ref
                br["t_bus"] = new_bus_ref
            end
        end

        meas_branch_id = string(new_br_idx)

        tmpl_id, tmpl_br = branches[1]
        template_br = deepcopy(tmpl_br)

        template_br["index"] = new_br_idx
        template_br["f_bus"] = old_bus_ref
        template_br["t_bus"] = new_bus_ref
        template_br["source_id"] = "$(branch_prefix)_tr$(tr_id)"
        template_br["name"] = "$(branch_prefix)_tr$(tr_id)"
        template_br["br_status"] = 1

        template_br["f_connections"] = deepcopy(tmpl_br["f_connections"])
        template_br["t_connections"] = deepcopy(tmpl_br["t_connections"])

        n = length(template_br["f_connections"])

        eps_r = 1e-6
        eps_x = 1e-6

        template_br["br_r"] = Matrix(Diagonal(fill(eps_r, n)))
        template_br["br_x"] = Matrix(Diagonal(fill(eps_x, n)))
        template_br["g_fr"] = zeros(n, n)
        template_br["b_fr"] = zeros(n, n)
        template_br["g_to"] = zeros(n, n)
        template_br["b_to"] = zeros(n, n)
        template_br["status"] = 1

        math["branch"][meas_branch_id] = template_br

        println("Nieuwe meet-branch $meas_branch_id toegevoegd: $old_bus_ref -> $new_bus_ref")

        tr_to_meas_branch[tr_id] = meas_branch_id

        new_bus_idx += 1
        new_br_idx += 1
    end

    return tr_to_meas_branch
end

function append_branch_pqtot_and_lv_bus_vmn!(
    csv_path::String,
    data::Dict,
    pf::Dict;
    tr_ids::Vector{String},
    tr_to_branch::Dict{String,String},
    pf_math::Dict,
    σ_ptot::Float64 = 0.00668,
    σ_qtot::Float64 = 0.01336,
    σ_bus::Float64 = 0.00334,
    drop_neutral::Bool = true
)
    df = isfile(csv_path) ? _CSV.read(csv_path, _DFS.DataFrame) : init_measurements()

    scalarstr(x) = string(x)
    vecstr(v) = "[" * join(string.(v), ", ") * "]"

    next_id_int = isempty(df) ? 1 : (maximum(Int.(df.meas_id)) + 1)
    meas_id_T = eltype(df.meas_id)
    meas_id_val(i::Int) = meas_id_T <: Integer ? i : string(i)

    cmp_id_T = eltype(df.cmp_id)

    function cmp_id_val(id_str::AbstractString)
        if cmp_id_T <: Integer
            x = tryparse(Int, id_str)
            x === nothing && error("cmp_id column is Int, but '$id_str' is not parseable to Int")
            return x
        else
            return string(id_str)
        end
    end

    function has_row(df, cmp_type::String, cmp_id, meas_var::String)
        any(r -> r.cmp_type == cmp_type &&
                 r.cmp_id == cmp_id &&
                 r.meas_var == meas_var, eachrow(df))
    end

    for tr_id in tr_ids
        meas_branch_id = tr_to_branch[tr_id]

        tr = pf_math["transformer"][tr_id]
        _, old_lv_bus, _ = lv_side_and_bus(tr)

        meas_br = data["branch"][meas_branch_id]

        new_bus =
            string(meas_br["f_bus"]) == old_lv_bus ? string(meas_br["t_bus"]) :
            string(meas_br["t_bus"]) == old_lv_bus ? string(meas_br["f_bus"]) :
            error("Meetbranch $meas_branch_id van trafo $tr_id hangt niet aan oude LV-bus $old_lv_bus")

        moved_branch_ids = String[]
        for (br_id, br) in data["branch"]
            br_id == meas_branch_id && continue
            if string(br["f_bus"]) == new_bus || string(br["t_bus"]) == new_bus
                push!(moved_branch_ids, br_id)
            end
        end

        isempty(moved_branch_ids) && error(
            "Geen verplaatste branches gevonden aan nieuwe meetbus $new_bus voor trafo $tr_id"
        )

        Ptot = 0.0
        Qtot = 0.0
        phases_ref = nothing

        for br_id in sort(moved_branch_ids, by = x -> parse(Int, x))
            haskey(pf_math["branch"], br_id) || error("Branch $br_id bestaat niet in pf_math")

            br_pf = pf_math["branch"][br_id]
            terms_phase, P_phase, Q_phase = branch_flows_at_bus(pf, br_id, br_pf, old_lv_bus)

            phases_ref === nothing && (phases_ref = terms_phase)
            Ptot += sum(P_phase)
            Qtot += sum(Q_phase)
        end

        phases_str = string(phases_ref === nothing ? [1,2,3] : phases_ref)
        branch_cmp_id = cmp_id_val(meas_branch_id)

        if !has_row(df, "branch", branch_cmp_id, "ptot")
            push!(df, Any[
                meas_id_val(next_id_int),
                "branch",
                branch_cmp_id,
                "G",
                "ptot",
                phases_str,
                "Normal",
                scalarstr(Ptot),
                scalarstr(σ_ptot),
                missing, missing, missing
            ]; promote=true)
            next_id_int += 1
        end

        if !has_row(df, "branch", branch_cmp_id, "qtot")
            push!(df, Any[
                meas_id_val(next_id_int),
                "branch",
                branch_cmp_id,
                "G",
                "qtot",
                phases_str,
                "Normal",
                scalarstr(Qtot),
                scalarstr(σ_qtot),
                missing, missing, missing
            ]; promote=true)
            next_id_int += 1
        end

        lv_bus = old_lv_bus
        terminals = data["bus"][lv_bus]["terminals"]
        phases = drop_neutral ? filter(t -> t != 4 && t != 5, terminals) : terminals
        isempty(phases) && continue

        vr = pf["solution"]["bus"][lv_bus]["vr"]
        vi = pf["solution"]["bus"][lv_bus]["vi"]
        V = vr .+ vi .* im

        neutral_idx = findfirst(isequal(_N_IDX), terminals)
        Vn = neutral_idx === nothing ? (0.0 + 0.0im) : V[neutral_idx]

        phase_idxs = [findfirst(isequal(t), terminals) for t in phases]
        vmn_vals = [abs(V[idx] - Vn) for idx in phase_idxs]

        sigs = _PMDSE.get_sigma(σ_bus, "vmn", phases)
        bus_cmp_id = cmp_id_val(lv_bus)

        if !has_row(df, "bus", bus_cmp_id, "vmn")
            push!(df, Any[
                meas_id_val(next_id_int),
                "bus",
                bus_cmp_id,
                "G",
                "vmn",
                string(phases),
                "Normal",
                vecstr(vmn_vals),
                vecstr(sigs),
                missing, missing, missing
            ]; promote=true)
            next_id_int += 1
        end
    end

    _CSV.write(csv_path, df)
    return csv_path
end

function append_inserted_branch_pqtot!(
    csv_path::String,
    data::Dict,          
    pf::Dict;            
    tr_to_branch::Dict{String,String},
    pf_math::Dict,       
    σ_ptot::Float64 = 0.00668,
    σ_qtot::Float64 = 0.01336
)
    df = isfile(csv_path) ? _CSV.read(csv_path, _DFS.DataFrame) : init_measurements()

    scalarstr(x) = string(x)

    
    next_id_int = isempty(df) ? 1 : (maximum(Int.(df.meas_id)) + 1)
    meas_id_T = eltype(df.meas_id)
    meas_id_val(i::Int) = meas_id_T <: Integer ? i : string(i)

   
    cmp_id_T = eltype(df.cmp_id)
    function cmp_id_val(id_str::AbstractString)
        if cmp_id_T <: Integer
            x = tryparse(Int, id_str)
            x === nothing && error("cmp_id column is Int, but '$id_str' is not parseable to Int")
            return x
        else
            return string(id_str)
        end
    end

    
    function has_row(df, cmp_type::String, cmp_id, meas_var::String)
        any(r -> r.cmp_type == cmp_type &&
                 r.cmp_id == cmp_id &&
                 r.meas_var == meas_var, eachrow(df))
    end

    for (tr_id, meas_branch_id) in tr_to_branch
   
        tr = pf_math["transformer"][tr_id]
        _, old_lv_bus, _ = lv_side_and_bus(tr)

    
        meas_br = data["branch"][meas_branch_id]

        
        new_bus =
            string(meas_br["f_bus"]) == old_lv_bus ? string(meas_br["t_bus"]) :
            string(meas_br["t_bus"]) == old_lv_bus ? string(meas_br["f_bus"]) :
            error("Meetbranch $meas_branch_id van trafo $tr_id hangt niet aan oude LV-bus $old_lv_bus")

         
        moved_branch_ids = String[]
        for (br_id, br) in data["branch"]
            br_id == meas_branch_id && continue
            if string(br["f_bus"]) == new_bus || string(br["t_bus"]) == new_bus
                push!(moved_branch_ids, br_id)
            end
        end

        isempty(moved_branch_ids) && error(
            "Geen verplaatste branches gevonden aan nieuwe meetbus $new_bus voor trafo $tr_id"
        )

        Ptot = 0.0
        Qtot = 0.0
        phases_ref = nothing

        println("────────────────────────────────────────────")
        println("Trafo $tr_id")
        println("  oude LV-bus     = $old_lv_bus")
        println("  nieuwe meetbus  = $new_bus")
        println("  meetbranch      = $meas_branch_id")
        println("  verplaatste brs = $moved_branch_ids")

        for br_id in moved_branch_ids
            haskey(pf_math["branch"], br_id) || error("Branch $br_id bestaat niet in pf_math; ids moeten identiek blijven na verplaatsen.")

            br_pf = pf_math["branch"][br_id]

            
            terms_phase, P_phase, Q_phase = branch_flows_at_bus(pf, br_id, br_pf, old_lv_bus)

            phases_ref === nothing && (phases_ref = terms_phase)

            Psum = sum(P_phase)
            Qsum = sum(Q_phase)

            println("  branch $br_id")
            println("    phases = $terms_phase")
            println("    P_phase = $P_phase   -> sum = $Psum")
            println("    Q_phase = $Q_phase   -> sum = $Qsum")

            Ptot += Psum
            Qtot += Qsum
        end

        phases_str = string(phases_ref === nothing ? [1,2,3] : phases_ref)
        cmp_id = cmp_id_val(meas_branch_id)

        println("  ==> ptot = $Ptot")
        println("  ==> qtot = $Qtot")

        if !has_row(df, "branch", cmp_id, "ptot")
            push!(df, Any[
                meas_id_val(next_id_int),
                "branch",
                cmp_id,
                "G",
                "ptot",
                phases_str,
                "Normal",
                scalarstr(Ptot),
                scalarstr(σ_ptot),
                missing, missing, missing
            ]; promote=true)
            next_id_int += 1
        end

        if !has_row(df, "branch", cmp_id, "qtot")
            push!(df, Any[
                meas_id_val(next_id_int),
                "branch",
                cmp_id,
                "G",
                "qtot",
                phases_str,
                "Normal",
                scalarstr(Qtot),
                scalarstr(σ_qtot),
                missing, missing, missing
            ]; promote=true)
            next_id_int += 1
        end
    end

    _CSV.write(csv_path, df)
    return csv_path
end

function collect_equiv_load_info(math::Dict, pf::Dict; print_info::Bool = true)

    results = Vector{Dict{String,Any}}()

    for tr_id in find_even_transformers(math)
        tr = math["transformer"][tr_id]

       
        side, lv_bus, lv_vbase = lv_side_and_bus(tr)

      
        branches = find_all_branches_at_bus(math, lv_bus)

       
        terms_phase, P_phase, Q_phase = total_branch_flows_at_bus(pf, math, lv_bus)

       
        nbr_buses = String[]
        branch_ids = String[]
        for (br_id, br) in branches
            push!(branch_ids, br_id)
            push!(nbr_buses, neighbor_bus_of_branch(br, lv_bus))
        end

        if print_info
            println("────────────────────────────────────────────")
            println("Transformer $tr_id")
            println("  LV-side      = $side")
            println("  LV-bus       = $lv_bus  (vbase = $lv_vbase)")
            println("  Branches     = $branch_ids")
            println("  Neighbor bus = $nbr_buses")
            println("  Phases       = $terms_phase")
            println("  P_phase SUM  = $P_phase")
            println("  Q_phase SUM  = $Q_phase")
        end

        push!(results, Dict(
            "tr_id"       => tr_id,
            "lv_bus"      => lv_bus,
            "lv_vbase"    => lv_vbase,
            "branch_ids"  => branch_ids,
            "nbr_buses"   => nbr_buses,
            "terms"       => terms_phase,
            "P_phase"     => P_phase,
            "Q_phase"     => Q_phase
        ))
    end

    return results
end


function add_equiv_loads_from_info!(
    math::Dict,
    equiv_infos::Vector{Dict{String,Any}};
    prefix_base::String = "EQ_LOAD_tr"
)
    for info in equiv_infos
        tr_id    = info["tr_id"]
        lv_bus   = info["lv_bus"]
        vbase    = info["lv_vbase"]
        P_phase  = info["P_phase"]
        Q_phase  = info["Q_phase"]

        prefix = "$(prefix_base)$(tr_id)"

        add_equiv_3phase_load!(
            math,
            lv_bus,
            vbase,
            P_phase,
            Q_phase,
            prefix
        )
    end

    return math
end