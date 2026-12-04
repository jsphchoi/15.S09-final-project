"""
    parse_mc_power_data(file, T = Float64)
    parse_mc_power_data(data::Dict, T = Float64)

Parse a PMD-readable file, or a PMD data model, into type-stable multiphase OPF data.
"""
parse_mc_power_data(file::AbstractString, ::Type{T} = Float64) where {T} =
    parse_mc_power_data(PMD.parse_file(file), T)

function parse_mc_power_data(data::Dict{String,<:Any}, ::Type{T} = Float64) where {T}
    math = PMD.ismath(data) ? data : PMD.transform_data_model(data)
    # nws: PMD math network of each period. Nt: number of periods, tidx: period index
    nws = _get_nws(math)
    Nt = length(nws)
    foreach(_check_supported, nws)
    _check_same_network(nws)

    buses = _get_active(nws[1], "bus")
    branches = _get_active(nws[1], "branch")
    gens = _get_active(nws[1], "gen")
    shunts = _get_active(nws[1], "shunt")
    storages = _get_active(nws[1], "storage")
    # loads[tidx]: loads of period tidx
    loads = [_get_active(nw, "load") for nw in nws]
    # time_elapsed[tidx]: length of period tidx in hours
    time_elapsed = T[get(nw, "time_elapsed", 1.0) for nw in nws]

    bus_terminal, bus_terminal_pq, bus_terminal_idx, vmin, vmax, vm_start, va_start =
        _get_bus_terminals(buses, loads, shunts, T)
    arc_conductor, arc_conductor_pq, ampacity_arc_conductor, thermal_arc_conductor, smax =
        _get_arc_conductors(branches, bus_terminal_idx, vmax, T)
    arc_pair_pq = _get_arc_pairs(branches, bus_terminal_idx, T)
    branch_conductor, angmin, angmax = _get_branch_conductors(branches, bus_terminal_idx, T)
    gen_conductor, gen_conductor_pq, gen_pair, sgmin, sgmax = _get_gen_conductors(gens, bus_terminal_idx, T)
    ref_terminal = _get_ref_terminals(buses, bus_terminal_idx, T)

    # sets and bounds below get the period as last dimension, and each set entry gets the field tidx
    sets = (; branch_conductor, gen_conductor, gen_pair, ref_terminal, arc_conductor_pq, arc_pair_pq, gen_conductor_pq,
        ampacity_arc_conductor, thermal_arc_conductor)
    bounds = (; vmin, vmax, vm_start, va_start, smax, sgmin, sgmax, angmin, angmax)
    return (;
        bus_terminal, arc_conductor, bus_terminal_pq,
        map(set -> _get_period_set(set, Nt), sets)...,
        map(bound -> _get_period_array(bound, Nt), bounds)...,
        ampacity_arc_conductor_ninf = fill(T(-Inf), length(ampacity_arc_conductor), Nt),
        thermal_arc_conductor_ninf = fill(T(-Inf), length(thermal_arc_conductor), Nt),
        _get_storages(storages, bus_terminal_idx, time_elapsed, T)...,
    )
end

_get_nws(math) = get(math, "multinetwork", false) ?
    [math["nw"][n] for n in sort!(collect(keys(math["nw"])); by = n -> parse(Int, n))] : [math]

_get_period_set(set, Nt) = [(; e..., tidx) for e in set, tidx in 1:Nt]
_get_period_array(v, Nt) = repeat(v; outer = (ntuple(_ -> 1, ndims(v))..., Nt))

_get_fixed_loads(nw) = Dict(id => filter(kv -> kv.first != "pd" && kv.first != "qd", load)
    for (id, load) in get(nw, "load", Dict{String,Any}()))

# Check that only load pd and qd differ between periods
function _check_same_network(nws)
    for (tidx, nw) in enumerate(nws)
        for comp in ("bus", "branch", "gen", "shunt", "storage")
            isequal(get(nw, comp, nothing), get(nws[1], comp, nothing)) ||
                error("$(comp) data of period $(tidx) differs from period 1, only load pd and qd may differ")
        end
        isequal(_get_fixed_loads(nw), _get_fixed_loads(nws[1])) ||
            error("load data of period $(tidx) differs from period 1, only load pd and qd may differ")
    end
    return nothing
end

function _check_supported(math)
    for comp in ("transformer", "switch")
        isempty(_get_active(math, comp)) || error("$(comp) components are not supported")
    end
    for storage in _get_active(math, "storage")
        storage["configuration"] == PMD.WYE || error("only wye storage units are supported (storage $(storage["name"]))")
    end
    for bus in _get_active(math, "bus")
        any(bus["grounded"]) && error("grounded terminals are not supported (bus $(bus["name"]))")
        get(bus, "voltage_source_type", "3va fix") in ("3va fix", "3vm 3va fix") ||
            error("voltage_source_type $(bus["voltage_source_type"]) is not supported (bus $(bus["name"]))")
    end
    for load in _get_active(math, "load")
        load["configuration"] == PMD.WYE || error("only wye loads are supported (load $(load["name"]))")
        load["model"] in (PMD.POWER, PMD.IMPEDANCE) ||
            error("only constant power and constant impedance loads are supported (load $(load["name"]))")
    end
    for gen in _get_active(math, "gen")
        gen["configuration"] == PMD.WYE || error("only wye generators are supported (gen $(gen["name"]))")
        length(gen["cost"]) <= 3 || error("only constant, linear or quadratic generator cost is supported (gen $(gen["name"]))")
    end
    for shunt in _get_active(math, "shunt")
        G, B = shunt["gs"], shunt["bs"]
        all(iszero(G[i, j]) && iszero(B[i, j]) for i in axes(G, 1), j in axes(G, 2) if i != j) ||
            error("off-diagonal shunt admittance is not supported (shunt $(shunt["name"]))")
    end
    for branch in _get_active(math, "branch")
        all(all(iszero, branch[k]) for k in ("br_r", "br_x", "g_fr", "g_to", "b_fr", "b_to")) &&
            error("zero-impedance branches are not supported (branch $(branch["name"]))")
    end
    return nothing
end

function _get_active(math, comp)
    entries = collect(values(get(math, comp, Dict{String,Any}())))
    filter!(d -> _is_active(comp, d), entries)
    return sort!(entries; by = d -> d["index"])
end

_is_active(comp, d) = comp == "bus" ? d["bus_type"] != 4 :
    Int(get(d, comp == "branch" ? "br_status" : comp == "gen" ? "gen_status" : "status", 1)) != 0

_get_default_va(::Type{T}, terminal) where {T} = terminal <= 3 ? T(deg2rad((0, -120, 120)[terminal])) : zero(T)

function _get_bus_terminals(buses, loads, shunts, ::Type{T}) where {T}
    bus_terminal_idx = Dict{Tuple{Int,Int},Int}()
    bus, terminal = Int[], Int[]
    vmin, vmax, vm_start, va_start = T[], T[], T[], T[]
    for b in buses, (idx, t) in enumerate(b["terminals"])
        push!(bus, b["index"])
        push!(terminal, t)
        bus_terminal_idx[(b["index"], t)] = length(bus)
        # fix_vm: reference bus with vm fixed to its data value through vmin = vmax
        fix_vm = b["bus_type"] == 3 && get(b, "voltage_source_type", "") == "3vm 3va fix"
        push!(vmin, fix_vm ? b["vm"][idx] : b["vmin"][idx])
        push!(vmax, fix_vm ? b["vm"][idx] : b["vmax"][idx])
        push!(vm_start, haskey(b, "vm_start") ? b["vm_start"][idx] : haskey(b, "vm") ? b["vm"][idx] :
            t <= 3 ? max(min(one(T), vmax[end]), vmin[end]) : zero(T))
        push!(va_start, haskey(b, "va_start") ? b["va_start"][idx] : haskey(b, "va") ? b["va"][idx] :
            _get_default_va(T, t))
    end

    nbus_terminal, Nt = length(bus), length(loads)
    # pq: 1 = active, 2 = reactive. *_pq: set crossed with pq and periods, size n x 2 x Nt
    # sd[:, :, tidx] = [pd qd] of the constant power loads of period tidx
    # ys[:, :, tidx] = [gs -bs] + [pd qd] / vnom^2 of the constant impedance loads of period tidx
    sd, ys = zeros(T, nbus_terminal, 2, Nt), zeros(T, nbus_terminal, 2, Nt)
    gs, bs = zeros(T, nbus_terminal), zeros(T, nbus_terminal)
    for (tidx, loads_t) in enumerate(loads), l in loads_t, (idx, c) in enumerate(l["connections"])
        k = bus_terminal_idx[(l["load_bus"], c)]
        if l["model"] == PMD.POWER
            sd[k, 1, tidx] += l["pd"][idx]
            sd[k, 2, tidx] += l["qd"][idx]
        else
            ys[k, 1, tidx] += l["pd"][idx] / l["vnom_kv"]^2
            ys[k, 2, tidx] += l["qd"][idx] / l["vnom_kv"]^2
        end
    end
    for s in shunts, (idx, c) in enumerate(s["connections"])
        k = bus_terminal_idx[(s["shunt_bus"], c)]
        gs[k] += s["gs"][idx, idx]
        bs[k] += s["bs"][idx, idx]
    end

    bus_terminal = [(; i, bus = bus[i], terminal = terminal[i]) for i in 1:nbus_terminal]
    ys .+= hcat(gs, -bs)
    bus_terminal_pq = [(; bus_terminal = i, pq, tidx, sd = sd[i, pq, tidx], ys = ys[i, pq, tidx])
        for i in 1:nbus_terminal, pq in 1:2, tidx in 1:Nt]
    return bus_terminal, bus_terminal_pq, bus_terminal_idx, vmin, vmax, vm_start, va_start
end

_get_arc_sides(br) = (
    (br["f_bus"], br["f_connections"], br["t_bus"], br["t_connections"], br["g_fr"], br["b_fr"]),
    (br["t_bus"], br["t_connections"], br["f_bus"], br["f_connections"], br["g_to"], br["b_to"]),
)

# Rating of a branch conductor, NaN read as no limit
_get_rating(br, key, idx) = isnan(br[key][idx]) ? Inf : br[key][idx]

_get_branch_power_max(br, idx, vmax) =
    haskey(br, "rate_a") ? _get_rating(br, "rate_a", idx) :
    haskey(br, "c_rating_a") ? _get_rating(br, "c_rating_a", idx) * vmax : Inf

function _get_arc_conductors(branches, bus_terminal_idx, vmax, ::Type{T}) where {T}
    branch, bus_terminal, smax = Int[], Int[], T[]
    ampacity_arc, ampacity_bus_terminal, c_rating = Int[], Int[], T[]
    thermal_arc, rate_a = Int[], T[]
    for br in branches, (bus, conns, _, _, _, _) in _get_arc_sides(br), (idx, c) in enumerate(conns)
        bt = bus_terminal_idx[(bus, c)]
        push!(branch, br["index"])
        push!(bus_terminal, bt)
        push!(smax, _get_branch_power_max(br, idx, vmax[bt]))
        a = length(branch)
        if haskey(br, "c_rating_a") && _get_rating(br, "c_rating_a", idx) < Inf
            push!(ampacity_arc, a)
            push!(ampacity_bus_terminal, bt)
            push!(c_rating, br["c_rating_a"][idx])
        end
        if haskey(br, "rate_a") && _get_rating(br, "rate_a", idx) < Inf
            push!(thermal_arc, a)
            push!(rate_a, br["rate_a"][idx])
        end
    end

    arc_conductor = [(; i, branch = branch[i], bus_terminal = bus_terminal[i]) for i in eachindex(branch)]
    arc_conductor_pq = [(; arc_conductor = i, pq, bus_terminal = bus_terminal[i]) for i in eachindex(branch), pq in 1:2]
    ampacity_arc_conductor = [(; arc_conductor = ampacity_arc[k], bus_terminal = ampacity_bus_terminal[k], c_rating = c_rating[k])
        for k in eachindex(ampacity_arc)]
    thermal_arc_conductor = [(; arc_conductor = thermal_arc[k], rate_a = rate_a[k]) for k in eachindex(thermal_arc)]
    # smax = [smax smax], bound on [p q]
    return arc_conductor, arc_conductor_pq, ampacity_arc_conductor, thermal_arc_conductor, hcat(smax, smax)
end

function _get_arc_pairs(branches, bus_terminal_idx, ::Type{T}) where {T}
    arc, f_terminal_c, f_terminal_d, t_terminal_d = Int[], Int[], Int[], Int[]
    g, b, g_sh, b_sh = T[], T[], T[], T[]
    a = 0
    for br in branches
        G, B = PMD.calc_branch_y(br)
        for (bus, conns, other_bus, other_conns, G_sh, B_sh) in _get_arc_sides(br), idx in eachindex(conns)
            a += 1
            for (jdx, (cj, other_cj)) in enumerate(zip(conns, other_conns))
                push!(arc, a)
                push!(f_terminal_c, bus_terminal_idx[(bus, conns[idx])])
                push!(f_terminal_d, bus_terminal_idx[(bus, cj)])
                push!(t_terminal_d, bus_terminal_idx[(other_bus, other_cj)])
                push!(g, G[idx, jdx])
                push!(b, B[idx, jdx])
                push!(g_sh, G_sh[idx, jdx])
                push!(b_sh, B_sh[idx, jdx])
            end
        end
    end

    # cos_fd, sin_fd: coefficients of vm_fc * vm_fd * cos(va_fc - va_fd), sin(va_fc - va_fd)
    # cos_td, sin_td: coefficients of vm_fc * vm_td * cos(va_fc - va_td), sin(va_fc - va_td)
    cos_fd, sin_fd = hcat(g + g_sh, -(b + b_sh)), hcat(b + b_sh, g + g_sh)
    cos_td, sin_td = hcat(g, -b), hcat(b, g)
    return [(; arc_conductor = arc[k], pq, f_terminal_c = f_terminal_c[k], f_terminal_d = f_terminal_d[k],
        t_terminal_d = t_terminal_d[k], cos_fd = cos_fd[k, pq], sin_fd = sin_fd[k, pq],
        cos_td = cos_td[k, pq], sin_td = sin_td[k, pq]) for k in eachindex(arc), pq in 1:2]
end

function _get_branch_conductors(branches, bus_terminal_idx, ::Type{T}) where {T}
    branch, f_terminal, t_terminal = Int[], Int[], Int[]
    angmin, angmax = T[], T[]
    for br in branches, (idx, (fc, tc)) in enumerate(zip(br["f_connections"], br["t_connections"]))
        push!(branch, br["index"])
        push!(f_terminal, bus_terminal_idx[(br["f_bus"], fc)])
        push!(t_terminal, bus_terminal_idx[(br["t_bus"], tc)])
        push!(angmin, br["angmin"][idx])
        push!(angmax, br["angmax"][idx])
    end

    branch_conductor = [(; i, branch = branch[i], f_terminal = f_terminal[i], t_terminal = t_terminal[i])
        for i in eachindex(branch)]
    return branch_conductor, angmin, angmax
end

# Generator cost (c2, c1, c0) of c2 * pg^2 + c1 * pg + c0, with pg summed over the generator conductors
_get_gen_cost(::Type{T}, cost) where {T} = (ntuple(_ -> zero(T), 3 - length(cost))..., T.(cost)...)

function _get_gen_conductors(gens, bus_terminal_idx, ::Type{T}) where {T}
    gen, bus_terminal = Int[], Int[]
    c1, c0, nconductor = T[], T[], Int[]
    pmin, pmax, qmin, qmax = T[], T[], T[], T[]
    # gen_pair: pairs (c, d) of conductors of one generator with c2 != 0, one entry per term c2 * pg_c * pg_d
    pair_c, pair_d, pair_c2 = Int[], Int[], T[]
    for g in gens
        conns = g["connections"]
        gen_c2, gen_c1, gen_c0 = _get_gen_cost(T, g["cost"])
        if !iszero(gen_c2)
            for c in length(gen) .+ eachindex(conns), d in length(gen) .+ eachindex(conns)
                push!(pair_c, c)
                push!(pair_d, d)
                push!(pair_c2, gen_c2)
            end
        end
        for (idx, c) in enumerate(conns)
            push!(gen, g["index"])
            push!(bus_terminal, bus_terminal_idx[(g["gen_bus"], c)])
            push!(c1, gen_c1)
            push!(c0, gen_c0)
            push!(nconductor, length(conns))
            push!(pmin, g["pmin"][idx])
            push!(pmax, g["pmax"][idx])
            push!(qmin, g["qmin"][idx])
            push!(qmax, g["qmax"][idx])
        end
    end

    gen_conductor = [(; i, gen = gen[i], bus_terminal = bus_terminal[i], c1 = c1[i], c0 = c0[i],
        nconductor = nconductor[i]) for i in eachindex(gen)]
    gen_conductor_pq = [(; gen_conductor = i, pq, bus_terminal = bus_terminal[i]) for i in eachindex(gen), pq in 1:2]
    gen_pair = [(; gen_conductor_c = pair_c[k], gen_conductor_d = pair_d[k], c2 = pair_c2[k]) for k in eachindex(pair_c)]
    # sgmin = [pmin qmin], sgmax = [pmax qmax]
    return gen_conductor, gen_conductor_pq, gen_pair, hcat(pmin, qmin), hcat(pmax, qmax)
end

function _get_ref_terminals(buses, bus_terminal_idx, ::Type{T}) where {T}
    bus_terminal, va_ref = Int[], T[]
    for b in buses
        (b["bus_type"] == 3 && haskey(b, "va")) || continue
        for (idx, t) in enumerate(b["terminals"])
            push!(bus_terminal, bus_terminal_idx[(b["index"], t)])
            push!(va_ref, b["va"][idx])
        end
    end
    return [(; bus_terminal = bus_terminal[k], va_ref = va_ref[k]) for k in eachindex(bus_terminal)]
end

function _get_storages(storages, bus_terminal_idx, time_elapsed, ::Type{T}) where {T}
    Nt = length(time_elapsed)
    energy, charge_efficiency, discharge_efficiency, thermal_rating = T[], T[], T[], T[]
    semax, scmax, sdmax, qscmin, qscmax = T[], T[], T[], T[], T[]
    p_loss, q_loss, r, x = T[], T[], T[], T[]
    # unit[i]: storage unit of storage conductor i
    unit, bus_terminal = Int[], Int[]
    for (k, s) in enumerate(storages)
        conns = s["connections"]
        rating = T(get(s, "thermal_rating", Inf))
        push!(energy, s["energy"])
        push!(charge_efficiency, s["charge_efficiency"])
        push!(discharge_efficiency, s["discharge_efficiency"])
        push!(thermal_rating, rating)
        push!(semax, s["energy_rating"])
        push!(scmax, s["charge_rating"])
        push!(sdmax, s["discharge_rating"])
        push!(qscmin, max(-length(conns) * rating, get(s, "qmin", -Inf)))
        push!(qscmax, min(length(conns) * rating, get(s, "qmax", Inf)))
        push!(p_loss, s["p_loss"])
        push!(q_loss, s["q_loss"])
        push!(r, s["r"])
        push!(x, s["x"])
        for c in conns
            push!(unit, k)
            push!(bus_terminal, bus_terminal_idx[(s["storage_bus"], c)])
        end
    end
    Nstorage, Nstorage_conductor = length(energy), length(unit)

    # storage: storage units. energy: initial energy at tidx = 1, zero after
    storage = [(; i = k, tidx, energy = tidx == 1 ? energy[k] : zero(T), time_elapsed = time_elapsed[tidx],
        charge_efficiency = charge_efficiency[k], discharge_efficiency = discharge_efficiency[k])
        for k in 1:Nstorage, tidx in 1:Nt]
    # loss = [p_loss q_loss], rx = [r x]
    loss, rx = hcat(p_loss, q_loss), hcat(r, x)
    storage_pq = [(; storage = k, pq, tidx, loss = loss[k, pq]) for k in 1:Nstorage, pq in 1:2, tidx in 1:Nt]
    # storage_conductor: conductors of the storage units
    storage_conductor = [(; i, tidx, storage = unit[i], bus_terminal = bus_terminal[i])
        for i in 1:Nstorage_conductor, tidx in 1:Nt]
    storage_conductor_pq = [(; storage_conductor = i, pq, tidx, storage = unit[i], bus_terminal = bus_terminal[i],
        rx = rx[unit[i], pq]) for i in 1:Nstorage_conductor, pq in 1:2, tidx in 1:Nt]

    # thermal_storage: storage units with thermal_rating < Inf. thermal_storage_conductor: their conductors
    thermal_unit = findall(<(Inf), thermal_rating)
    thermal_conductor = findall(in(thermal_unit), unit)
    # thermal_row[k]: position of storage unit k in thermal_storage
    thermal_row = zeros(Int, Nstorage)
    thermal_row[thermal_unit] = eachindex(thermal_unit)
    thermal_storage = [(; i, tidx, thermal_rating = thermal_rating[thermal_unit[i]])
        for i in eachindex(thermal_unit), tidx in 1:Nt]
    thermal_storage_conductor = [(; thermal_storage = thermal_row[unit[i]], storage_conductor = i, tidx)
        for i in thermal_conductor, tidx in 1:Nt]

    # ssmax: bound on [ps qs]. se_start, sc_start: starting point of se, sc
    ssmax = [thermal_rating[unit[i]] for i in 1:Nstorage_conductor, pq in 1:2]
    bounds = (; ssmax, qscmin, qscmax, semax, scmax, sdmax, se_start = energy, sc_start = min.(one(T), scmax))
    return (;
        storage, storage_pq, storage_conductor, storage_conductor_pq, thermal_storage, thermal_storage_conductor,
        map(bound -> _get_period_array(bound, Nt), bounds)...,
        thermal_storage_ninf = fill(T(-Inf), length(thermal_unit), Nt),
    )
end
