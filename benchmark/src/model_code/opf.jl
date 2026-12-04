convert_data(data::NamedTuple, backend) = map(d -> convert_array(d, backend), data)

"""
    mc_opf_model(data; backend = nothing, T = Float64, storage_complementarity = false, kwargs...) -> (model, vars, cons)

Build the polar multiphase ACOPF `ExaModel` from [`parse_mc_power_data`](@ref) output.
- `storage_complementarity`: add the storage constraint `sc * sd = 0`
"""
function mc_opf_model(data::NamedTuple; backend = nothing, T = Float64, storage_complementarity = false, kwargs...)
    d = convert_data(data, backend)
    core = ExaCore(T; backend)
    # Nt: number of periods. tidx: period index, last index of each variable and each looped set
    Nt = size(d.bus_terminal_pq, 3)

    @add_var(core, vm, length(d.bus_terminal), Nt; start = d.vm_start, lvar = d.vmin, uvar = d.vmax)
    @add_var(core, va, length(d.bus_terminal), Nt; start = d.va_start)
    # s = [arc active power  arc reactive power] = [p q]
    @add_var(core, s, length(d.arc_conductor), 2, Nt; lvar = -d.smax, uvar = d.smax)
    # sg = [generator active power  generator reactive power] = [pg qg]
    @add_var(core, sg, size(d.gen_conductor, 1), 2, Nt; lvar = d.sgmin, uvar = d.sgmax)

    @add_obj(core, o, gen_cost(g, sg[g.i, 1, g.tidx]) for g in d.gen_conductor)
    @add_obj(core, o_quadratic,
        gen_cost_quadratic(e, sg[e.gen_conductor_c, 1, e.tidx], sg[e.gen_conductor_d, 1, e.tidx]) for e in d.gen_pair)

    @add_con(core, c_ref_angle, va[r.bus_terminal, r.tidx] - r.va_ref for r in d.ref_terminal)

    @add_con(core, c_ohms_yt, s[a.arc_conductor, a.pq, a.tidx] for a in d.arc_conductor_pq)
    @add_con!(core, c_ohms_yt[e.arc_conductor, e.pq, e.tidx] += -c_ohms_yt_term(e,
        vm[e.f_terminal_c, e.tidx], vm[e.f_terminal_d, e.tidx], vm[e.t_terminal_d, e.tidx],
        va[e.f_terminal_c, e.tidx], va[e.f_terminal_d, e.tidx], va[e.t_terminal_d, e.tidx]) for e in d.arc_pair_pq)

    @add_con(core, c_angle_difference,
        va[b.f_terminal, b.tidx] - va[b.t_terminal, b.tidx] for b in d.branch_conductor;
        lcon = d.angmin, ucon = d.angmax)

    @add_con(core, c_power_balance,
        c_power_balance_demand(i, vm[i.bus_terminal, i.tidx]) for i in d.bus_terminal_pq)
    @add_con!(core, c_power_balance[a.bus_terminal, a.pq, a.tidx] +=
        s[a.arc_conductor, a.pq, a.tidx] for a in d.arc_conductor_pq)
    @add_con!(core, c_power_balance[g.bus_terminal, g.pq, g.tidx] +=
        -sg[g.gen_conductor, g.pq, g.tidx] for g in d.gen_conductor_pq)

    @add_con(core, c_ampacity_limit,
        c_ampacity(a, s[a.arc_conductor, 1, a.tidx], s[a.arc_conductor, 2, a.tidx], vm[a.bus_terminal, a.tidx])
        for a in d.ampacity_arc_conductor; lcon = d.ampacity_arc_conductor_ninf)
    @add_con(core, c_thermal_limit,
        c_thermal(a, s[a.arc_conductor, 1, a.tidx], s[a.arc_conductor, 2, a.tidx]) for a in d.thermal_arc_conductor;
        lcon = d.thermal_arc_conductor_ninf)

    vars = (; vm, va, s, sg)
    cons = (; c_ref_angle, c_ohms_yt, c_angle_difference, c_power_balance, c_ampacity_limit, c_thermal_limit)
    if !isempty(d.storage)
        core, storage_vars, storage_cons = _add_storage(core, d, Nt, vm, c_power_balance, storage_complementarity)
        vars, cons = (; vars..., storage_vars...), (; cons..., storage_cons...)
    end
    model = ExaModel(core; prod = true, kwargs...)
    return model, vars, cons
end

# Add storage units
function _add_storage(core, d, Nt, vm, c_power_balance, storage_complementarity)
    # ss = [storage active power  storage reactive power] = [ps qs]
    @add_var(core, ss, size(d.storage_conductor, 1), 2, Nt; lvar = -d.ssmax, uvar = d.ssmax)
    @add_var(core, qsc, size(d.storage, 1), Nt; lvar = d.qscmin, uvar = d.qscmax)
    @add_var(core, se, size(d.storage, 1), Nt; start = d.se_start, lvar = 0, uvar = d.semax)
    @add_var(core, sc, size(d.storage, 1), Nt; start = d.sc_start, lvar = 0, uvar = d.scmax)
    @add_var(core, sd, size(d.storage, 1), Nt; lvar = 0, uvar = d.sdmax)

    @add_con!(core, c_power_balance[u.bus_terminal, u.pq, u.tidx] +=
        ss[u.storage_conductor, u.pq, u.tidx] for u in d.storage_conductor_pq)

    @add_con(core, c_storage_state,
        c_storage_state_term(k, se[k.i, k.tidx], sc[k.i, k.tidx], sd[k.i, k.tidx]) for k in d.storage)
    @add_con!(core, c_storage_state[k.i, k.tidx] += -se[k.i, k.tidx - 1] for k in d.storage[:, 2:Nt])
    cons = (; c_storage_state)

    if storage_complementarity
        @add_con(core, c_storage_complementarity, sc[k.i, k.tidx] * sd[k.i, k.tidx] for k in d.storage)
        cons = (; cons..., c_storage_complementarity)
    end

    @add_con(core, c_storage_loss, -k.loss for k in d.storage_pq)
    @add_con!(core, c_storage_loss[u.storage, u.pq, u.tidx] += c_storage_loss_term(u,
        ss[u.storage_conductor, u.pq, u.tidx], ss[u.storage_conductor, 1, u.tidx], ss[u.storage_conductor, 2, u.tidx],
        vm[u.bus_terminal, u.tidx]) for u in d.storage_conductor_pq)
    @add_con!(core, c_storage_loss[k.i, 1, k.tidx] += sd[k.i, k.tidx] - sc[k.i, k.tidx] for k in d.storage)
    @add_con!(core, c_storage_loss[k.i, 2, k.tidx] += -qsc[k.i, k.tidx] for k in d.storage)

    @add_con(core, c_storage_thermal_limit, -k.thermal_rating^2 for k in d.thermal_storage;
        lcon = d.thermal_storage_ninf)
    @add_con!(core, c_storage_thermal_limit[u.thermal_storage, u.tidx] +=
        ss[u.storage_conductor, 1, u.tidx]^2 + ss[u.storage_conductor, 2, u.tidx]^2 for u in d.thermal_storage_conductor)

    return core, (; ss, qsc, se, sc, sd), (; cons..., c_storage_loss, c_storage_thermal_limit)
end
