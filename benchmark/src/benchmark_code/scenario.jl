# Math data of one PMDlab feeder: the case as shipped, and the multiperiod storage scenario as PMD multinetwork data

import PowerModelsDistribution as PMD

# Periods: NT periods of TIME_ELAPSED hours
const NT           = 96
const TIME_ELAPSED = 0.25

# Load profile: IEEE RTS 96 Table 4, hourly load in percent of daily peak, summer weeks 18 to 30, weekday.
# Interpolated linearly to the periods, hour 24 = hour 0
const LOAD_PROFILE = [64, 60, 58, 56, 56, 58, 64, 76, 87, 95, 99, 100, 99, 100, 100, 97, 96, 96, 93, 92, 92, 93, 87, 72] ./ 100

# Storage unit: Section V.A of arXiv:2004.14768, values over the 259 MW peak load of its 14 bus case.
# Energy in hours of feeder peak load, power in multiples of feeder peak load
const STORAGE = (
    energy_rating = 200 / 259, energy = 1 / 259, charge_rating = 100 / 259, discharge_rating = 75 / 259,
    thermal_rating = 1000 / 259, charge_efficiency = 0.85, discharge_efficiency = 0.90,
    # converter loss at full charge power, and x / r
    loss_at_charge_rating = 0.1, x_over_r = 0.1,
)

# Quadratic cost added to every generator: quadratic term over linear term of the source marginal cost at feeder peak load.
# arXiv:2004.14768 adds 0.2 $/MWh^2 to its generators, the cheapest at 7.920951 $/MWh, with a 259 MW peak load
const COST_RATIO = 2 * 0.2 * 259 / 7.920951

# NT load scalars from the hourly LOAD_PROFILE
function get_load_scale()
    hour(t) = (h = floor(Int, t); f = t - h; (1 - f) * LOAD_PROFILE[mod1(h + 1, 24)] + f * LOAD_PROFILE[mod1(h + 2, 24)])
    return [hour(TIME_ELAPSED * (tidx - 1)) for tidx in 1:NT]
end

# Feeder peak load [pu]: sum of the load pd
get_peak_load(math) = sum(sum(load["pd"]) for load in values(math["load"]))

# Storage bus: bus of the largest load
get_storage_bus(math) = argmax(load -> sum(load["pd"]), collect(values(math["load"])))["load_bus"]

# Storage unit of STORAGE, scaled by the feeder peak load
function get_storage(math)
    peak, bus = get_peak_load(math), get_storage_bus(math)
    charge_rating = STORAGE.charge_rating * peak
    connections = math["bus"][string(bus)]["terminals"]
    # r: loss at charge_rating, split over the conductors at vm = 1, is loss_at_charge_rating * charge_rating
    r = STORAGE.loss_at_charge_rating * length(connections) / charge_rating
    return Dict{String,Any}(
        "index" => 1, "name" => "s1", "source_id" => "storage.s1", "status" => 1, "control_mode" => 0,
        "storage_bus" => bus, "connections" => connections, "configuration" => PMD.WYE,
        "energy" => STORAGE.energy * peak, "energy_rating" => STORAGE.energy_rating * peak,
        "charge_rating" => charge_rating, "discharge_rating" => STORAGE.discharge_rating * peak,
        "charge_efficiency" => STORAGE.charge_efficiency, "discharge_efficiency" => STORAGE.discharge_efficiency,
        "thermal_rating" => STORAGE.thermal_rating * peak, "qmin" => -STORAGE.thermal_rating * peak,
        "qmax" => STORAGE.thermal_rating * peak, "r" => r, "x" => STORAGE.x_over_r * r,
        "p_loss" => 0.0, "q_loss" => 0.0, "ps" => 0.0, "qs" => 0.0,
    )
end

# Math data of the case as shipped, with the source voltage fixed through its bounds
function get_case(case)
    math = PMD.parse_file(joinpath(DATADIR, "$(case)_model_math.json"))
    for bus in values(math["bus"])
        bus["bus_type"] == 3 || continue
        bus["vmin"], bus["vmax"] = float.(bus["vm"]), float.(bus["vm"])
    end
    return math
end

# Single period math data of the scenario: fixed source voltage through its bounds, storage unit, quadratic generator cost
function get_scenario(case)
    math = get_case(case)
    math["storage"] = Dict{String,Any}("1" => get_storage(math))
    source = only(gen for gen in values(math["gen"]) if math["bus"][string(gen["gen_bus"])]["bus_type"] == 3)
    c2 = COST_RATIO * source["cost"][1] / (2 * get_peak_load(math))
    for gen in values(math["gen"])
        c1, c0 = gen["cost"]
        gen["cost"] = [c2, c1, c0]
    end
    return math
end

# Multinetwork math data: one network per period, loads scaled by the load profile
function get_mn_math(case)
    math = get_scenario(case)
    global_keys = ("data_model", "name", "map", "bus_lookup")
    mn_math = Dict{String,Any}(k => math[k] for k in global_keys if haskey(math, k))
    mn_math["multinetwork"] = true
    mn_math["nw"] = Dict{String,Any}()
    for (tidx, scale) in enumerate(get_load_scale())
        nw = Dict{String,Any}(k => deepcopy(v) for (k, v) in math if !(k in global_keys))
        nw["time_elapsed"] = TIME_ELAPSED
        for load in values(nw["load"])
            load["pd"] = scale .* load["pd"]
            load["qd"] = scale .* load["qd"]
        end
        mn_math["nw"][string(tidx)] = nw
    end
    return mn_math
end

# PMD multinetwork OPF without the storage complementarity constraint: PMD.build_mn_mc_opf without that constraint, and the JuMP subexpression cache emptied after each period
function build_mn_mc_opf_no_complementarity(pm::PMD.AbstractUnbalancedPowerModel)
    for (n, network) in PMD.nws(pm)
        PMD.variable_mc_bus_voltage(pm; nw = n)
        PMD.variable_mc_branch_power(pm; nw = n)
        PMD.variable_mc_switch_power(pm; nw = n)
        PMD.variable_mc_transformer_power(pm; nw = n)
        PMD.variable_mc_generator_power(pm; nw = n)
        PMD.variable_mc_load_power(pm; nw = n)
        PMD.variable_mc_storage_power(pm; nw = n)

        PMD.constraint_mc_model_voltage(pm; nw = n)
        for i in PMD.ids(pm, n, :ref_buses)
            PMD.constraint_mc_theta_ref(pm, i; nw = n)
        end
        for id in PMD.ids(pm, n, :gen)
            PMD.constraint_mc_generator_power(pm, id; nw = n)
        end
        for id in PMD.ids(pm, n, :load)
            PMD.constraint_mc_load_power(pm, id; nw = n)
        end
        for i in PMD.ids(pm, n, :bus)
            PMD.constraint_mc_power_balance(pm, i; nw = n)
        end
        for i in PMD.ids(pm, n, :storage)
            PMD.constraint_mc_storage_losses(pm, i; nw = n)
            PMD.constraint_mc_storage_thermal_limit(pm, i; nw = n)
        end
        for i in PMD.ids(pm, n, :branch)
            PMD.constraint_mc_ohms_yt_from(pm, i; nw = n)
            PMD.constraint_mc_ohms_yt_to(pm, i; nw = n)
            PMD.constraint_mc_voltage_angle_difference(pm, i; nw = n)
            PMD.constraint_mc_thermal_limit_from(pm, i; nw = n)
            PMD.constraint_mc_thermal_limit_to(pm, i; nw = n)
            PMD.constraint_mc_ampacity_from(pm, i; nw = n)
            PMD.constraint_mc_ampacity_to(pm, i; nw = n)
        end
        for i in PMD.ids(pm, n, :switch)
            PMD.constraint_mc_switch_state(pm, i; nw = n)
            PMD.constraint_mc_switch_thermal_limit(pm, i; nw = n)
            PMD.constraint_mc_switch_ampacity(pm, i; nw = n)
        end
        for i in PMD.ids(pm, n, :transformer)
            PMD.constraint_mc_transformer_power(pm, i; nw = n)
        end
        # Empty the JuMP cache of nonlinear subexpressions after each period
        empty!(pm.model.subexpressions)
    end

    network_ids = sort(collect(PMD.nw_ids(pm)))
    n_1 = network_ids[1]
    for i in PMD.ids(pm, :storage; nw = n_1)
        PMD.constraint_storage_state(pm, i; nw = n_1)
    end
    for n_2 in network_ids[2:end]
        for i in PMD.ids(pm, :storage; nw = n_2)
            PMD.constraint_storage_state(pm, i, n_1, n_2)
        end
        n_1 = n_2
    end

    PMD.objective_mc_min_fuel_cost(pm)
end
