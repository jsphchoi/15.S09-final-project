# Generator cost
gen_cost(g, pg) = g.c1 * pg + g.c0 / g.nconductor
gen_cost_quadratic(e, pg_c, pg_d) = e.c2 * pg_c * pg_d

# Ohm's law
c_ohms_yt_term(e, vm_fc, vm_fd, vm_td, va_fc, va_fd, va_td) =
    e.cos_fd * vm_fc * vm_fd * cos(va_fc - va_fd) + e.sin_fd * vm_fc * vm_fd * sin(va_fc - va_fd) -
    e.cos_td * vm_fc * vm_td * cos(va_fc - va_td) - e.sin_td * vm_fc * vm_td * sin(va_fc - va_td)

# Power balance demand
c_power_balance_demand(i, vm) = i.sd + i.ys * vm^2

# Ampacity limit
c_ampacity(a, p, q, vm) = p^2 + q^2 - vm^2 * a.c_rating^2
# Thermal limit
c_thermal(a, p, q) = p^2 + q^2 - a.rate_a^2

# Storage energy state
c_storage_state_term(k, se, sc, sd) =
    se - k.energy - k.time_elapsed * (k.charge_efficiency * sc - sd / k.discharge_efficiency)

# Storage losses
c_storage_loss_term(u, ss, ps, qs, vm) = ss - u.rx * (ps^2 + qs^2) / vm^2
