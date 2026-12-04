# Solve the multiperiod storage scenario of one case on one backend
#   julia --project=. src/benchmark_code/solve_cases.jl <pmd|cpu|gpu> <case>

include(joinpath(@__DIR__, "benchmark_helpers.jl"))
include(joinpath(@__DIR__, "scenario.jl"))

const BACKEND, CASE = ARGS[1], ARGS[2]

# Solver
const TOL          = 1e-6
const MAX_ITER     = 3000
const RELAX_FACTOR = 1e-10

using DelimitedFiles
if BACKEND == "pmd"
    using JuMP, Ipopt, HSL_jll
else
    using ExaModels, MadNLP, NLPModels
    import ExaModels: ExaCore, ExaModel, @add_var, @add_con, @add_con!, @add_obj, convert_array
    foreach(f -> include(joinpath(@__DIR__, "..", "model_code", f)), ("parser.jl", "constraint.jl", "opf.jl"))
end
if BACKEND == "gpu"
    using cuMadNLP, CUDA, CUDSS
end

PMD.silence!()

# MadNLP options, presets and linear solvers, Ipopt options
MADNLP_OPTS() = (bound_relax_factor = RELAX_FACTOR,)
GPU_PRESET() = MadNLP.CondensedPreset
CPU_PRESET() = MadNLP.AugmentedPreset
GPU_SOLVER() = cuMadNLP.CUDSSSolver
CPU_SOLVER() = MadNLP.Ma27Solver
IPOPT_OPTS() = ("linear_solver" => "ma27", "hsllib" => HSL_jll.libhsl_path, "tol" => TOL, "max_iter" => MAX_ITER, "bound_relax_factor" => RELAX_FACTOR, "print_level" => 0, "sb" => "yes")

sync() = BACKEND == "gpu" && CUDA.synchronize()
reclaim() = (GC.gc(); BACKEND == "gpu" && CUDA.reclaim())
gpu_name() = BACKEND == "gpu" ? CUDA.name(CUDA.device()) : ""

# Merge updates into the result file of this (case, backend)
record(updates) = write_result(CASE, BACKEND, updates)

# PMD with Ipopt: JuMP model of the scenario
build_pmd(data) = PMD.instantiate_mc_model(data, PMD.ACPUPowerModel, build_mn_mc_opf_no_complementarity; multinetwork = true)
get_size_pmd(pm) = (JuMP.num_variables(pm.model), JuMP.num_constraints(pm.model; count_variable_in_set_constraints = false))

# Timed solve, Ipopt solve time [s] without the JuMP model copy. Storage values se, sc, sd and total ps per period
function solve_pmd(pm)
    GC.gc()
    result = PMD.optimize_model!(pm; optimizer = optimizer_with_attributes(Ipopt.Optimizer, IPOPT_OPTS()...))
    return (; time = MOI.get(pm.model, MOI.SolveTimeSec()), status = string(result["termination_status"]), iter = MOI.get(pm.model, MOI.BarrierIterations()),
        objective = result["objective"], get_storage_pmd(result)...)
end

# Largest constraint or bound violation at the solution, against the unrelaxed bounds
get_violation_pmd(pm, r) = maximum(values(JuMP.primal_feasibility_report(pm.model)); init = 0.0)

function get_storage_pmd(result)
    storage(key) = [sum(only(values(result["solution"]["nw"][string(tidx)]["storage"]))[key]) for tidx in 1:NT]
    return (; se = storage("se"), sc = storage("sc"), sd = storage("sd"), ps = storage("ps"))
end

# ExaModels with MadNLP: ExaModel of the scenario on the CPU or GPU
function build_exa(data)
    model, vars, cons = mc_opf_model(parse_mc_power_data(data); backend = BACKEND == "gpu" ? CUDABackend() : nothing)
    sync()
    return (; model, vars, x0 = copy(model.meta.x0))
end
get_size_exa(exa) = (exa.model.meta.nvar, exa.model.meta.ncon)

function solve_exa(exa)
    reclaim()
    copyto!(exa.model.meta.x0, exa.x0)
    t = time()
    result = madnlp(exa.model; tol = TOL, max_iter = MAX_ITER, print_level = MadNLP.WARN,
        preset = BACKEND == "gpu" ? GPU_PRESET() : CPU_PRESET(), linear_solver = BACKEND == "gpu" ? GPU_SOLVER() : CPU_SOLVER(),
        MADNLP_OPTS()...)
    sync()
    t = time() - t
    return (; time = t, status = string(result.status), iter = result.iter, objective = result.objective, x = result.solution,
        get_storage_exa(result, exa.vars)...)
end

# Largest constraint or bound violation at the solution, against the unrelaxed bounds
function get_violation_exa(exa, r)
    meta = exa.model.meta
    c = NLPModels.cons(exa.model, r.x)
    return max(maximum(max.(meta.lcon .- c, c .- meta.ucon)), maximum(max.(meta.lvar .- r.x, r.x .- meta.uvar)), 0.0)
end

function get_storage_exa(result, vars)
    value(v) = Array(solution(result, v))
    return (; se = vec(value(vars.se)), sc = vec(value(vars.sc)), sd = vec(value(vars.sd)),
        ps = vec(sum(value(vars.ss)[:, 1, :]; dims = 1)))
end

build(data) = BACKEND == "pmd" ? build_pmd(data) : build_exa(data)
get_size(m) = BACKEND == "pmd" ? get_size_pmd(m) : get_size_exa(m)
solve(m) = BACKEND == "pmd" ? solve_pmd(m) : solve_exa(m)
get_violation(m, r) = BACKEND == "pmd" ? get_violation_pmd(m, r) : get_violation_exa(m, r)

# Storage values of the first solve into the result file and the storage CSV
function record_storage(r)
    record(Dict("max_sc_sd" => maximum(r.sc .* r.sd), "se_max" => maximum(r.se), "sc_max" => maximum(r.sc), "sd_max" => maximum(r.sd)))
    open(io -> writedlm(io, [["tidx" "load_scale" "se" "sc" "sd" "ps"]; hcat(1:NT, get_load_scale(), r.se, r.sc, r.sd, r.ps)], ','),
        storage_path(CASE, BACKEND), "w")
end

function main()
    rm(result_path(CASE, BACKEND); force = true)
    record(Dict("stage" => "data", "host" => gethostname(), "cpu" => Sys.cpu_info()[1].model, "gpu" => gpu_name()))

    # Scenario data
    t = time(); data = get_mn_math(CASE); t_data = time() - t
    nw = data["nw"]["1"]
    record(Dict("data_time" => t_data, "nt" => NT, "nbus" => length(nw["bus"]), "nload" => length(nw["load"]),
        "ngen" => length(nw["gen"])))
    record(Dict("peak_load" => get_peak_load(nw) / first(get_load_scale()),
        "storage_bus" => only(values(nw["storage"]))["storage_bus"]))

    # Model
    record(Dict("stage" => "build"))
    t = time(); m = build(data); t_build = time() - t
    nvar, ncon = get_size(m)
    record(Dict("build_time" => t_build, "nvar" => nvar, "ncon" => ncon))

    # First solve
    record(Dict("stage" => "solve"))
    r = solve(m)
    record(Dict("solve_time" => r.time, "status" => r.status, "iter" => r.iter, "objective" => r.objective))
    record_storage(r)
    record(Dict("max_viol" => get_violation(m, r)))

    # Untimed warm-up solve: the second solve still compiles on the GPU
    record(Dict("stage" => "warmup"))
    solve(m)

    # Reruns from the same start point
    record(Dict("stage" => "rerun"))
    times, iters, statuses, objectives = Float64[], Int[], String[], Float64[]
    for i in 1:N_RERUNS[BACKEND]
        @info "rerun $i/$(N_RERUNS[BACKEND]) $CASE $BACKEND"
        rr = solve(m)
        push!(times, rr.time); push!(iters, rr.iter); push!(statuses, rr.status); push!(objectives, rr.objective)
        record(Dict("rerun_times" => join(times, ","), "rerun_iters" => join(iters, ","),
            "rerun_statuses" => join(statuses, ","), "rerun_objectives" => join(objectives, ",")))
    end

    record(Dict("stage" => "done"))
    @info "done $CASE $BACKEND"
end

main()
