# Cases, backends, paths and result file helpers shared by the benchmark scripts

# Smallest, medium (log scale midpoint of nvar) and largest of the 128 PMDlab multiperiod instances
const CASES    = ["network_23_feeder_3", "network_20_feeder_2", "network_8_feeder_2"]
const BACKENDS = ["pmd", "cpu", "gpu"]

# Reruns of the solve after the first solve, for the shifted geometric mean
const N_RERUNS  = Dict("pmd" => 3, "cpu" => 3, "gpu" => 3)
const SGM_SHIFT = 0.01

const BENCHMARK_DIR = normpath(joinpath(@__DIR__, "..", ".."))
const DATADIR       = joinpath(BENCHMARK_DIR, "problem_data")
const RESULTDIR     = joinpath(BENCHMARK_DIR, "results_data")
const LOGDIR        = joinpath(BENCHMARK_DIR, "logs")
const RESULTS_TABLE = joinpath(BENCHMARK_DIR, "results_table.txt")

result_path(case, backend) = joinpath(RESULTDIR, "$(case)_$(backend).txt")
storage_path(case, backend) = joinpath(RESULTDIR, "$(case)_$(backend)_storage.csv")

# Shifted geometric mean of times [s]
t_sgmdelta(times, δ = SGM_SHIFT) = exp(sum(t -> log(t + δ), times) / length(times)) - δ

# Read the result file of (case, backend) into a Dict
function read_result(case, backend)
    d = Dict{String, String}()
    isfile(result_path(case, backend)) || return d
    for line in eachline(result_path(case, backend))
        i = findfirst('=', line)
        i === nothing && continue
        d[line[1:i-1]] = line[i+1:end]
    end
    return d
end

# Merge updates into the result file of (case, backend), keys sorted
function write_result(case, backend, updates)
    d = merge(read_result(case, backend), Dict(string(k) => replace(string(v), '\n' => ' ') for (k, v) in updates))
    mkpath(RESULTDIR)
    open(result_path(case, backend), "w") do io
        for k in sort(collect(keys(d)))
            println(io, k, "=", d[k])
        end
    end
end

# Parse a CSV of floats from the result file
parse_floats(s) = [parse(Float64, t) for t in split(s, ","; keepempty = false)]
