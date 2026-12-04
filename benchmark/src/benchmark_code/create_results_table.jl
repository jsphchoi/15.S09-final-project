# Assemble results_data/*.txt into results_table.txt

using Printf
include(joinpath(@__DIR__, "benchmark_helpers.jl"))

const REPORT = RESULTS_TABLE

g(d, k) = get(d, k, "")
num(s) = tryparse(Float64, s)
f(x, fmt) = x === nothing ? "-" : Printf.format(Printf.Format(fmt), x)
dash(s) = isempty(s) ? "-" : s

const MADNLP_CODES = Dict("SOLVE_SUCCEEDED" => "0", "SOLVED_TO_ACCEPTABLE_LEVEL" => "0A", "RESTORATION_FAILED" => "R",
    "SEARCH_DIRECTION_BECOMES_TOO_SMALL" => "D", "INFEASIBLE_PROBLEM_DETECTED" => "I", "DIVERGING_ITERATES" => "DV",
    "MAXIMUM_ITERATIONS_EXCEEDED" => "M", "MAXIMUM_WALLTIME_EXCEEDED" => "T", "error" => "E")
const PMD_CODES = Dict("LOCALLY_SOLVED" => "0", "OPTIMAL" => "0", "ALMOST_LOCALLY_SOLVED" => "0A", "ITERATION_LIMIT" => "M",
    "TIME_LIMIT" => "T", "LOCALLY_INFEASIBLE" => "I", "INFEASIBLE" => "I")
code(status, b) = get(b == "pmd" ? PMD_CODES : MADNLP_CODES, status, "?")

# Status: the first solve, the stage reached when the run stopped early
function stat(d, b)
    stage = g(d, "stage")
    isempty(stage) && return isempty(g(d, "exit_code")) ? "-" : "K:start"
    stage == "done" || return "K:" * stage
    return code(g(d, "status"), b)
end

function rerun_statuses(d)
    s = g(d, "rerun_statuses")
    return isempty(s) ? String[] : split(s, ",")
end
rerun_ok(d, b) = [code(s, b) == "0" for s in rerun_statuses(d)]

# Shifted geometric mean of the successful rerun times
rerun_time(d, b) = (t = parse_floats(g(d, "rerun_times"))[rerun_ok(d, b)]; isempty(t) ? nothing : t_sgmdelta(t))

# Successful reruns out of all reruns
rerun_count(d, b) = (ok = rerun_ok(d, b); isempty(ok) ? "-" : "$(count(ok))/$(length(ok))")

D = Dict((c, b) => read_result(c, b) for c in CASES for b in BACKENDS)
result(c, b) = get(D, (c, b), Dict{String, String}())

# A key written by every pair of case, from the first of backends that has it
shared(c, k, backends = BACKENDS) = something((g(result(c, b), k) for b in backends if !isempty(g(result(c, b), k)))..., "")
buf = IOBuffer()

println(buf, "multiperiod  |  reruns: ", join(("$b $(N_RERUNS[b])" for b in BACKENDS), ", "))

# Width of the case column, header of one backend
CW = max(8, maximum(length, CASES))
cols = @sprintf("%7s %5s %9s %9s %9s %4s %13s %8s", "STAT", "ITER", "BUILD(s)", "FIRST(s)", "RERUN(s)", "OK", "OBJ", "VIOL")
const LABELS = Dict("pmd" => "PMD (Ipopt)", "cpu" => "ExaModels CPU (MadNLP)", "gpu" => "ExaModels GPU (MadNLP)")
const EXA = ("cpu", "gpu")
others = [b for b in BACKENDS if b != "pmd"]

# One backend of a row
group(d, b) = @sprintf("%7s %5s %9s %9s %9s %4s %13s %8s", stat(d, b), f(num(g(d, "iter")), "%.0f"), f(num(g(d, "build_time")), "%.1f"),
    f(num(g(d, "solve_time")), "%.1f"), f(rerun_time(d, b), "%.4f"), rerun_count(d, b), f(num(g(d, "objective")), "%.6e"),
    f(num(g(d, "max_viol")), "%.1e"))

left = @sprintf("%-*s %6s %4s %9s %9s", CW, "Case", "nbus", "nt", "nvar", "ncon")
right = join([[@sprintf("%9s", "DIFF $b") for b in others]; @sprintf("%9s", "SC*SD")], " ")
hdr = join([left; fill(cols, length(BACKENDS)); right], " | ")
major = join([" "^length(left); [@sprintf("%-*s", length(cols), "  " * LABELS[b]) for b in BACKENDS]], " | ") * " |"
bar, sep = "="^length(hdr), "-"^length(hdr)
println(buf, bar, "\nSOLVE\n", bar, "\n", major, "\n", hdr, "\n", sep)
for c in CASES
    obj(b) = num(g(result(c, b), "objective"))
    reldiff(b) = obj(b) === nothing || obj("pmd") === nothing ? nothing : (obj(b) - obj("pmd")) / abs(obj("pmd"))
    sc_sd = filter(!isnothing, [num(g(result(c, b), "max_sc_sd")) for b in BACKENDS])
    sizes = @sprintf("%-*s %6s %4s %9s %9s", CW, c, dash(shared(c, "nbus")), dash(shared(c, "nt")), dash(shared(c, "nvar", EXA)), dash(shared(c, "ncon", EXA)))
    checks = join([[@sprintf("%9s", f(reldiff(b), "%.1e")) for b in others];
        @sprintf("%9s", f(isempty(sc_sd) ? nothing : maximum(sc_sd), "%.1e"))], " ")
    println(buf, join([sizes; [group(result(c, b), b) for b in BACKENDS]; checks], " | "))
end
println(buf, sep)

# Cases solved out of all cases
for b in BACKENDS
    println(buf, "SOLVED $b: $(count(c -> stat(result(c, b), b) == "0", CASES))/$(length(CASES)) cases")
end

# Machines
println(buf, "\nMACHINES")
for c in CASES, b in BACKENDS
    d = result(c, b)
    isempty(g(d, "host")) && continue
    println(buf, "  $c $b: $(g(d, "host")), $(g(d, "cpu"))", isempty(g(d, "gpu")) ? "" : ", $(g(d, "gpu"))")
end

println(buf, "\nTABLE KEY")
println(buf, "  nvar, ncon := size of the ExaModels model, from cpu, else from gpu")
println(buf, "  STAT       := status of the first solve, ITER its iterations")
# Only the STAT codes in the table
const STAT_KEYS = ["0" => "solved", "0A" => "acceptable", "R" => "restoration failed", "D" => "search direction too small",
    "I" => "infeasible", "DV" => "diverging", "M" => "max iterations", "T" => "max walltime", "E" => "error", "?" => "other status"]
used = Set(stat(result(c, b), b) for c in CASES for b in BACKENDS)
stat_keys = ["$k $v" for (k, v) in STAT_KEYS if k in used]
any(startswith("K:"), used) && push!(stat_keys, "K:<stage> = the run stopped in that stage")
"K:start" in used && push!(stat_keys, "K:start = the run stopped before the first stage")
"-" in used && push!(stat_keys, "- = not run")
println(buf, "                ", join(stat_keys, ", "))
println(buf, "  BUILD(s)   := build of the model: JuMP model of PMD for pmd, ExaModel for cpu and gpu")
println(buf, "  FIRST(s)   := first solve, including compilation")
println(buf, "  RERUN(s)   := shifted geometric mean (δ = $(SGM_SHIFT) s) of the successful reruns of the solve from the same start point")
println(buf, "  OK         := successful reruns / reruns")
println(buf, "  OBJ        := objective of the first solve")
println(buf, "  VIOL       := largest constraint or bound violation of the first solve, against the unrelaxed bounds")
println(buf, "  DIFF       := (OBJ - OBJ of pmd) / |OBJ of pmd|")
println(buf, "  SC*SD      := largest max_sc_sd of the backends, max_sc_sd the largest sc * sd of the periods in the first solve")
println(buf, "  SOLVED     := cases with STAT 0 / cases")

report = String(take!(buf))
print(report)
write(REPORT, report)
