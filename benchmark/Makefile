# Benchmark: multiperiod storage scenario of three PMDlab feeders, PMD with Ipopt and ExaModels with MadNLP on CPU and GPU
#
#   make                 fresh run: clear results_data/ and logs/, run every (backend, case), write results_table.txt
#   make hsl HSL=<path>  install a licensed HSL_jll.jl into the environment
#   make resume          continue a run, finished (backend, case) pairs are skipped
#   make table           regenerate results_table.txt from results_data/

export JULIA ?= julia
HELPERS = include("src/benchmark_code/benchmark_helpers.jl")

.PHONY: all benchmark instantiate hsl resume table clean clean-results

all: benchmark

benchmark: instantiate clean clean-results
	bash run_benchmark.sh

resume: instantiate
	bash run_benchmark.sh

instantiate:
	$(JULIA) --project=. -e 'using Pkg; Pkg.instantiate()'

hsl:
	@[ -n "$(HSL)" ] || { echo "Usage: make hsl HSL=/full/path/to/HSL_jll.jl"; exit 1; }
	$(JULIA) --project=. -e 'using Pkg; Pkg.develop(path="$(HSL)")'

table:
	$(JULIA) --project=. src/benchmark_code/create_results_table.jl

clean:
	$(JULIA) --project=. -e '$(HELPERS); rm(LOGDIR; recursive = true, force = true)'

clean-results:
	$(JULIA) --project=. -e '$(HELPERS); foreach(f -> f == "README.md" || rm(joinpath(RESULTDIR, f)), readdir(RESULTDIR)); rm(RESULTS_TABLE; force = true)'
