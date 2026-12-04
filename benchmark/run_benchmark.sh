#!/usr/bin/env bash
# Run the benchmark: every (backend, case), then the results table.
#   bash run_benchmark.sh                                                     every pair, finished (backend, case) pairs are skipped
#   GPU_ID=1 bash run_benchmark.sh
#   bash run_benchmark.sh pmd:network_23_feeder_3 gpu:network_23_feeder_3   only these pairs, no results table
set -u
cd "$(dirname "$0")"
JULIA=${JULIA:-julia}
HELPERS=src/benchmark_code/benchmark_helpers.jl

read -r BACKENDS RESULTS LOGS < <($JULIA --project=. -e "include(\"$HELPERS\"); print(join(BACKENDS, \",\"), \" \", relpath(RESULTDIR), \" \", relpath(LOGDIR))")
mkdir -p "$LOGS" "$RESULTS"
CASES=$($JULIA --project=. -e "include(\"$HELPERS\"); print(join(CASES, \" \"))")
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 CUDA_VISIBLE_DEVICES=${GPU_ID:-${CUDA_VISIBLE_DEVICES:-0}}

# Run one (backend, case) in its own Julia process, skipped when already done
run() {
    local backend=$1 case=$2 result=$RESULTS/$2_$1.txt
    grep -qs "^stage=done" "$result" && return
    echo "[$(date '+%F %T')] $backend $case"
    $JULIA --project=. src/benchmark_code/solve_cases.jl "$backend" "$case" > "$LOGS/${backend}_$case.log" 2>&1
    local rc=$?
    [ $rc -ne 0 ] && echo "exit_code=$rc" >> "$result"
}

if [ $# -gt 0 ]; then
    for pair in "$@"; do run "${pair%%:*}" "${pair#*:}"; done
    exit 0
fi

for backend in ${BACKENDS//,/ }; do
    for case in $CASES; do run "$backend" "$case"; done
done
echo "[results table]"
$JULIA --project=. src/benchmark_code/create_results_table.jl
