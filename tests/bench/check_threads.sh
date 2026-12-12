#!/bin/bash
# check_threads.sh
#
# Thread-count independence: ISLAND4 (32 km) runs 0-200 yr on 1 and on N OpenMP threads (default 4). The restarts
# at 200 yr must agree bit for bit in every variable. With yelmo.lin_solver = "native" they do; with "lis" the
# linear solves depend on the thread count (sums split per thread, SSOR blocks per thread).
# The SSA solve uses production settings (CG + SSOR, tol 1e-3): with the bench's tight tolerance the thread
# dependence of LIS stays below single precision (wp = sp) and the check could not fail.
#
# Usage (from the yelmo root, after `make bench openmp=1`; needs runme and h5diff):
#   tests/bench/check_threads.sh [outdir] [fixture] [nthreads]
# Defaults: outdir = output/check_threads, fixture = input/bench/island4-32km.nc, nthreads = 4
# EXTRA adds runme parameters, e.g. EXTRA=yelmo.lin_solver=lis (expected to FAIL).

set -u
OUT=$(mkdir -p "${1:-output/check_threads}" && cd "${1:-output/check_threads}" && pwd)
FIX=$(cd "$(dirname "${2:-input/bench/island4-32km.nc}")" && pwd)/$(basename "${2:-input/bench/island4-32km.nc}")
NT=${3:-4}
EXE=${EXE:-libyelmo/bin/yelmo_bench.x}
PAR=par/yelmo_bench_ISLAND4.nml
COMMON=(bench.fixture=$FIX yelmo.grid_name=ISLAND4-32KM ctrl.time_end=200
        ydyn.ssa_lis_opt_energy="-i cg -p ssor -maxiter 200 -tol 1.0e-3 -initx_zeros false" ${EXTRA:-})

run() {  # run <dir> <nthreads> <params...>
    d=$1; n=$2; shift 2
    rm -rf "$d"
    OMP_NUM_THREADS=$n runme -r -e $EXE --omp "$n" -n $PAR -o "$d" -p "${COMMON[@]}" "$@" > /dev/null 2>&1
    # runme starts the run in the background: wait for the end-of-run summary
    # ("Speed = ..."), printed after the restart is written (at most 15 min)
    for _ in $(seq 900); do
        grep -q "^Speed" "$d/out.out" 2>/dev/null && return 0
        sleep 1
    done
    echo "FAIL: run in $d did not finish (see $d/out.out)"; exit 1
}

run "$OUT/omp1"     1
run "$OUT/omp$NT"   "$NT"

A=$OUT/omp1/yelmo_restart.nc; B=$OUT/omp$NT/yelmo_restart.nc
[ -f "$A" ] && [ -f "$B" ] || { echo "FAIL: restart files missing in $OUT"; exit 1; }

diffs=$(h5diff -r "$A" "$B" 2>&1 | awk '/^dataset:/{d=$2} /^[0-9]+ differences found/{if ($1>0) print "  " d ": " $1 " differences"}')
if [ -n "$diffs" ]; then
    echo "FAIL: restart on 1 vs $NT threads differ:"; echo "$diffs"; exit 1
fi
echo "PASS: restart on 1 vs $NT threads identical (all variables)"
