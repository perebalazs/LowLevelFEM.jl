#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
base=$PWD
repo=${LLFEM_BENCH_REPO:-$(cd -- "$base/../../../.." && pwd)}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
run_case() {
    local name=$1
    shift
    printf '%s started %s\n' "$name" "$(date -Is)"
    (cd -- "$name" && /usr/bin/time -v -o memory.txt "$@" > run.log 2>&1)
    printf '%s completed %s\n' "$name" "$(date -Is)"
}
run_case llfem julia --startup-file=no --compiled-modules=existing --threads=1 --project="$repo" llfem_benchmark.jl
run_case ferrite julia --startup-file=no --compiled-modules=existing --threads=1 --project="$base/env" run.jl 3
fenics_cache=$(mktemp -d /tmp/llfem-larger-fenics-cache.XXXXXX)
run_case fenicsx env XDG_CACHE_HOME="$fenics_cache" OMPI_MCA_btl=self OMPI_MCA_pml=ob1 /usr/bin/python3 -u check.py 3
run_case gridap julia --startup-file=no --compiled-modules=existing --threads=1 --project=@v1.13 run.jl
printf 'ALL FOUR COMPLETED %s\n' "$(date -Is)"
