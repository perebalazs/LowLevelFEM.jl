#!/usr/bin/env bash
set -euo pipefail

here=$(cd -- "$(dirname -- "$0")" && pwd)
repo=${LLFEM_BENCH_REPO:-$(cd -- "$here/../../../.." && pwd)}
output=${1:-$(mktemp -d "${TMPDIR:-/tmp}/ferrite-llfem-twist.XXXXXX")}
mkdir -p -- "$output/llfem" "$output/ferrite"
output=$(cd -- "$output" && pwd)
cp -- "$here"/llfem/*.jl "$output/llfem/"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

printf 'Mérési könyvtár: %s\n' "$output"
printf 'LLFEM\n'
(cd -- "$output/llfem" && julia --startup-file=no --threads=1 --project="$repo" run.jl) 2>&1 \
    | tee "$output/llfem/run.log"
printf 'Ferrite\n'
(cd -- "$output/ferrite" && julia --startup-file=no --threads=1 --project="$here" \
    "$here/ferrite/ferrite-neo-hookean-twist-mixed-p.jl") 2>&1 | tee "$output/ferrite/run.log"
julia --startup-file=no --threads=1 "$here/compare.jl" "$output"
