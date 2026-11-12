#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 5 ]]; then
    echo "usage: run.sh contigs.fna depth.tsv bams_manifest_or_- out.tsv threads" >&2
    exit 2
fi
case "$5" in ''|*[!0-9]*) echo 'threads must be a positive integer' >&2; exit 2;; esac
binner_threads=$((10#$5))
if (( binner_threads < 1 )); then echo 'threads must be positive' >&2; exit 2; fi
set -- "$1" "$2" "$3" "$4" "$binner_threads"
export OMP_NUM_THREADS="$5"
export OPENBLAS_NUM_THREADS="$5"
export MKL_NUM_THREADS="$5"
export NUMEXPR_NUM_THREADS="$5"
export VECLIB_MAXIMUM_THREADS="$5"
export PYTHONDONTWRITEBYTECODE=1
exec python3 "$(dirname -- "$0")/binner.py" "$@"
