#!/usr/bin/env bash
set -euo pipefail
HERE="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
if [ "$#" -ne 5 ]; then
    echo "Usage: $0 contigs.fna depth.tsv bams out.tsv threads" >&2
    exit 2
fi
export OMP_NUM_THREADS="$5"
export OMP_WAIT_POLICY=PASSIVE
export OMP_MAX_ACTIVE_LEVELS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS="$5"
export PYTHONDONTWRITEBYTECODE=1
if [ ! -x "$HERE/features" ] || [ ! -f "$HERE/core.so" ]; then
    "$HERE/build.sh"
fi
exec python3 "$HERE/binner.py" "$@"
