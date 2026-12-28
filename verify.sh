#!/usr/bin/env bash
set -euo pipefail
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
    echo "Optimized Python (-O / -OO) is refused" >&2
    exit 2
fi
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
cd "$(dirname "$0")"
exec python3 -B verify.py
