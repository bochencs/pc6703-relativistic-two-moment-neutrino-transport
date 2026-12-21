#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
if command -v shasum >/dev/null; then shasum -a 256 -c SHA256SUMS.txt; else sha256sum -c SHA256SUMS.txt; fi
python3 -B -W error verify.py
python3 -B -W error hyperbolicity_test.py
python3 -B -W error exact_cases.py
python3 -B -W error packet_check.py
python3 -B -W error sphere.py
python3 -B -W error collision.py
python3 -B -W error check_6703_pde.py
python3 -B -W error radial_reference.py
echo "REPLAY FINISHED"
