#!/usr/bin/env bash
# Steps 7-11 (section 3.7 of the note): the real flux lattice for N > 4. Needs out/ from run_all.sh.
# Usage:  bash run_twist.sh      Environment: PYTHON (default python3), JOBS (worker processes, default min(8, cores))
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
for f in reference.json critical_ref.json flux_scan.json flux_scan.csv; do
    [ -f "${DS_OUT:-out}/$f" ] || { echo "missing ${DS_OUT:-out}/$f: run run_all.sh first"; exit 1; }
done
echo "### step 7: allowed twists, tilts and fluxes";        $PY s7_twist_lattice.py
echo "### step 8: Lambda(N) with the derived lattice";      $PY s8_twist_table.py
echo "### step 10: sign-safe vacua over all ladders";       $PY s10_sign_safe.py
echo "### step 11: orientation of the wall flux";           $PY s11_wall_orientation.py
echo "### step 9: independent checks";                      $PY s9_verify_twist.py
