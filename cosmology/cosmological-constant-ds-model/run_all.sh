#!/usr/bin/env bash
# Full pipeline. Usage:  ./run_all.sh            (full, ~10-15 min on 2 cores)
#                        QUICK=1 ./run_all.sh    (smoke test, ~2-3 min)
# Environment: PYTHON (default python3), JOBS (default 2), DS_OUT (default out)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
JOBS=${JOBS:-2}
Q=${QUICK:+--quick}
echo "### step 1: reproduce the published minimum";   $PY s1_reproduce.py
echo "### step 2: flux ladder, zero-energy flux";     $PY s2_ladder.py
echo "### step 3: flux discretuum at N=4";            $PY s3_flux_scan.py --jobs "$JOBS" $Q
echo "### step 4: formal twist scaling";              $PY s4_twist.py $Q
echo "### step 5: sensitivity";                       $PY s5_sensitivity.py $Q
echo "### step 6: verify the best candidate";         $PY s6_verify_best.py
echo "### checks";                                    $PY check.py
