#!/usr/bin/env bash
# Step 0: rerun the 17 Dec reference scripts and compare with sigw_results_2026-12-17.txt byte by byte.
set -euo pipefail
cd "$(dirname "$0")/.."; P=$PWD/.venv/bin/python; R=$PWD/reference/sigw_results_2026-12-17.txt
mkdir -p runs/step0 && cd runs/step0 && ln -sf ../../src/ssm.csv ssm.csv
$P ../../src/emd_sigw_checks.py > checks.out; $P ../../src/emd_sigw_pta.py > pta.out; $P ../../src/emd_sigw_scan.py > scan.out
sec(){ awk -v a="^## $1\\\\." -v b="^## $2\\\\." '$0~a{f=1;next} $0~b{f=0} f' $R | sed '/^$/d'; }
diff <(sec 1 2) <(grep -E '^[0-9]\.[0-9]{2} ' checks.out) && echo "section 1 OK"
diff <(sec 2 3) <(grep -v -E '^[0-9]\.[0-9]{2} |^$' checks.out) && echo "section 2 OK"
diff <(sec 4 5) <(sed '/^$/d' pta.out) && echo "section 4 OK"
diff <(sec 5 9) <(sed '/^$/d' scan.out) && echo "section 5 OK"
cmp ../../reference/sigw_pta_2026-12-17.csv sigw_pta_2026-12-17.csv && echo "CSV OK"
echo "section 3: no script prints it"
