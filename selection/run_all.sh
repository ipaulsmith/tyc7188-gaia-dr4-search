#!/bin/bash
# Re-run of the whole selection and of the chance-alignment test.
#   bash run_all.sh          from the saved archive answers (raw/), a few minutes, no network
#   bash run_all.sh --fresh  everything again from the Gaia DR4 archive (raw/ and out/ are deleted), 1-2 hours
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
if [ "${1:-}" = "--fresh" ]; then rm -rf raw out; fi
mkdir -p raw out
for s in s1_records s2_neighbours s3_select s4_nss s4_count s5_fields s5_shift s6_inject s7_tyc_field s8_hip66514 s9_candidates; do
  echo "== $s"
  nice -n 10 "$PY" "$s.py" > "out/log_$s.txt" 2>&1 || { echo "error in $s, see out/log_$s.txt"; exit 1; }
done
shasum -a 256 *.py run_all.sh PREREG.md PREREG.sha256.txt raw/* out/* > SHA256SUMS
echo "done: out/*_summary.json, SHA256SUMS"
