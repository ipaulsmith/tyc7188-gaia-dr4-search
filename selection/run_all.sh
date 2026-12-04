#!/bin/bash
# Повтор всего отбора и проверки случайных совпадений.
#   bash run_all.sh          пересчёт из сохранённых ответов архива (raw/), несколько минут
#   bash run_all.sh --fresh  всё заново из архива Gaia DR4 (raw/ и out/ удаляются), 1-2 часа
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python3}
if [ "${1:-}" = "--fresh" ]; then rm -rf raw out; fi
mkdir -p raw out
for s in s1_records s2_neighbours s3_select s4_nss s4_count s5_fields s5_shift s6_inject s7_tyc_field s8_hip66514 s9_candidates; do
  echo "== $s"
  nice -n 10 "$PY" "$s.py" > "out/log_$s.txt" 2>&1 || { echo "ошибка в $s, см. out/log_$s.txt"; exit 1; }
done
shasum -a 256 *.py run_all.sh PREREG.md PREREG.sha256.txt raw/* out/* > SHA256SUMS
echo "готово: out/*_summary.json, SHA256SUMS"
