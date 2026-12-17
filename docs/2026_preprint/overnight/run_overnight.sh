#!/bin/bash
# Overnight tests of hypotheses H4 (starting tree) and H5 (clock) on the six frozen datasets.
# 18 Historian runs of 2 h, 4 at a time: about 10 hours on an M1.
# Usage: bash run_overnight.sh <experiment2 data dir> <results dir> [historian] [indelible]
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
DATA=$1; OUT=$2
HISTORIAN=${3:-$HERE/../../../tools/historian}
INDELIBLE=${4:-$HERE/../../../tools/indelible}
HOURS=${HOURS:-2}; PARALLEL=${PARALLEL:-4}
mkdir -p "$OUT"
python3 "$HERE/prepare.py" --data "$DATA" --out "$OUT" --indelible "$INDELIBLE"
# caffeinate keeps a Mac awake for the length of the run (absent on Linux)
KEEP=""; command -v caffeinate >/dev/null && KEEP="caffeinate -i"
$KEEP python3 "$HERE/run.py" --out "$OUT" --historian "$HISTORIAN" --hours "$HOURS" --parallel "$PARALLEL"
python3 "$HERE/analyze.py" --out "$OUT"
