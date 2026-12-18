#!/bin/bash
# Clock-like, multi-chain rerun of Experiment 2 (Linux or WSL). Idempotent: rerun to resume.
#   bash run_all.sh            # build tools if needed, prepare data, run all jobs, analyse
# Settings (environment): RUN (run dir), CHAINS, HOURS, PARALLEL, STATUS_DIR, HISTORIAN, BALIPHY, INDELIBLE
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../../.." && pwd)
RUN=${RUN:-$HOME/clockrerun/run}
TOOLS=${TOOLS:-$HOME/clockrerun/tools}
[ -f "$TOOLS/env.sh" ] && . "$TOOLS/env.sh"   # library paths, if setup_wsl.sh ran without root
CHAINS=${CHAINS:-4}; HOURS=${HOURS:-2}; PARALLEL=${PARALLEL:-12}
HISTORIAN=${HISTORIAN:-$TOOLS/historian-mod/bin/historian}
BALIPHY=${BALIPHY:-$TOOLS/bali-phy/bin/bali-phy}
INDELIBLE=${INDELIBLE:-$TOOLS/indelible/indelible}
DATA=${DATA:-$TOOLS/experiment2-data/data/simulation/experiment2}
mkdir -p "$RUN" "$TOOLS"
for x in "$HISTORIAN" "$BALIPHY" "$INDELIBLE"; do [ -x "$x" ] || { echo "missing $x: run setup_wsl.sh first"; exit 1; }; done
[ -d "$DATA" ] || { echo "missing $DATA: run setup_wsl.sh first"; exit 1; }
[ -f "$RUN/jobs.json" ] || python3 "$HERE/prepare.py" --data "$DATA" --out "$RUN" --indelible "$INDELIBLE" --chains "$CHAINS"
python3 "$HERE/run.py" --out "$RUN" --historian "$HISTORIAN" --baliphy "$BALIPHY" \
  --hours "$HOURS" --parallel "$PARALLEL" ${STATUS_DIR:+--status-dir "$STATUS_DIR"}
python3 "$HERE/analyze.py" --out "$RUN" | tee "$RUN/analysis.out"
[ -n "${STATUS_DIR:-}" ] && cp -r "$RUN/analysis" "$STATUS_DIR/" || true
