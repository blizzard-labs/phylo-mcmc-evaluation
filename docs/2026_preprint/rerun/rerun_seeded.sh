#!/bin/bash
# Seeded, multi-chain re-run of Experiment 2 on the ARCHIVED ReconBench datasets.
# Run from the phylo-mcmc-evaluation repo root (branch 2025-summer-evaluation).
# Each tool gets CHAINS independent chains with fixed seeds and a fixed sample budget,
# so results do not depend on hardware speed. Wall-clock time is recorded separately.
set -euo pipefail
CHAINS=${CHAINS:-4}            # independent chains per tool and dataset
H_SAMPLES=${H_SAMPLES:-30000}  # Historian saved samples per chain (~median of the 2-h runs)
B_ITERS=${B_ITERS:-12000}      # BAli-Phy iterations per chain (~median of the 2-h runs)
HISTORIAN=${HISTORIAN:-./tools/historian}
OUT=${OUT:-results/rerun_seeded}
for t in 1 2 3 4; do for s in 1 2 3 4 5; do
  D=data/simulation/experiment2/SCOPt${t}e2/seq_${s}
  # the archived run folders are zipped; extract the two settings files we need
  X=$OUT/archived/T${t}S${s}; mkdir -p $X
  unzip -o -q -j $D/historian.zip '*lg.json' -d $X
  unzip -o -q -j $D/baliphy-1.zip '*C1.run.json' -d $X
  shape=$(awk '/\[rates\]/{print $3}' $D/control_files/control.txt)
  # BAli-Phy -I model string is read from the archived run record so settings match exactly
  imodel=$(python3 -c "import json,sys;c=json.load(open('$X/C1.run.json'))['command'];print(c[c.index('-I')+1])")
  for c in $(seq 1 $CHAINS); do
    seed=$((1000*t + 100*s + c))
    o=$OUT/T${t}S${s}/chain$c; mkdir -p $o
    /usr/bin/time -p $HISTORIAN reconstruct -seqs $D/sequences.fasta -mcmc \
      -model $X/lg.json -gamma 5 -shape $shape \
      -samples $H_SAMPLES -seed $seed -trace $o/historian.trace -v5 > $o/historian.log 2>&1
    /usr/bin/time -p bali-phy $D/sequences.fasta -A Amino-Acids --seed $seed -i $B_ITERS \
      -n $o/baliphy -S "lg08 +> f(lg08_freq) +> Rates.gamma(5, alpha=$shape)" -I "$imodel" \
      > $o/baliphy.log 2>&1
  done
done; done
# Then: score each chain as in Experiment 2, and compare chains within a tool with
# split-frequency agreement (ASDSF) and topology ESS before comparing tools.
