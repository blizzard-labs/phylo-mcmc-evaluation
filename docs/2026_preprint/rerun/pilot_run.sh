#!/bin/bash
# seeded pilot re-run of Historian on the six frozen datasets
H=/home/user/historian-mod/bin/historian
run(){ t=$1; s=$2; seed=$3
  D=/tmp/w/res/data/simulation/experiment2/SCOPt${t}e2/seq_${s}
  shape=$(awk '/\[rates\]/{print $3}' $D/control_files/control.txt)
  out=/tmp/rerun/T${t}S${s}_seed${seed}
  timeout 720 /home/user/historian-mod/bin/historian reconstruct -seqs $D/sequences.fasta -mcmc -model /tmp/w/raw/SCOPt${t}e2/seq_${s}/historian/historian/lg.json -gamma 5 -shape $shape -samples 100000 -seed $seed -trace $out.trace >/dev/null 2>$out.err
}
export -f run
for seed in 101 202; do for ds in "1 5" "2 1" "2 2" "2 3" "3 1" "3 2"; do echo "$ds $seed"; done; done | xargs -P 4 -L 1 bash -c 'run $0 $1 $2'
echo done
