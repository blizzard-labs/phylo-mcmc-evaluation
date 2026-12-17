# Overnight tests: starting tree (H4) and molecular clock (H5)

Both tests use the six datasets on which Historian's tree froze (T1/S5, T2/S1–S3, T3/S1–S2).

- **Starting tree (H4).** Historian is started from (i) the true tree, made ultrametric, and (ii) a random
  ultrametric tree, instead of its default UPGMA tree (`-tree`). If the chain stays wherever it starts,
  the freeze is a property of the tree moves, not of the UPGMA start.
- **Clock (H5).** Each dataset is re-simulated with INDELible on a clock-like (ultrametric) version of its
  true tree, with the same substitution and indel parameters, and Historian is run from its default start.
  If the freeze and tree error persist, the clock mismatch does not explain them.

Ultrametric version of a tree: same topology; each node's height is its longest path to a leaf, rescaled so
the root height equals the tree's mean root-to-tip distance. Random start: uniform random merges with merge
times uniform up to the same root height. All seeds are fixed.

Each run: same model settings as Experiment 2 (archived `lg.json`, 5 gamma categories at the simulated
shape), one chain, 2 h wall clock. 18 runs, 4 at a time: about 10 h on an M1.

```
bash run_overnight.sh <repo on branch 2025-summer-evaluation>/data/simulation/experiment2 <results dir>
```
`prepare.py` builds inputs and `jobs.json`; `run.py` runs them (resumable: rerun to finish interrupted jobs);
`analyze.py` writes `summary.csv`/`summary.md` (samples, distinct topologies, topology changes, topology
ESS against the most frequent topology, start/final/modal-topology RF to the truth, share of samples on the
true topology). Standard library Python only.
