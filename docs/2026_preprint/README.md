# Hidden Freezes in Joint Bayesian Phylogenetics (2026 preprint draft)

Draft report on the ReconBench evaluation of Historian and BAli-Phy (MBE/OUP preprint format).

- `manuscript/`: main text with the supplement appended (`reconbench_mbe.tex`/`.pdf`), the `oup-preprint` class, and figures with their plotting scripts (`figs/`).
  Build: `cd manuscript && pdflatex reconbench_mbe.tex && pdflatex reconbench_mbe.tex`.
- `analysis/`: audit scripts and outputs (topology ESS, SPR proposal stats, starting-tree RF, unrooted per-dataset table, rooting check).
- `rerun/`: seeded re-run script and the 12-run seed pilot (script, counter, results).
- `overnight/`: starting-tree and clock-like-data tests; scripts, with summaries in `overnight/results/`.
