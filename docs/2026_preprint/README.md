# Hidden Freezes in Joint Bayesian Phylogenetics (2026 preprint draft)

Draft report on the ReconBench evaluation of Historian and BAli-Phy (MBE/OUP preprint format).

- `manuscript/`: main text (`reconbench_mbe.tex`/`.pdf`), supplementary material, the `oup-preprint` class, and figures with their plotting scripts (`figs/`).
  Build: `cd manuscript && pdflatex reconbench_mbe.tex && pdflatex reconbench_mbe.tex` (same for the supplementary file).
- `analysis/`: audit scripts and outputs (topology ESS, SPR proposal stats, starting-tree RF, unrooted per-dataset table, rooting check).
- `rerun/`: seeded re-run script and the 12-run seed pilot (script, counter, results).

Red `[confirm: ...]` flags in the manuscript mark statements awaiting confirmation from Ian Holmes.
