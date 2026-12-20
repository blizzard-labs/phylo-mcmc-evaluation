# Clock rerun results (160 chains: 20 datasets, 2 tools, 4 chains)

Written by `analyze.py`: `summary.md`, `tests.csv`, `datasets.csv`, `between_chains.csv`, `chains.csv`.
Run records: `jobs.json`, `datasets.json`, `runs_done.csv`.

Written by `extract_tables.py` from the raw chains:
- `inputs/<dataset>/`: simulated sequences, true leaf alignment, clock-like true tree. `dataset_sizes.csv`: their sizes.
- `historian_regraft_moves.csv.gz`: every prune-and-regraft move of all 80 Historian chains. `path` is `kept`
  (alignment kept: the five affected sequences share an ungapped sub-alignment) or `resampled`. `log_L_ratio` is
  new over old, `log_Q_ratio` reverse over forward proposal. Bypassed moves (nothing to propose) have no ratios.
- `historian_move_summary.csv`: counts and medians per chain for every move type. `decided` excludes bypassed
  moves; for the alignment moves, bypassed means the resampled alignment was unchanged. The table of every move of
  every type (47 MB) is not in the repository; `extract_tables.py` writes it to the run folder.
- `traces/`: T2S2, chain 1 of each tool. `topology_id` numbers unrooted topologies by first appearance.
  `seconds` (Historian) is the last time stamp in the log, to 1 s; BAli-Phy logs no time per iteration.
- `chain_extras.csv`: all values after 10% burn-in. `alignment_change_fraction` compares consecutive saved leaf
  alignments after dropping all-gap columns (reordered but equivalent gap columns count as a change). Historian saves
  one after every move and BAli-Phy one every 10 iterations, so it is not comparable between tools.
  `longest_topology_run` is in saved samples.
