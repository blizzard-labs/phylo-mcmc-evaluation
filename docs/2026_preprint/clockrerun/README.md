# Clock-like, multi-chain rerun of Experiment 2

Replaces the main comparison with data that match Historian's clock assumption, and adds independent
chains so convergence can be checked between chains.

- **Data.** All 20 Experiment 2 datasets, re-simulated with INDELible on a clock-like (ultrametric)
  version of each true tree (same topology; node heights rescaled so the root height equals the mean
  root-to-tip distance), with the archived substitution and indel parameters. Seeds are fixed
  (`9000 + 10t + s`, the rule used for the six-dataset overnight clock test).
- **Samplers.** Historian (`historian-mod`) and BAli-Phy 4.1 with the Experiment 2 settings: archived
  `lg.json`, 5 gamma categories at the simulated shape, BAli-Phy's archived `-S`/`-I` model strings.
- **Chains.** 4 per tool and dataset, 2 h wall clock each (as in Experiment 2), fixed seeds. Chain 1 uses
  each tool's default start, so it repeats Experiment 2 exactly on the new data. Historian chains 2-4
  start from independent random clock-like trees (Historian otherwise starts every chain from the same
  UPGMA tree, which would make chains agree by construction); BAli-Phy draws its own start per seed.
  160 chains, 12 at a time (one per physical core): about 27 h.
- **Per chain** (10% burn-in): topology ESS (as in the paper), log-likelihood ESS, distinct topologies
  and topology changes, RF of the most frequent and posterior-mean topology to the truth, share of
  samples on the true topology, alignment SP recall/precision/F1 and total-column score (averaged over
  200 saved alignments), wall-clock and CPU time, peak memory.
- **Between chains:** ASDSF and max SDSF (splits >= 0.1), rank-normalised split R-hat for the
  log-likelihood and the topology, agreement of the chains' most frequent topologies.
- **Between tools (20 paired datasets):** Wilcoxon signed-rank per metric with Hodges-Lehmann median
  difference (bootstrap 95% CI), matched-pairs rank-biserial r and Holm adjustment; McNemar exact test for
  true-topology recovery; Fisher exact test linking Historian's frozen chains to BAli-Phy's recovery.

## Running (Windows + WSL)
```
# in WSL (Ubuntu), once
git clone -b <branch> https://github.com/blizzard-labs/phylo-mcmc-evaluation ~/phylo-mcmc-evaluation
bash ~/phylo-mcmc-evaluation/docs/2026_preprint/clockrerun/setup_wsl.sh
# in PowerShell
.\start_task.ps1 -Distro Ubuntu -RepoInWsl /home/<user>/phylo-mcmc-evaluation
```
Outputs go to `~/clockrerun/run` in WSL (`runs/<job>/` with a `done` record per finished chain,
`runner.log`, `progress.json`, `analysis/`). Progress is mirrored to `%USERPROFILE%\src\clockrerun-status`.
Rerunning `run_all.sh` (or the task) resumes: finished chains are kept, interrupted ones restart.
On plain Linux, run `setup_wsl.sh` then `nohup bash run_all.sh &`.
