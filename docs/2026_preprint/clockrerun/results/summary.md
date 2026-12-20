# Clock-like rerun: 20 paired datasets

Chains finished: historian: 80, baliphy: 80

| metric | median H | median B | B better | ties | H better | HL (B-H) [95% CI] | rank-biserial r | p | p (Holm) |
|---|---|---|---|---|---|---|---|---|---|
| Topology ESS (median over chains, log10) | 0.5986 | 3.72 | 19 | 0 | 1 | 2.91 [2.67, 3.16] | 0.99 | 3.8e-06 | 3.4e-05 |
| Topology ESS per hour (median over chains, log10) | 0.2974 | 3.419 | 19 | 0 | 1 | 2.91 [2.68, 3.16] | 0.99 | 3.8e-06 | 3.4e-05 |
| Log-likelihood ESS (median over chains, log10) | 0.9374 | 3.779 | 20 | 0 | 0 | 2.21 [1.93, 2.54] | 1.00 | 1.9e-06 | 2.7e-05 |
| Distinct topologies per hour (median over chains, log10) | 0.9997 | 1.717 | 20 | 0 | 0 | 0.841 [0.617, 1.12] | 1.00 | 1.9e-06 | 2.7e-05 |
| ASDSF between chains | 0.2971 | 0.002247 | 20 | 0 | 0 | -0.283 [-0.357, -0.206] | -1.00 | 1.9e-06 | 2.7e-05 |
| R-hat, log-likelihood (capped at 10) | 2.52 | 1 | 20 | 0 | 0 | -1.46 [-1.77, -1.15] | -1.00 | 1.9e-06 | 2.7e-05 |
| R-hat, topology (capped at 10) | 3.025 | 1 | 20 | 0 | 0 | -2.85 [-4.94, -1.38] | -1.00 | 1.9e-06 | 2.7e-05 |
| RF of most frequent topology, pooled chains | 0.2679 | 0.1429 | 12 | 6 | 2 | -0.0909 [-0.182, -0.0177] | -0.67 | 0.028 | 0.038 |
| Posterior-mean RF, pooled chains | 0.6072 | 0.2073 | 16 | 0 | 4 | -0.347 [-0.471, -0.172] | -0.90 | 8.2e-05 | 0.00057 |
| RF of most frequent topology, chain 1 (default start) | 0.25 | 0.1597 | 11 | 7 | 2 | -0.0817 [-0.15, -0.0328] | -0.93 | 0.003 | 0.012 |
| SP recall (median over chains) | 0.9732 | 0.9767 | 14 | 0 | 6 | 0.0104 [0.000907, 0.0219] | 0.59 | 0.019 | 0.038 |
| SP precision (median over chains) | 0.9784 | 0.9827 | 16 | 0 | 4 | 0.00864 [0.00313, 0.0173] | 0.88 | 0.00017 | 0.00084 |
| SP F1 (median over chains) | 0.9758 | 0.9796 | 15 | 0 | 5 | 0.0106 [0.00285, 0.0199] | 0.71 | 0.0037 | 0.012 |
| Total-column score (median over chains) | 0.7957 | 0.8847 | 17 | 0 | 3 | 0.112 [0.0558, 0.168] | 0.90 | 8.2e-05 | 0.00057 |

True topology is the pooled most frequent topology: Historian 3/20, BAli-Phy 7/20; McNemar exact p = 0.22 (5 BAli-Phy only, 1 Historian only).

Datasets where Historian's default-start chain froze vs BAli-Phy recovering the true tree: [[6, 3], [1, 10]]; Fisher exact p = 0.017.

historian: ASDSF < 0.01 on 0/20, < 0.05 on 1/20; R-hat(logL) < 1.01 on 0/20; chains share modal topology on 0/20; frozen chains 12/80.

baliphy: ASDSF < 0.01 on 20/20, < 0.05 on 20/20; R-hat(logL) < 1.01 on 19/20; chains share modal topology on 11/20; frozen chains 0/80.

