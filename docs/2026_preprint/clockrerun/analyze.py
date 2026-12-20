"""Score the clock-like multi-chain rerun: per chain, between chains, and between tools.

Per chain (first 10% discarded as burn-in): saved samples, distinct unrooted topologies, topology changes,
topology ESS (Geyer ESS of each sample's RF distance to the chain's most frequent topology, as in the paper),
log-likelihood ESS, RF distance of the chain's most frequent topology to the truth, posterior-mean RF,
share of samples on the true topology, and alignment accuracy (sum-of-pairs recall, precision, F1 and
total-column score, averaged over up to --align-samples evenly spaced saved alignments).

Between chains (per tool and dataset): average and maximum standard deviation of split frequencies
(ASDSF over splits with frequency >= 0.1 in some chain, as in MrBayes), rank-normalised split R-hat
(Vehtari et al. 2021) of the log-likelihood and of the RF distance to the pooled most frequent topology,
and whether all chains share the same most frequent topology.

Between tools (20 datasets, paired): two-sided Wilcoxon signed-rank test per metric, with the
Hodges-Lehmann median difference and a bootstrap 95% interval, the matched-pairs rank-biserial
correlation as effect size, win/tie/loss counts, and Holm-adjusted p-values across the metric family.
Plus McNemar's exact test for recovering the true topology, and Fisher's exact test linking Historian's
frozen chains to BAli-Phy's recovery of the true tree (as in the paper).

Usage: python3 analyze.py --out <run dir>   (writes chains.csv, between_chains.csv, datasets.csv,
       tests.csv and summary.md into <run dir>/analysis). Needs numpy and scipy."""
import argparse, csv, glob, json, os, re, sys
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'overnight'))
sys.setrecursionlimit(100000)
from topo_lib import parse, leaves, splits

BURN = 0.10
GAP = set('-.')

def nrf(a, b): return len(a ^ b) / max(len(a) + len(b), 1)

# ---------------- MCMC diagnostics ----------------
def autocorr(x):
    x = np.asarray(x, float); n = len(x); x = x - x.mean()
    f = np.fft.rfft(x, 2 * n); ac = np.fft.irfft(f * np.conj(f))[:n]
    return ac / ac[0] if ac[0] > 0 else None

def ess(x):
    """Geyer initial-positive-sequence ESS; a constant series has ESS 1."""
    n = len(x)
    if n < 4: return float(n)
    rho = autocorr(x)
    if rho is None: return 1.0
    s, k = 0.0, 0
    while 2 * k + 1 < n:
        p = rho[2 * k] + rho[2 * k + 1]
        if p <= 0: break
        s += p; k += 1
    return float(n / max(-1 + 2 * s, 1.0))

def split_rhat(chains):
    """Rank-normalised split R-hat (Vehtari et al. 2021, max of bulk and folded). nan if undefined."""
    n = min(len(c) for c in chains) // 2 * 2
    if n < 8: return float('nan')
    halves = []
    for c in chains:
        c = np.asarray(c[-n:], float); halves += [c[:n // 2], c[n // 2:]]
    def rhat(h):
        h = np.array(h); m, nn = h.shape
        if np.ptp(h) == 0: return 1.0 if len(set(h.ravel())) == 1 else float('inf')
        W = h.var(axis=1, ddof=1).mean(); B = nn * h.mean(axis=1).var(ddof=1)
        if W <= 1e-12 * h.var(): return float('inf')   # every chain constant (up to rounding), but not equal
        return float(np.sqrt(((nn - 1) / nn * W + B / nn) / W))
    def z(h):
        r = stats.rankdata(np.ravel(h)).reshape(np.shape(h))
        return stats.norm.ppf((r - 0.375) / (r.size + 0.25))
    h = np.array(halves)
    return max(rhat(z(h)), rhat(z(np.abs(h - np.median(h)))))

# ---------------- reading samples ----------------
def read_fasta_text(lines):
    seqs, name = {}, None
    for l in lines:
        l = l.strip()
        if l.startswith('>'): name = l[1:].split()[0]; seqs[name] = []
        elif name and l: seqs[name].append(l)
    return {k: ''.join(v) for k, v in seqs.items()}

def historian_samples(o, names, n_align):
    tr = sorted(glob.glob(os.path.join(o, 'trace.log*')))
    if not tr: return None
    path = tr[-1]
    total = sum(1 for l in open(path, errors='replace') if l.startswith('#=GF NH'))
    keep = set(np.linspace(int(total * BURN), total - 1, min(n_align, total)).astype(int)) if total else set()
    trees, lp, alns, i, cur = [], [], [], -1, None
    for l in open(path, errors='replace'):
        if l.startswith('# STOCKHOLM'): i += 1; cur = {} if i in keep else None
        elif l.startswith('#=GF NH'): trees.append(l.split(None, 2)[2])
        elif l.startswith('#=GF LP'): lp.append(float(l.split()[2]))
        elif l.startswith('//'):
            if cur: alns.append(cur)
            cur = None
        elif cur is not None and l.strip() and not l.startswith('#'):
            k, v = l.split(None, 1)
            if k in names: cur[k] = cur.get(k, '') + v.strip()
    return trees, lp, alns

def baliphy_samples(o, names, n_align):
    d = sorted(glob.glob(os.path.join(o, 'baliphy-*')))
    if not d: return None
    d = d[-1]
    trees = [l.strip() for l in open(os.path.join(d, 'C1.trees')) if l.strip()]
    rows = list(csv.DictReader(open(os.path.join(d, 'C1.log')), delimiter='\t'))
    lp = [float(r['likelihood']) for r in rows][:len(trees)]
    blocks, cur = [], None
    for l in open(os.path.join(d, 'C1.P1.fastas')):
        if l.startswith('iterations'):
            if cur is not None: blocks.append(cur)
            cur = []
        elif cur is not None: cur.append(l)
    if cur: blocks.append(cur)
    keep = np.unique(np.linspace(int(len(blocks) * BURN), len(blocks) - 1, min(n_align, len(blocks))).astype(int)) if blocks else []
    alns = [{k: v for k, v in read_fasta_text(blocks[i]).items() if k in names} for i in keep]
    return trees, lp, alns

def topologies(trees, L):
    """Split set of every sampled tree. Equal topologies share one object: with millions of samples,
    separate copies need far more memory than a desktop has."""
    by_string, shared, out = {}, {}, []
    for t in trees:
        k = re.sub(r':[^,()]+', '', t)            # branch lengths do not matter
        x = by_string.get(k)
        if x is None:
            x = splits(parse(t), L); x = by_string[k] = shared.setdefault(x, x)
        out.append(x)
    return out

# ---------------- alignment accuracy ----------------
def residue_columns(aln, names):
    """For each sequence, the column index of each residue."""
    return {n: np.array([c for c, ch in enumerate(aln[n]) if ch not in GAP]) for n in names}

def align_scores(est, true, names):
    tc, ec = residue_columns(true, names), residue_columns(est, names)
    if any(len(tc[n]) != len(ec[n]) for n in names): return None   # sequences differ: not comparable
    # residue -> index in its sequence, keyed by true column
    hits = true_pairs = est_pairs = 0
    tcol = {n: tc[n] for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            # true homologous pairs: residues of a and b in the same true column
            _, ia, ib = np.intersect1d(tcol[a], tcol[b], return_indices=True)
            true_pairs += len(ia)
            hits += int(np.sum(ec[a][ia] == ec[b][ib]))
            est_pairs += len(np.intersect1d(ec[a], ec[b]))
    def columns(cols):
        out = {}
        for n in names:
            for r, c in enumerate(cols[n]): out.setdefault(c, set()).add((n, r))
        return set(frozenset(v) for v in out.values() if len(v) > 1)
    T, E = columns(tc), columns(ec)
    rec = hits / true_pairs if true_pairs else float('nan'); prec = hits / est_pairs if est_pairs else float('nan')
    return dict(sp_recall=rec, sp_precision=prec, sp_f1=2 * rec * prec / (rec + prec) if rec + prec else 0.0,
                tc=len(T & E) / len(T) if T else float('nan'))

# ---------------- main ----------------
def score_chain(j, ds, a):
    """Per-chain metrics: (row, topologies after burn-in, log-likelihoods after burn-in)."""
    o = os.path.join(a.out, 'runs', j['name'])
    T = parse(open(ds['truth_tree']).read()); L = leaves(T); ST = splits(T, L); names = sorted(L)
    row = dict(dataset=j['dataset'], tool=j['tool'], chain=j['chain'], start=j['start'])
    done = os.path.join(o, 'done')
    if not os.path.exists(done): row['status'] = 'not finished'; return row, None, None
    rec = json.load(open(done)); row.update(status=rec['status'], hours=rec['wall_s'] / 3600, cpu_hours=rec['cpu_s'] / 3600)
    got = (historian_samples if j['tool'] == 'historian' else baliphy_samples)(o, set(names), a.align_samples)
    if not got or not got[0]: row['status'] += '; no samples'; return row, None, None
    trees, lp, alns = got
    S_all = topologies(trees, L)
    b = int(len(S_all) * BURN); S = S_all[b:]; LP = lp[int(len(lp) * BURN):]
    top, cnt = Counter(S).most_common(1)[0]
    step = max(1, len(S) // 20000)
    acc = [x for x in (align_scores(e, read_fasta_text(open(ds['truth_alignment'])), names) for e in alns) if x]
    row.update(samples=len(S_all), samples_after_burnin=len(S), distinct_topologies=len(set(S_all)),
               topology_changes=sum(1 for x, y in zip(S_all, S_all[1:]) if x != y),
               topology_ess=ess([len(x ^ top) for x in S[::step]]),
               loglik_ess=ess(LP[::max(1, len(LP) // 20000)]) if len(LP) > 3 else float('nan'),
               start_rf=nrf(S_all[0], ST), modal_rf=nrf(top, ST), modal_share=cnt / len(S),
               mean_rf=float(np.mean([nrf(x, ST) for x in S])),
               p_true_topology=sum(1 for x in S if x == ST) / len(S),
               frozen=int(len(set(S_all)) == 1), aligned_samples_scored=len(acc),
               **{k: float(np.mean([x[k] for x in acc])) if acc else float('nan')
                  for k in ('sp_recall', 'sp_precision', 'sp_f1', 'tc')})
    row['topology_ess_per_hour'] = row['topology_ess'] / row['hours']
    row['distinct_topologies_per_hour'] = row['distinct_topologies'] / row['hours']
    return row, S, LP

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', required=True)
    ap.add_argument('--align-samples', type=int, default=200)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--boot', type=int, default=10000)
    a = ap.parse_args()
    A_DIR = os.path.join(a.out, 'analysis'); os.makedirs(A_DIR, exist_ok=True)
    jobs = json.load(open(os.path.join(a.out, 'jobs.json')))
    datasets = {d['dataset']: d for d in json.load(open(os.path.join(a.out, 'datasets.json')))}
    chain_rows, lp_sets, chain_samples, shared = [], {}, {}, {}
    with ProcessPoolExecutor(a.workers) as ex:
        for j, (row, S, LP) in zip(jobs, ex.map(score_chain, jobs, [datasets[j['dataset']] for j in jobs], [a] * len(jobs))):
            chain_rows.append(row)
            if S is None: continue
            key = (j['dataset'], j['tool'])
            chain_samples.setdefault(key, []).append([shared.setdefault(x, x) for x in S]); lp_sets.setdefault(key, []).append(LP)
            print(f"scored {j['name']}", file=sys.stderr, flush=True)
    # ---- between chains
    between = []
    for (d, tool), chains in sorted(chain_samples.items()):
        ds = datasets[d]; T = parse(open(ds['truth_tree']).read()); L = leaves(T); ST = splits(T, L)
        freqs = []
        for S in chains:
            c = Counter(sp for x in S for sp in x); freqs.append({k: v / len(S) for k, v in c.items()})
        allsp = set().union(*freqs)
        sds = [np.std([f.get(sp, 0.0) for f in freqs], ddof=1) for sp in allsp if max(f.get(sp, 0.0) for f in freqs) >= 0.1] if len(chains) > 1 else []
        pooled_top = Counter(x for S in chains for x in S).most_common(1)[0][0]
        modes = [Counter(S).most_common(1)[0][0] for S in chains]
        pooled = [x for S in chains for x in S]
        between.append(dict(dataset=d, tool=tool, chains=len(chains),
                            asdsf=float(np.mean(sds)) if sds else 0.0, max_sdsf=float(np.max(sds)) if sds else 0.0,
                            rhat_loglik=split_rhat(lp_sets[(d, tool)]) if len(chains) > 1 else float('nan'),
                            rhat_topology=split_rhat([[len(x ^ pooled_top) for x in S] for S in chains]) if len(chains) > 1 else float('nan'),
                            chains_agree_on_modal_topology=int(len(set(modes)) == 1),
                            pooled_modal_rf=nrf(pooled_top, ST), pooled_mean_rf=float(np.mean([nrf(x, ST) for x in pooled])),
                            pooled_p_true_topology=sum(1 for x in pooled if x == ST) / len(pooled),
                            pooled_true_topology_is_modal=int(pooled_top == ST)))
    write_csv(os.path.join(A_DIR, 'chains.csv'), chain_rows)
    write_csv(os.path.join(A_DIR, 'between_chains.csv'), between)
    # ---- per-dataset values per tool: chain 1 alone, and the median over chains / pooled chains
    per = {}
    for r in chain_rows:
        if 'samples' not in r: continue
        per.setdefault((r['dataset'], r['tool']), []).append(r)
    bt = {(r['dataset'], r['tool']): r for r in between}
    dsrows = []
    CHAIN_METRICS = ['topology_ess', 'topology_ess_per_hour', 'loglik_ess', 'distinct_topologies_per_hour',
                     'modal_rf', 'mean_rf', 'sp_recall', 'sp_precision', 'sp_f1', 'tc', 'samples']
    for (d, tool), rs in sorted(per.items()):
        row = dict(dataset=d, tool=tool, chains_finished=len(rs))
        c1 = [r for r in rs if r['chain'] == 1]
        for m in CHAIN_METRICS:
            row[m + '_chain1'] = c1[0][m] if c1 else float('nan')
            row[m + '_median_chains'] = float(np.median([r[m] for r in rs]))
        row['frozen_chains'] = sum(r['frozen'] for r in rs)
        row['frozen_chain1'] = c1[0]['frozen'] if c1 else 0
        row.update({k: v for k, v in bt.get((d, tool), {}).items() if k not in ('dataset', 'tool')})
        dsrows.append(row)
    write_csv(os.path.join(A_DIR, 'datasets.csv'), dsrows)
    # ---- paired tests between tools
    D = {(r['dataset'], r['tool']): r for r in dsrows}
    names_ds = sorted({r['dataset'] for r in dsrows})
    paired = [d for d in names_ds if (d, 'historian') in D and (d, 'baliphy') in D]
    # metric, column, transform, higher_is_better
    cap10 = lambda x: np.minimum(x, 10)   # chains stuck on different values have infinite R-hat; keep them as worst
    family = [('Topology ESS (median over chains, log10)', 'topology_ess_median_chains', np.log10, True),
              ('Topology ESS per hour (median over chains, log10)', 'topology_ess_per_hour_median_chains', np.log10, True),
              ('Log-likelihood ESS (median over chains, log10)', 'loglik_ess_median_chains', np.log10, True),
              ('Distinct topologies per hour (median over chains, log10)', 'distinct_topologies_per_hour_median_chains', np.log10, True),
              ('ASDSF between chains', 'asdsf', None, False),
              ('R-hat, log-likelihood (capped at 10)', 'rhat_loglik', cap10, False),
              ('R-hat, topology (capped at 10)', 'rhat_topology', cap10, False),
              ('RF of most frequent topology, pooled chains', 'pooled_modal_rf', None, False),
              ('Posterior-mean RF, pooled chains', 'pooled_mean_rf', None, False),
              ('RF of most frequent topology, chain 1 (default start)', 'modal_rf_chain1', None, False),
              ('SP recall (median over chains)', 'sp_recall_median_chains', None, True),
              ('SP precision (median over chains)', 'sp_precision_median_chains', None, True),
              ('SP F1 (median over chains)', 'sp_f1_median_chains', None, True),
              ('Total-column score (median over chains)', 'tc_median_chains', None, True)]
    rng = np.random.default_rng(20261218); tests = []
    for label, col, tf, hib in family:
        h = np.array([D[(d, 'historian')].get(col, np.nan) for d in paired], float)
        bb = np.array([D[(d, 'baliphy')].get(col, np.nan) for d in paired], float)
        if tf is not None: h, bb = tf(np.maximum(h, 1e-12)), tf(np.maximum(bb, 1e-12))
        ok = np.isfinite(h) & np.isfinite(bb); diff = (bb - h)[ok]   # positive: BAli-Phy higher
        row = dict(metric=label, column=col, n=int(ok.sum()), higher_is_better=hib,
                   median_historian=float(np.median(h[ok])) if ok.any() else np.nan,
                   median_baliphy=float(np.median(bb[ok])) if ok.any() else np.nan)
        nz = diff[diff != 0]
        row.update(baliphy_better=int(np.sum(diff > 0) if hib else np.sum(diff < 0)),
                   ties=int(np.sum(diff == 0)), historian_better=int(np.sum(diff < 0) if hib else np.sum(diff > 0)))
        if len(nz) >= 1:
            res = stats.wilcoxon(diff, zero_method='wilcox', alternative='two-sided')
            r = stats.rankdata(np.abs(nz)); rb = (r[nz > 0].sum() - r[nz < 0].sum()) / r.sum()
            walsh = lambda x: np.median((x[:, None] + x[None, :])[np.triu_indices(len(x))]) / 2   # pairwise means
            hl = walsh(diff); boots = [walsh(rng.choice(diff, len(diff))) for _ in range(min(a.boot, 2000 if len(diff) > 40 else a.boot))]
            row.update(wilcoxon_W=float(res.statistic), p=float(res.pvalue), rank_biserial=float(rb),
                       hodges_lehmann_baliphy_minus_historian=float(hl),
                       hl_ci_low=float(np.percentile(boots, 2.5)), hl_ci_high=float(np.percentile(boots, 97.5)))
        else:
            row.update(p=1.0, rank_biserial=0.0, hodges_lehmann_baliphy_minus_historian=0.0)
        tests.append(row)
    ps = [t['p'] for t in tests]; order = np.argsort(ps); m = len(ps); adj = [0.0] * m; run = 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (m - k) * ps[i])); adj[i] = run
    for t, p in zip(tests, adj): t['p_holm'] = p
    # McNemar (exact) on recovering the true topology as the pooled most frequent topology
    hr = [bt.get((d, 'historian'), {}).get('pooled_true_topology_is_modal', 0) for d in paired]
    br = [bt.get((d, 'baliphy'), {}).get('pooled_true_topology_is_modal', 0) for d in paired]
    b01 = sum(1 for x, y in zip(hr, br) if not x and y); b10 = sum(1 for x, y in zip(hr, br) if x and not y)
    mcn = stats.binomtest(b01, b01 + b10, 0.5).pvalue if b01 + b10 else 1.0
    # Fisher: Historian chain 1 (default start, as in the paper) frozen vs BAli-Phy recovering the true tree
    fz = [D[(d, 'historian')].get('frozen_chain1', 0) > 0 for d in paired]
    tab = [[sum(1 for f, y in zip(fz, br) if f and y), sum(1 for f, y in zip(fz, br) if f and not y)],
           [sum(1 for f, y in zip(fz, br) if not f and y), sum(1 for f, y in zip(fz, br) if not f and not y)]]
    fisher = stats.fisher_exact(tab).pvalue
    write_csv(os.path.join(A_DIR, 'tests.csv'), tests)
    with open(os.path.join(A_DIR, 'summary.md'), 'w') as f:
        f.write(f'# Clock-like rerun: {len(paired)} paired datasets\n\n')
        f.write('Chains finished: ' + ', '.join(f"{t}: {sum(1 for r in chain_rows if r['tool']==t and 'samples' in r)}" for t in ('historian', 'baliphy')) + '\n\n')
        f.write('| metric | median H | median B | B better | ties | H better | HL (B-H) [95% CI] | rank-biserial r | p | p (Holm) |\n|---|---|---|---|---|---|---|---|---|---|\n')
        for t in tests:
            f.write(f"| {t['metric']} | {t['median_historian']:.4g} | {t['median_baliphy']:.4g} | {t['baliphy_better']} | {t['ties']} | {t['historian_better']} | "
                    f"{t['hodges_lehmann_baliphy_minus_historian']:.3g} [{t.get('hl_ci_low', float('nan')):.3g}, {t.get('hl_ci_high', float('nan')):.3g}] | "
                    f"{t['rank_biserial']:.2f} | {t['p']:.2g} | {t['p_holm']:.2g} |\n")
        f.write(f'\nTrue topology is the pooled most frequent topology: Historian {sum(hr)}/{len(hr)}, BAli-Phy {sum(br)}/{len(br)}; '
                f'McNemar exact p = {mcn:.2g} ({b01} BAli-Phy only, {b10} Historian only).\n\n')
        f.write(f'Datasets where Historian\'s default-start chain froze vs BAli-Phy recovering the true tree: {tab}; Fisher exact p = {fisher:.2g}.\n\n')
        for tool in ('historian', 'baliphy'):
            rs = [r for r in between if r['tool'] == tool]
            if rs:
                f.write(f"{tool}: ASDSF < 0.01 on {sum(r['asdsf'] < 0.01 for r in rs)}/{len(rs)}, < 0.05 on {sum(r['asdsf'] < 0.05 for r in rs)}/{len(rs)}; "
                        f"R-hat(logL) < 1.01 on {sum(r['rhat_loglik'] < 1.01 for r in rs)}/{len(rs)}; chains share modal topology on "
                        f"{sum(r['chains_agree_on_modal_topology'] for r in rs)}/{len(rs)}; frozen chains "
                        f"{sum(r.get('frozen', 0) for r in chain_rows if r['tool'] == tool)}/{sum(1 for r in chain_rows if r['tool'] == tool and 'samples' in r)}.\n\n")
    print(open(os.path.join(A_DIR, 'summary.md')).read())

def write_csv(path, rows):
    if not rows: open(path, 'w').close(); return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader()
        for r in rows: w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})

if __name__ == '__main__':
    main()
