"""Tidy tables from the raw chains of the clock rerun, for the paper's figures and diagnostics.
Writes into --results: inputs/, dataset_sizes.csv, historian_regraft_moves.csv.gz, historian_move_summary.csv,
traces/ and chain_extras.csv (columns: results/README.md). The table of every Historian move goes to
<run dir>/historian_moves_all.csv.gz; it is too big for the repository.
Usage: python3 extract_tables.py --out <run dir> --results <dir> [--workers 8]"""
import argparse, csv, gzip, json, os, re, shutil, time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
import numpy as np
from analyze import topologies, autocorr, baliphy_samples, read_fasta_text, BURN, GAP
from topo_lib import parse, leaves, splits

ANSI = re.compile(r'\x1b\[[0-9;]*m')
DECISION = re.compile(r'\s(\S+(?: \S+)?) move (ACCEPTED|rejected|bypassed) with log\(P_accept\) = +(\S+) ?(.*)$')
STAMP = re.compile(r'started at (\w+ \w+ +\d+ \d+:\d+:\d+ \d+)')

def historian_moves(o):
    """Every decision in order: (type, outcome, dL, dQ, log P, path, last time stamp seen in the log)."""
    rows, ratio, stamp = [], None, None
    for l in open(os.path.join(o, 'historian.log'), errors='replace'):
        l = ANSI.sub('', l)
        if l.startswith('Proposing'): ratio = None
        elif l.startswith('log(L_new/L_old)'): ratio = re.findall(r'= *([^,\s]+)', l)[:3]
        elif 'started at' in l:
            m = STAMP.search(l)
            if m: stamp = m.group(1)
        elif ' move ' in l:
            m = DECISION.search(l)
            if not m: continue
            kind, outcome, p, comment = m.groups()
            path = ''
            if kind == 'Prune-and-regraft' and outcome != 'bypassed':
                path = 'kept' if 'alignment unchanged' in comment else 'resampled'
            dl, dq = ratio[:2] if ratio and outcome != 'bypassed' else ('', '')
            rows.append((kind, outcome, dl, dq, p if outcome != 'bypassed' else '', path, stamp))
    return rows

def strip_gap_columns(rows):
    a = np.array([list(r) for r in rows]); return [''.join(r) for r in a[:, ~np.isin(a, list(GAP)).all(axis=0)]]

def historian_stream(o, names):
    """Trees, log-likelihoods, and whether each sample's leaf alignment differs from the previous one's."""
    trees, lp, diff, cur, prev = [], [], [], {}, None
    for l in open(os.path.join(o, 'trace.log.1'), errors='replace'):
        if l.startswith('# STOCKHOLM'): cur = {}
        elif l.startswith('#=GF NH'): trees.append(l.split(None, 2)[2])
        elif l.startswith('#=GF LP'): lp.append(float(l.split()[2]))
        elif l.startswith('//'):
            raw = [cur.get(n, '') for n in names]
            if prev is not None: diff.append(raw != prev and strip_gap_columns(raw) != strip_gap_columns(prev))
            prev = raw
        elif l[0] not in '#\n':
            k, _, v = l.partition(' ')
            if k in nameset(names): cur[k] = cur.get(k, '') + v.strip()
    return trees, lp, diff

_ns = {}
def nameset(names):
    k = tuple(names)
    if k not in _ns: _ns[k] = set(k)
    return _ns[k]

def baliphy_alignments(o, names):
    out, cur = [], None
    for l in open(os.path.join(o, 'baliphy-1', 'C1.P1.fastas')):
        if l.startswith('iterations'):
            if cur: out.append(cur)
            cur = []
        elif cur is not None: cur.append(l)
    if cur: out.append(cur)
    al = []
    for b in out:
        d = read_fasta_text(b)
        if all(n in d for n in names) and len({len(d[n]) for n in names}) == 1: al.append(strip_gap_columns([d[n] for n in names]))
    return [x != y for x, y in zip(al, al[1:])]

def work(j, ds, out):
    o = os.path.join(out, 'runs', j['name'])
    T = parse(open(ds['truth_tree']).read()); L = leaves(T); ST = splits(T, L); names = sorted(L)
    moves = []
    if j['tool'] == 'historian':
        trees, lp, diff = historian_stream(o, names); moves = historian_moves(o)
    else:
        trees, lp, _ = baliphy_samples(o, set(names), 1); diff = baliphy_alignments(o, names)
    S_all = topologies(trees, L); S = S_all[int(len(S_all) * BURN):]; LP = lp[int(len(lp) * BURN):]
    rho = autocorr(LP); d = diff[int(len(diff) * BURN):]
    ex = dict(dataset=j['dataset'], tool=j['tool'], chain=j['chain'], start=j['start'], samples_after_burnin=len(S),
              loglik_acf_lag1=rho[1], loglik_acf_lag100=rho[100],
              alignment_pairs_compared=len(d), alignment_change_fraction=sum(d) / len(d),
              longest_topology_run=max(len(list(g)) for _, g in groupby(S, key=id)),
              modal_topology_occupancy=Counter(S).most_common(1)[0][1] / len(S),
              topology_transition_fraction=sum(x is not y for x, y in zip(S, S[1:])) / (len(S) - 1))
    trace = None
    if j['dataset'] == 'T2S2' and j['chain'] == 1:
        t0 = time.mktime(time.strptime(json.load(open(os.path.join(o, 'command.json')))['start'], '%Y-%m-%d %H:%M:%S'))
        ids, trace = {}, []
        n = min(len(S_all), len(lp)); step = -(-n // 20000)
        for i in range(n):
            t = ids.setdefault(S_all[i], len(ids) + 1)
            if i % step: continue
            r = dict(sample=i, loglik=lp[i], topology_id=t, is_true=int(S_all[i] == ST))
            if moves and i < len(moves) and moves[i][6]: r['seconds'] = int(time.mktime(time.strptime(moves[i][6])) - t0)
            trace.append(r)
    check = dict(samples=len(S_all), moves=len(moves), topo_changes=sum(x is not y for x, y in zip(S_all, S_all[1:])),
                 regraft_accepted=sum(m[0] == 'Prune-and-regraft' and m[1] == 'ACCEPTED' for m in moves))
    return ex, [m[:6] for m in moves], trace, check

def write(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys); w.writeheader()
        for r in rows: w.writerow({k: round(v, 6) if isinstance(v, float) else v for k, v in r.items()})

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', required=True); ap.add_argument('--results', required=True)
    ap.add_argument('--workers', type=int, default=8); a = ap.parse_args()
    R = a.results; os.makedirs(os.path.join(R, 'traces'), exist_ok=True)
    jobs = json.load(open(os.path.join(a.out, 'jobs.json'))); D = {d['dataset']: d for d in json.load(open(os.path.join(a.out, 'datasets.json')))}
    sizes = []
    for n, d in sorted(D.items()):
        I = os.path.join(R, 'inputs', n); os.makedirs(I, exist_ok=True)
        for f in ('sequences.fasta', 'alignment.fasta', 'guide.tree'): shutil.copy(os.path.join(a.out, 'clock_data', n, f), I)
        al = read_fasta_text(open(os.path.join(I, 'alignment.fasta'))); sq = read_fasta_text(open(os.path.join(I, 'sequences.fasta')))
        sizes.append(dict(dataset=n, n_seqs=len(sq), true_columns=len(strip_gap_columns(list(al.values()))[0]), mean_seq_length=float(np.mean([len(s) for s in sq.values()]))))
    write(os.path.join(R, 'dataset_sizes.csv'), sizes)
    modal = {(r['dataset'], r['tool'], r['chain']): float(r['modal_share']) for r in csv.DictReader(open(os.path.join(R, 'chains.csv')))}
    extras, summ, spr, bad = [], [], [], []
    H = ['dataset', 'chain', 'move_type', 'accepted', 'outcome', 'log_L_ratio', 'log_Q_ratio', 'log_P_accept', 'path']
    gz = lambda p: gzip.open(p, 'wt', newline='', compresslevel=9)
    with gz(os.path.join(a.out, 'historian_moves_all.csv.gz')) as fa, gz(os.path.join(R, 'historian_regraft_moves.csv.gz')) as fs, ProcessPoolExecutor(a.workers) as ex:
        wa, ws = csv.writer(fa), csv.writer(fs); wa.writerow(H); ws.writerow(H)
        for j, (e, moves, trace, c) in zip(jobs, ex.map(work, jobs, [D[j['dataset']] for j in jobs], [a.out] * len(jobs))):
            extras.append(e)
            if abs(e['modal_topology_occupancy'] - modal[(j['dataset'], j['tool'], str(j['chain']))]) > 2e-6: bad.append((j['name'], 'modal share differs from chains.csv'))
            if trace: write(os.path.join(R, 'traces', f"{j['dataset']}_{j['tool']}_chain{j['chain']}.csv"), trace)
            if j['tool'] != 'historian': continue
            if abs(c['moves'] - c['samples']) > 2 or c['topo_changes'] > c['regraft_accepted']: bad.append((j['name'], c))
            for k, o, dl, dq, p, path in moves:
                row = [j['dataset'], j['chain'], k, int(o == 'ACCEPTED'), o, dl, dq, p, path]; wa.writerow(row)
                if k == 'Prune-and-regraft': ws.writerow(row); spr.append((j['dataset'], j['chain'], path, o, dl, dq))
            for k, path in sorted({(m[0], m[5]) for m in moves}):
                m = [x for x in moves if x[0] == k and x[5] == path]; dec = [x for x in m if x[1] != 'bypassed']
                summ.append(dict(dataset=j['dataset'], chain=j['chain'], move_type=k, path=path, proposed=len(m), bypassed=len(m) - len(dec), decided=len(dec),
                                 accepted=sum(x[1] == 'ACCEPTED' for x in dec), median_log_L_ratio=float(np.median([float(x[2]) for x in dec])) if dec else '',
                                 median_log_Q_ratio=float(np.median([float(x[3]) for x in dec])) if dec else ''))
            print('done', j['name'], flush=True)
    write(os.path.join(R, 'chain_extras.csv'), extras); write(os.path.join(R, 'historian_move_summary.csv'), summ)
    print('CHECK FAILURES', bad)
    for lab, sel in (('chain 1', lambda r: r[1] == 1), ('all chains', lambda r: True)):
        x = [r for r in spr if sel(r)]; print(lab, 'regraft proposals', len(x), 'bypassed', sum(r[3] == 'bypassed' for r in x))
        for p in ('kept', 'resampled'):
            y = [r for r in x if r[2] == p]; l = np.array([float(r[4]) for r in y]); k = sum(r[3] == 'ACCEPTED' for r in y)
            print(f'  {p}: decided {len(y)}, accepted {k} ({100 * k / len(y):.3f}%), median dL {np.median(l):.2f}')
        print('  no kept-path proposal:', sorted(set(D) - {r[0] for r in x if r[2] == 'kept'}))
        ty = [s for s in summ if lab == 'all chains' or s['chain'] == 1]
        for k in sorted({s['move_type'] for s in ty}):
            d, ac, b = (sum(s[c] for s in ty if s['move_type'] == k) for c in ('decided', 'accepted', 'bypassed')); print(f'  {k}: decided {d}, accepted {ac} ({100 * ac / d:.2f}%), bypassed {b}')
    for t in ('historian', 'baliphy'):
        e = [r for r in extras if r['tool'] == t]
        print(t, {c: round(float(np.median([r[c] for r in e])), 5) for c in list(e[0])[5:]})

if __name__ == '__main__': main()
