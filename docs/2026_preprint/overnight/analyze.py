"""Summarise the overnight runs: tree exploration and tree error for each job.
Usage: python3 analyze.py --out <results dir>   (writes summary.csv and summary.md there)
Standard library only."""
import argparse, csv, glob, json, os, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from topo_lib import parse, leaves, splits

def nrf(a, b):
    return len(a ^ b) / max(len(a) + len(b), 1)

def ess(x):
    """Geyer initial-positive-sequence ESS (as used for topology ESS in the paper)."""
    n = len(x)
    if n < 4: return 1.0
    m = sum(x) / n; d = [v - m for v in x]; v0 = sum(e * e for e in d) / n
    if v0 == 0: return 1.0
    def ac(k): return sum(d[i] * d[i + k] for i in range(n - k)) / (n * v0)
    s, k = 0.0, 0
    while 2 * k + 1 < n:
        p = ac(2 * k) + ac(2 * k + 1)
        if p <= 0: break
        s += p; k += 1
    return n / max(-1 + 2 * s, 1.0)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', required=True); a = ap.parse_args()
    jobs = json.load(open(os.path.join(a.out, 'jobs.json'))); rows = []
    for j in jobs:
        o = os.path.join(a.out, 'runs', j['name'])
        traces = sorted(glob.glob(os.path.join(o, 'trace.log*')))
        T = parse(open(j['truth']).read()); A = leaves(T); ST = splits(T, A)
        row = dict(job=j['name'], dataset=j['dataset'], test=j['test'], start=j['start'])
        if j.get('tree'): row['start_rf'] = round(nrf(splits(parse(open(j['tree']).read()), A), ST), 3)
        if not traces:
            row['status'] = 'no trace'; rows.append(row); continue
        S = [splits(parse(l.split(None, 2)[2]), A) for l in open(traces[-1]) if l.startswith('#=GF NH')]
        if not S:
            row['status'] = 'no samples'; rows.append(row); continue
        if 'start_rf' not in row: row['start_rf'] = round(nrf(S[0], ST), 3)
        top, cnt = Counter(S).most_common(1)[0]
        step = max(1, len(S) // 20000)   # thin very long runs; thinning leaves the ESS unchanged, so it is not rescaled
        row.update(status=open(os.path.join(o, 'done')).read().split('\n')[0] if os.path.exists(os.path.join(o, 'done')) else 'running',
                   samples=len(S), distinct_topologies=len(set(S)),
                   topology_changes=sum(1 for x, y in zip(S, S[1:]) if x != y),
                   topology_ess=round(ess([len(x ^ top) for x in S[::step]]), 1),
                   final_rf=round(nrf(S[-1], ST), 3), modal_topology_rf=round(nrf(top, ST), 3),
                   modal_topology_share=round(cnt / len(S), 3),
                   share_on_true_topology=round(sum(1 for x in S if x == ST) / len(S), 3))
        rows.append(row)
    keys = ['job', 'dataset', 'test', 'start', 'status', 'samples', 'distinct_topologies', 'topology_changes',
            'topology_ess', 'start_rf', 'final_rf', 'modal_topology_rf', 'modal_topology_share', 'share_on_true_topology']
    with open(os.path.join(a.out, 'summary.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, keys, extrasaction='ignore'); w.writeheader(); w.writerows(rows)
    with open(os.path.join(a.out, 'summary.md'), 'w') as f:
        f.write('| ' + ' | '.join(keys) + ' |\n|' + '---|' * len(keys) + '\n')
        for r in rows: f.write('| ' + ' | '.join(str(r.get(k, '')) for k in keys) + ' |\n')
    print(open(os.path.join(a.out, 'summary.md')).read())

if __name__ == '__main__':
    main()
