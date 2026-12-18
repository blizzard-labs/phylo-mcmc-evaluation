"""Compare Historian's log score (the LP field of each saved sample) between the true-tree and
random-tree starts of the starting-tree test (H4), and with the archived Experiment 2 run.
Medians are over the second half of each run.
Usage: python3 compare_starts.py --data <.../experiment2> --out <results dir>   (writes start_scores.csv there)
Standard library only."""
import argparse, csv, json, os, sys, zipfile
from statistics import median
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from topo_lib import parse, leaves, splits
from analyze import nrf

def read(lines, A):
    lp, last = [], None
    for l in lines:
        if isinstance(l, bytes): l = l.decode('utf8', 'replace')
        if l.startswith('#=GF LP'): lp.append(float(l.split()[2]))
        elif l.startswith('#=GF NH'): last = l
    return median(lp[len(lp) // 2:]), splits(parse(last.split(None, 2)[2]), A)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--data', required=True); ap.add_argument('--out', required=True)
    a = ap.parse_args(); rows = []
    for j in json.load(open(os.path.join(a.out, 'jobs.json'))):
        if j['test'] != 'start' or j['start'] != 'true': continue
        d = j['dataset']; t = parse(open(j['truth']).read()); A = leaves(t); ST = splits(t, A)
        run = lambda s: read(open(os.path.join(a.out, 'runs', f'{d}_start-{s}', 'trace.log.1')), A)
        (lt, st), (lr, sr) = run('true'), run('random')
        z = zipfile.ZipFile(os.path.join(a.data, f'SCOPt{d[1]}e2', f'seq_{d[3]}', 'historian.zip'))
        lo, so = read(z.open('historian/trace.log.1'), A)
        rows.append(dict(dataset=d, score_true_start=round(lt, 1), score_random_start=round(lr, 1),
                         random_deficit=round(lt - lr, 1), score_experiment2=round(lo, 1),
                         experiment2_deficit=round(lt - lo, 1), final_rf_true_start=round(nrf(st, ST), 3),
                         final_rf_random_start=round(nrf(sr, ST), 3), final_rf_experiment2=round(nrf(so, ST), 3)))
    with open(os.path.join(a.out, 'start_scores.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
    print(open(os.path.join(a.out, 'start_scores.csv')).read())

if __name__ == '__main__':
    main()
