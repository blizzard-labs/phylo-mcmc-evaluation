"""Prepare the clock-like, multi-chain rerun of Experiment 2 (all 20 datasets, both tools).

For each dataset: re-simulate with INDELible on a clock-like (ultrametric) version of its true tree,
with the archived substitution and indel parameters; then write one job per tool and chain.
Chain 1 of each tool uses that tool's default start, exactly as in Experiment 2 (Historian: its UPGMA
tree; BAli-Phy: its own starting tree). Historian chains 2..C start from independent random clock-like
trees, so the chains start apart and between-chain agreement means something. BAli-Phy chains differ by
seed; BAli-Phy already starts each chain from its own tree.

Usage: python3 prepare.py --data <repo on 2025-summer-evaluation>/data/simulation/experiment2 \
                          --out <run dir> --indelible <INDELible binary> [--chains 4]
Standard library only."""
import argparse, json, os, re, shutil, subprocess, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'overnight'))
from tree_utils import parse_newick, to_newick, make_ultrametric, random_ultrametric, is_ultrametric
import importlib.util as _u
_spec = _u.spec_from_file_location('overnight_prepare', os.path.join(HERE, '..', 'overnight', 'prepare.py'))
_op = _u.module_from_spec(_spec); _spec.loader.exec_module(_op)
read_fasta, write_fasta, read_phylip_relaxed, extract = _op.read_fasta, _op.write_fasta, _op.read_phylip_relaxed, _op.extract

DATASETS = [(t, s) for t in (1, 2, 3, 4) for s in (1, 2, 3, 4, 5)]

def plain_decimals(newick):
    """INDELible rejects branch lengths in scientific notation (e.g. 4.4e-05) or without a decimal point."""
    return re.sub(r':([0-9.eE+-]+)', lambda m: f':{float(m.group(1)):.12f}', newick)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--indelible', required=True); ap.add_argument('--chains', type=int, default=4)
    a = ap.parse_args()
    out = os.path.abspath(a.out); os.makedirs(out, exist_ok=True)
    jobs, datasets = [], []
    for t, s in DATASETS:
        ds = f'T{t}S{s}'
        D = os.path.join(a.data, f'SCOPt{t}e2', f'seq_{s}')
        W = os.path.join(out, 'inputs', ds); os.makedirs(W, exist_ok=True)
        extract(os.path.join(D, 'historian.zip'), r'lg\.json$', os.path.join(W, 'lg.json'))
        extract(os.path.join(D, 'baliphy-1.zip'), r'C1\.run\.json$', os.path.join(W, 'archived_baliphy.run.json'))
        cmd = json.load(open(os.path.join(W, 'archived_baliphy.run.json')))['command']
        smodel, imodel = cmd[cmd.index('-S') + 1], cmd[cmd.index('-I') + 1]
        control = open(os.path.join(D, 'control_files', 'control.txt')).read()
        shape = float(re.search(r'\[rates\]\s+\S+\s+(\S+)', control).group(1))
        alpha = float(re.search(r'alpha=\s*([0-9.eE+-]+)', smodel).group(1))
        assert abs(alpha - shape) < 1e-9 * shape, f'{ds}: BAli-Phy gamma shape {alpha} != simulated {shape}'
        true = parse_newick(open(os.path.join(D, 'guide.tree')).read())
        names = sorted(l.name for l in true.leaves())
        clock, height = make_ultrametric(true)
        assert is_ultrametric(clock)
        # Re-simulate on the clock-like tree. Same seed rule as the overnight clock test.
        C = os.path.join(out, 'clock_data', ds); os.makedirs(C, exist_ok=True)
        if not os.path.exists(os.path.join(C, 'sequences.fasta')):
            ctl = re.sub(r'\[TREE\]\s+treename\s+[^\n]*', '[TREE] treename ' + plain_decimals(to_newick(clock)), control)
            ctl = ctl.replace('[TYPE] AMINOACID 1', f'[TYPE] AMINOACID 1\n\n[SETTINGS]\n  [randomseed] {9000 + 10 * t + s}', 1)
            open(os.path.join(C, 'control.txt'), 'w').write(ctl)
            subprocess.run([os.path.abspath(a.indelible)], cwd=C, check=True,
                           stdout=open(os.path.join(C, 'indelible.out'), 'w'), stderr=subprocess.STDOUT)
            fas, phy = os.path.join(C, 'simulated.fas'), os.path.join(C, 'simulated_TRUE.phy')
            if not (os.path.exists(fas) and os.path.exists(phy)):
                raise SystemExit(f'{ds}: INDELible wrote no simulated.fas / simulated_TRUE.phy; see {C}/indelible.out')
            seqs = {k: v.replace('-', '') for k, v in read_fasta(fas).items()}
            assert sorted(seqs) == names, f'{ds}: simulated names differ from tree'
            write_fasta(seqs, os.path.join(C, 'sequences.fasta'))
            write_fasta({k: v for k, v in read_phylip_relaxed(phy).items() if k in names},
                        os.path.join(C, 'alignment.fasta'))
            open(os.path.join(C, 'guide.tree'), 'w').write(to_newick(clock) + '\n')
        datasets.append(dict(dataset=ds, t=t, s=s, n_seqs=len(names), shape=shape, root_height=height,
                             truth_tree=os.path.join(C, 'guide.tree'), truth_alignment=os.path.join(C, 'alignment.fasta')))
        for c in range(1, a.chains + 1):
            start = None
            if c > 1:
                start = os.path.join(W, f'start_random_chain{c}.nwk')
                rnd = random_ultrametric(names, height, seed=70000 + 1000 * t + 100 * s + c)
                assert is_ultrametric(rnd)
                open(start, 'w').write(to_newick(rnd) + '\n')
            common = dict(dataset=ds, chain=c, seqs=os.path.join(C, 'sequences.fasta'),
                          truth=os.path.join(C, 'guide.tree'), truth_alignment=os.path.join(C, 'alignment.fasta'))
            jobs.append(dict(common, name=f'{ds}_historian_c{c}', tool='historian',
                             start='upgma' if c == 1 else 'random', tree=start,
                             model=os.path.join(W, 'lg.json'), shape=shape, seed=100000 + 1000 * t + 100 * s + c))
            jobs.append(dict(common, name=f'{ds}_baliphy_c{c}', tool='baliphy', start='default', tree=None,
                             smodel=smodel, imodel=imodel, seed=200000 + 1000 * t + 100 * s + c))
    # chain-major order, so every dataset gets chain 1 of both tools first, and the two tools'
    # chains for the same dataset run side by side
    jobs.sort(key=lambda j: (j['chain'], j['dataset'], j['tool']))
    json.dump(jobs, open(os.path.join(out, 'jobs.json'), 'w'), indent=1)
    json.dump(datasets, open(os.path.join(out, 'datasets.json'), 'w'), indent=1)
    print(f'wrote {len(jobs)} jobs for {len(datasets)} datasets to {out}/jobs.json')

if __name__ == '__main__':
    main()
