"""Prepare the overnight tests for the six datasets on which Historian's tree froze.

Test A (starting tree, hypothesis H4): Historian from (i) the true tree, made ultrametric, and
(ii) a random ultrametric tree, instead of its default UPGMA start.
Test B (clock, hypothesis H5): re-simulate the six datasets on clock-like (ultrametric) versions of
their true trees with the same INDELible parameters, then run Historian from its default start.

Usage: python3 prepare.py --data <.../data/simulation/experiment2> --out <results dir> --indelible <path>
Standard library only."""
import argparse, json, os, re, shutil, subprocess, sys, zipfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tree_utils import parse_newick, to_newick, make_ultrametric, random_ultrametric, is_ultrametric

FROZEN = [(1, 5), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2)]

def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]; seqs[name] = []
        elif name is not None and line:
            seqs[name].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}

def write_fasta(seqs, path):
    with open(path, 'w') as f:
        for k, v in seqs.items():
            f.write(f'>{k}\n')
            for i in range(0, len(v), 60): f.write(v[i:i + 60] + '\n')

def read_phylip_relaxed(path):
    lines = [l.rstrip('\n') for l in open(path) if l.strip()]
    n, _ = map(int, lines[0].split()[:2])
    seqs = {}
    for l in lines[1:1 + n]:
        name, seq = l.split(None, 1); seqs[name] = seq.replace(' ', '')
    return seqs

def extract(zpath, pattern, dest):
    with zipfile.ZipFile(zpath) as z:
        names = [n for n in z.namelist() if re.search(pattern, n)]
        if not names: raise SystemExit(f'{pattern} not found in {zpath}')
        with z.open(sorted(names, key=len)[0]) as src, open(dest, 'wb') as out:
            shutil.copyfileobj(src, out)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--indelible', default=None, help='INDELible binary; omit to skip test B')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    jobs = []
    for t, s in FROZEN:
        ds = f'T{t}S{s}'
        D = os.path.join(a.data, f'SCOPt{t}e2', f'seq_{s}')
        W = os.path.join(a.out, 'inputs', ds); os.makedirs(W, exist_ok=True)
        extract(os.path.join(D, 'historian.zip'), r'lg\.json$', os.path.join(W, 'lg.json'))
        control = open(os.path.join(D, 'control_files', 'control.txt')).read()
        shape = float(re.search(r'\[rates\]\s+\S+\s+(\S+)', control).group(1))
        true = parse_newick(open(os.path.join(D, 'guide.tree')).read())
        names = sorted(l.name for l in true.leaves())
        fasta = read_fasta(os.path.join(D, 'sequences.fasta'))
        assert sorted(fasta) == names, f'{ds}: tree and sequence names differ'
        clock, height = make_ultrametric(parse_newick(open(os.path.join(D, 'guide.tree')).read()))
        assert is_ultrametric(clock)
        open(os.path.join(W, 'start_true.nwk'), 'w').write(to_newick(clock) + '\n')
        rnd = random_ultrametric(names, height, seed=7000 + 10 * t + s)
        assert is_ultrametric(rnd)
        open(os.path.join(W, 'start_random.nwk'), 'w').write(to_newick(rnd) + '\n')
        common = dict(dataset=ds, model=os.path.join(W, 'lg.json'), shape=shape,
                      truth=os.path.join(D, 'guide.tree'))
        jobs.append(dict(common, name=f'{ds}_start-true', test='start', start='true',
                         seqs=os.path.join(D, 'sequences.fasta'), tree=os.path.join(W, 'start_true.nwk'),
                         seed=5000 + 100 * t + 10 * s + 1))
        jobs.append(dict(common, name=f'{ds}_start-random', test='start', start='random',
                         seqs=os.path.join(D, 'sequences.fasta'), tree=os.path.join(W, 'start_random.nwk'),
                         seed=5000 + 100 * t + 10 * s + 2))
        if a.indelible:
          try:
              C = os.path.join(a.out, 'clock_data', ds); os.makedirs(C, exist_ok=True)
              ctl = re.sub(r'\[TREE\]\s+treename\s+[^\n]*', '[TREE] treename ' + to_newick(clock), control)
              ctl = ctl.replace('[TYPE] AMINOACID 1', f'[TYPE] AMINOACID 1\n\n[SETTINGS]\n  [randomseed] {9000 + 10 * t + s}', 1)
              open(os.path.join(C, 'control.txt'), 'w').write(ctl)
              subprocess.run([os.path.abspath(a.indelible)], cwd=C, check=True,
                             stdout=open(os.path.join(C, 'indelible.out'), 'w'), stderr=subprocess.STDOUT)
              fas = os.path.join(C, 'simulated.fas'); phy = os.path.join(C, 'simulated_TRUE.phy')
              if not (os.path.exists(fas) and os.path.exists(phy)):
                  raise SystemExit(f'{ds}: INDELible did not write simulated.fas / simulated_TRUE.phy; see {C}/indelible.out')
              seqs = {k: v.replace('-', '') for k, v in read_fasta(fas).items()}
              write_fasta(seqs, os.path.join(C, 'sequences.fasta'))
              true_aln = {k: v for k, v in read_phylip_relaxed(phy).items() if k in names}
              write_fasta(true_aln, os.path.join(C, 'alignment.fasta'))
              open(os.path.join(C, 'guide.tree'), 'w').write(to_newick(clock) + '\n')
              jobs.append(dict(common, name=f'{ds}_clock', test='clock', start='upgma',
                               seqs=os.path.join(C, 'sequences.fasta'), tree=None,
                               truth=os.path.join(C, 'guide.tree'), seed=6000 + 100 * t + 10 * s))
          except (OSError, subprocess.CalledProcessError, SystemExit) as e:
              print(f'WARNING: clock test skipped for {ds}: {e}', flush=True)
    json.dump(jobs, open(os.path.join(a.out, 'jobs.json'), 'w'), indent=1)
    print(f'wrote {len(jobs)} jobs to {a.out}/jobs.json')

if __name__ == '__main__':
    main()
