"""Run the Historian jobs in jobs.json, N at a time, each with a wall-clock limit.
Resumable: a job with a 'done' marker is skipped. Standard library only.
Usage: python3 run.py --out <results dir> --historian <path> [--hours 2] [--parallel 4]"""
import argparse, json, os, signal, subprocess, time
from concurrent.futures import ThreadPoolExecutor

def run_job(j, a):
    o = os.path.join(a.out, 'runs', j['name']); os.makedirs(o, exist_ok=True)
    if os.path.exists(os.path.join(o, 'done')): return j['name'], 'skipped'
    cmd = [a.historian, 'reconstruct', '-seqs', j['seqs'], '-mcmc', '-model', j['model'],
           '-gamma', '5', '-shape', str(j['shape']), '-samples', '100000000',
           '-seed', str(j['seed']), '-trace', os.path.join(o, 'trace.log'), '-v5']
    if j.get('tree'): cmd[4:4] = ['-tree', j['tree']]
    json.dump(cmd, open(os.path.join(o, 'command.json'), 'w'))
    t0 = time.time()
    with open(os.path.join(o, 'historian.log'), 'w') as log:
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        try:
            p.wait(timeout=a.hours * 3600); status = f'exited {p.returncode}'
        except subprocess.TimeoutExpired:
            p.send_signal(signal.SIGTERM)
            try: p.wait(timeout=60)
            except subprocess.TimeoutExpired: p.kill(); p.wait()
            status = 'time limit'
    open(os.path.join(o, 'done'), 'w').write(f'{status}\n{time.time() - t0:.0f} s\n')
    return j['name'], status

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True); ap.add_argument('--historian', required=True)
    ap.add_argument('--hours', type=float, default=2.0); ap.add_argument('--parallel', type=int, default=4)
    a = ap.parse_args(); a.historian = os.path.abspath(a.historian)
    jobs = json.load(open(os.path.join(a.out, 'jobs.json')))
    print(f'{len(jobs)} jobs, {a.parallel} at a time, {a.hours} h each', flush=True)
    with ThreadPoolExecutor(a.parallel) as ex:
        for name, status in ex.map(lambda j: run_job(j, a), jobs):
            print(time.strftime('%H:%M'), name, status, flush=True)

if __name__ == '__main__':
    main()
