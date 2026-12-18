"""Run the jobs in jobs.json, N at a time, each with a wall-clock limit (default 2 h, as in Experiment 2).

Resumable: a job with a 'done' marker is skipped; a job without one (interrupted) is wiped and restarted,
because neither sampler can continue a chain from where it was killed. Records wall-clock time, CPU time
(user + system, from the kernel) and peak memory per job in 'done'. Writes progress.json after each job,
and mirrors it to --status-dir if given (e.g. a Windows folder, so progress can be read from outside WSL).
Standard library only; Linux/WSL.
Usage: python3 run.py --out <run dir> --historian <path> --baliphy <path> [--hours 2] [--parallel 12]"""
import argparse, json, os, shutil, signal, subprocess, threading, time
from concurrent.futures import ThreadPoolExecutor

LOCK = threading.Lock()

def command(j, o, a):
    if j['tool'] == 'historian':
        cmd = [a.historian, 'reconstruct', '-seqs', j['seqs'], '-mcmc', '-model', j['model'],
               '-gamma', '5', '-shape', repr(j['shape']), '-samples', '100000000',
               '-seed', str(j['seed']), '-trace', os.path.join(o, 'trace.log'), '-v5']
        if j.get('tree'): cmd[4:4] = ['-tree', j['tree']]
        return cmd
    return [a.baliphy, j['seqs'], '-A', 'Amino-Acids', '--seed', str(j['seed']), '-i', '100000000',
            '-n', os.path.join(o, 'baliphy'), '-S', j['smodel'], '-I', j['imodel']]

def run_job(j, a):
    o = os.path.join(a.out, 'runs', j['name'])
    if os.path.exists(os.path.join(o, 'done')): return j['name'], 'skipped'
    if os.path.exists(o): shutil.rmtree(o)          # interrupted earlier: start the chain again
    os.makedirs(o)
    cmd = command(j, o, a)
    json.dump(dict(command=cmd, start=time.strftime('%Y-%m-%d %H:%M:%S')), open(os.path.join(o, 'command.json'), 'w'), indent=1)
    t0 = time.time(); status = None
    with open(os.path.join(o, j['tool'] + '.log'), 'w') as log:
        p = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=o, start_new_session=True)
        deadline = t0 + a.hours * 3600
        while True:
            pid, st, ru = os.wait4(p.pid, os.WNOHANG)
            if pid: break
            if time.time() >= deadline and status is None:
                status = 'time limit'; os.killpg(p.pid, signal.SIGTERM); kill_at = time.time() + 60
            if status == 'time limit' and time.time() >= kill_at:
                os.killpg(p.pid, signal.SIGKILL); kill_at = float('inf')
            time.sleep(2)
        if status is None: status = f'exited {os.waitstatus_to_exitcode(st)}'
    rec = dict(status=status, wall_s=round(time.time() - t0, 1), cpu_s=round(ru.ru_utime + ru.ru_stime, 1),
               max_rss_mb=round(ru.ru_maxrss / 1024, 1), end=time.strftime('%Y-%m-%d %H:%M:%S'))
    json.dump(rec, open(os.path.join(o, 'done'), 'w'))
    return j['name'], status

def progress(jobs, a, running):
    done = [j['name'] for j in jobs if os.path.exists(os.path.join(a.out, 'runs', j['name'], 'done'))]
    p = dict(updated=time.strftime('%Y-%m-%d %H:%M:%S'), total=len(jobs), done=len(done),
             running=sorted(running), remaining=len(jobs) - len(done))
    json.dump(p, open(os.path.join(a.out, 'progress.json'), 'w'), indent=1)
    if a.status_dir:
        os.makedirs(a.status_dir, exist_ok=True)
        for f in ('progress.json', 'runner.log'):
            if os.path.exists(os.path.join(a.out, f)): shutil.copy(os.path.join(a.out, f), a.status_dir)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True); ap.add_argument('--historian', required=True)
    ap.add_argument('--baliphy', required=True); ap.add_argument('--status-dir')
    ap.add_argument('--hours', type=float, default=2.0); ap.add_argument('--parallel', type=int, default=12)
    ap.add_argument('--only', help='comma-separated job names (for smoke tests)')
    a = ap.parse_args()
    a.historian, a.baliphy = shutil.which(a.historian) or a.historian, shutil.which(a.baliphy) or a.baliphy
    jobs = json.load(open(os.path.join(a.out, 'jobs.json')))
    if a.only: jobs = [j for j in jobs if j['name'] in a.only.split(',')]
    running = set()
    def log(msg):
        with LOCK:
            with open(os.path.join(a.out, 'runner.log'), 'a') as f: f.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')
            print(msg, flush=True); progress(jobs, a, running)
    def wrapped(j):
        with LOCK: running.add(j['name'])
        try:
            name, status = run_job(j, a)
        except Exception as e:  # keep the other jobs going; the job stays unfinished and reruns next time
            name, status = j['name'], f'ERROR {e!r}'
        with LOCK: running.discard(j['name'])
        if status != 'skipped': log(f'{name} {status}')
    log(f'start: {len(jobs)} jobs, {a.parallel} at a time, {a.hours} h each')
    with ThreadPoolExecutor(a.parallel) as ex:
        list(ex.map(wrapped, jobs))
    log('all jobs finished')

if __name__ == '__main__':
    main()
