"""Ledgered, parallel, resumable linking runner over lunation windows (real + night-rotated control per window).

usage:
  python src/run.py init  <run> <track> [--first MJD] [--last MJD] [--min-trk N]   # build the window ledger
  python src/run.py work  <run> [--workers N] [--hours H] [--windows K]           # process pending windows
  python src/run.py status <run>
  python src/run.py stop <run>        # kills ledger-recorded workers + parent (never pkill the parent alone)

Layout: runs/<run>/config.json, runs/<run>/ledger.json, runs/<run>/win_<center>.json (one per finished window).
Ledger states: pending -> running (pid, host, start) -> done | failed (tries). A 'running' entry whose pid is dead
is reclaimed. All writes are atomic (tmp + os.replace) under an fcntl lock, so the job is safe to kill at any time.
Launch under caffeinate:  caffeinate -i python src/run.py work <run> --workers 6 > logs/run_<run>_<date>.log 2>&1
"""
import os, sys, json, time, fcntl, shutil, argparse, multiprocessing as mp, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tracks import TRACKS

SYNODIC = 29.530588853
NEW_MOON_REF = 51550.2597          # 2000-01-06 18:14 UTC (new moon)
MIN_FREE_GB, MAX_TRIES = 5.0, 3
CODE = None


def log(*a):
    print(time.strftime('%Y-%m-%d %H:%M:%S'), *a, flush=True)


def new_moons(first, last):
    k0 = int(np.floor((first - NEW_MOON_REF) / SYNODIC)); k1 = int(np.ceil((last - NEW_MOON_REF) / SYNODIC))
    return [NEW_MOON_REF + k * SYNODIC for k in range(k0, k1 + 1)]


class Ledger:
    def __init__(self, run):
        self.dir = f'runs/{run}'; self.path = f'{self.dir}/ledger.json'; self.lock = f'{self.dir}/.lock'

    def _locked(self, fn):
        with open(self.lock, 'a') as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            try:
                L = json.load(open(self.path))
                out = fn(L)
                tmp = self.path + '.tmp'; json.dump(L, open(tmp, 'w'), indent=0); os.replace(tmp, self.path)
                return out
            finally:
                fcntl.flock(lk, fcntl.LOCK_UN)

    def claim(self):
        def f(L):
            for key, w in L['windows'].items():
                if w['state'] == 'running' and not pid_alive(w.get('pid')):
                    w['state'] = 'pending'
            for key, w in L['windows'].items():
                if w['state'] == 'pending' or (w['state'] == 'failed' and w.get('tries', 0) < MAX_TRIES):
                    w.update(state='running', pid=os.getpid(), start=time.time())
                    return key
            return None
        return self._locked(f)

    def finish(self, key, state, **info):
        def f(L):
            w = L['windows'][key]; w.update(state=state, end=time.time(), **info)
            if state == 'failed':
                w['tries'] = w.get('tries', 0) + 1
        self._locked(f)

    def read(self):
        return json.load(open(self.path))


def pid_alive(pid):
    if not pid:
        return False
    try:
        os.kill(pid, 0); return True
    except OSError:
        return False


def init(run, track, first, last, min_trk):
    from window import load_trk, window_mask
    os.makedirs(f'runs/{run}', exist_ok=True)
    if os.path.exists(f'runs/{run}/ledger.json'):
        log('ledger exists; not overwriting'); return
    K = load_trk(); cfg = dict(TRACKS[track]); cfg['track'] = track; cfg['tag'] = os.environ.get('ITF_TAG', '2026-12-19')
    wins = {}
    centers = new_moons(first, last)
    order = np.random.default_rng(0).permutation(len(centers))   # fixed shuffle: early windows sample all eras
    for j in order:
        c = centers[j]
        n = int(window_mask(K, c, cfg['half']).sum())
        if n >= min_trk:
            wins[f'{c:.4f}'] = dict(state='pending', n_trk=n)
    json.dump(cfg, open(f'runs/{run}/config.json', 'w'), indent=1)
    json.dump(dict(windows=wins, created=time.time()), open(f'runs/{run}/ledger.json', 'w'), indent=0)
    log(f'{run}: {len(wins)} windows (>= {min_trk} tracklets) between {first} and {last}')


def process_window(run, key):
    global CODE
    if CODE is None:
        CODE = code_version()
    import heliolinc as H
    from window import load_window, control_detections
    from linkwin import candidates, fit_candidates
    from tracks import state_filter
    cfg = json.load(open(f'runs/{run}/config.json'))
    c = float(key)
    K, D = load_window(c, cfg['half'])
    n_all = len(K['t1'])
    if cfg.get('exclude_mba_box'):
        keep = ~H.mba_box(K); K = {k: v[keep] for k, v in K.items()}
        m = np.isin(D['trk'], K['trk']); D = {k: v[m] for k, v in D.items()}
    hyps = [(r, rd) for r in cfg['r'] for rd in cfg['rdot']]
    sf = state_filter(cfg.get('filter'))
    out = dict(center=c, n_trk=n_all, n_trk_used=len(K['t1']), track=cfg['track'], code=CODE)
    for label in (('real',) if cfg.get('no_control') else ('real', 'control')):
        if label == 'real':
            KK, DD = K, D
        else:
            KK = H.control_rotate(K, seed=int(c) % 100000); DD = control_detections(K, KK, D)
        t0 = time.time(); cands = candidates(KK, hyps, c, cfg['eps'], cfg['dt_v'], sf); tl = time.time() - t0
        acc, st = fit_candidates(cands, KK, DD, c, time_budget=cfg.get('fit_budget_s'))
        out[label] = dict(link_s=tl, **st, links=acc)
    fn = f'runs/{run}/win_{key}.json'
    json.dump(out, open(fn + '.tmp', 'w')); os.replace(fn + '.tmp', fn)
    ctrl = out.get('control', dict(links=[], fit_s=0.0))
    return dict(n_real=len(out['real']['links']), n_ctrl=len(ctrl['links']),
                fit_s=out['real']['fit_s'] + ctrl['fit_s'])


def _watch_parent(ppid):
    """Exit this worker if its parent dies (spawned workers do not match 'run.py' in pkill -f, so killing only the
    parent used to orphan them: LOG.md 2026-12-19)."""
    import threading
    def loop():
        while True:
            if os.getppid() != ppid:
                os._exit(3)
            time.sleep(5)
    threading.Thread(target=loop, daemon=True).start()


def code_version():
    import subprocess
    try:
        h = subprocess.run(['git', 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
        dirty = subprocess.run(['git', 'status', '--porcelain', 'src'], capture_output=True, text=True).stdout.strip()
        return h + ('+dirty' if dirty else '')
    except Exception:
        return 'unknown'


def worker(run, hours, max_windows, ppid=None):
    import warnings; warnings.filterwarnings('ignore')
    if ppid:
        _watch_parent(ppid)
    L = Ledger(run); t_end = time.time() + hours * 3600; done = 0
    while time.time() < t_end and (max_windows is None or done < max_windows):
        if shutil.disk_usage('/').free / 1e9 < MIN_FREE_GB:
            log('disk below', MIN_FREE_GB, 'GB: stopping'); return
        key = L.claim()
        if key is None:
            return
        log(f'[{os.getpid()}] window {key} start')
        try:
            info = process_window(run, key)
            L.finish(key, 'done', **info); done += 1
            log(f'[{os.getpid()}] window {key} done {info}')
        except Exception as e:
            import traceback; traceback.print_exc()
            L.finish(key, 'failed', error=str(e)[:200])


def work(run, workers, hours, max_windows):
    per = None if max_windows is None else max(1, int(np.ceil(max_windows / workers)))
    ps = [mp.Process(target=worker, args=(run, hours, per, os.getpid())) for _ in range(workers)]
    for p in ps:
        p.start(); time.sleep(2)
    for p in ps:
        p.join()
    status(run)


def stop(run):
    """Kill every worker recorded as running in the ledger, and the run's parent processes."""
    import signal, subprocess
    L = Ledger(run).read()
    pids = {w['pid'] for w in L['windows'].values() if w['state'] == 'running' and w.get('pid')}
    for pid in pids:
        try:
            os.kill(pid, signal.SIGTERM); log('killed worker', pid)
        except OSError:
            pass
    subprocess.run(['pkill', '-f', f'run.py work {run}'])
    log('stopped', run, '(running entries are reclaimed by the next work call)')


def status(run):
    L = Ledger(run).read(); ws = L['windows']
    from collections import Counter
    c = Counter(w['state'] for w in ws.values())
    done = [w for w in ws.values() if w['state'] == 'done']
    nr = sum(w.get('n_real', 0) for w in done); nc = sum(w.get('n_ctrl', 0) for w in done)
    fs = sum(w.get('fit_s', 0) for w in done)
    log(f'{run}: {dict(c)}; accepted links real {nr} / control {nc}; fit CPU {fs / 3600:.2f} h over {len(done)} windows')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('run'); ap.add_argument('track', nargs='?')
    ap.add_argument('--first', type=float, default=52640.0); ap.add_argument('--last', type=float, default=61400.0)
    ap.add_argument('--min-trk', type=int, default=500); ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--hours', type=float, default=1e9); ap.add_argument('--windows', type=int)
    a = ap.parse_args()
    if a.cmd == 'init':
        init(a.run, a.track, a.first, a.last, a.min_trk)
    elif a.cmd == 'work':
        work(a.run, a.workers, a.hours, a.windows)
    elif a.cmd == 'stop':
        stop(a.run)
    elif a.cmd == 'status':
        status(a.run)
