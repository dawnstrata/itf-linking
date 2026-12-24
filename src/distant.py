"""Track C: distant slow movers (30-1000 au) in the ITF, by pair-and-extend in Bernstein-Khushalani coordinates.

Why not HelioLinC here: at r >~ 50 au a 40-min tracklet carries no usable velocity, and over a season the Earth's
curved path makes heliocentric straight-line extrapolation at a wrong hypothesised r fail unless r is gridded to
~0.1%. Instead, for a distant body moving uniformly (gravity, light-time and gamma-dot terms are <~3" over a
120 d window for r >= 30 au and are absorbed by the final full fit), the tangent-plane position about a reference
direction n (basis e1, e2) obeys exactly-linear equations (Bernstein & Khushalani 2000, rearranged):

    theta_m = A + Adot * t_m + gamma * g_m ,   g_m = theta_m (O_m . n) - (O_m . e1, O_m . e2),   gamma = 1/r

with O_m the heliocentric observer position and t_m relative to tref. A cross-night pair (i, j) fixes A and
Adot as linear functions of gamma; every other tracklet k then has a closed-form best gamma_k and residual. The
largest gamma-consistent set of tracklets (>= 3 nights, arc >= ARC_MIN) with a bound tangential speed becomes a
candidate. Candidates are pre-screened by the linear 5-parameter BK least-squares fit (chi^2 with per-site
sigma), then fitted with the full topocentric two-body fit (orbitfit.prune_fit) and must be bound.

Windows: tref every STEP days, +-HALF days. Input: tracklets kinematically consistent with r in 30-1000 au
(within-night speed <= v_esc(r) + 3 sigma, as in feasibility test A). Control: night-rotated pool.

usage: python src/distant.py pool                         # build the pool index (data/derived)
       python src/distant.py init <run>                   # ledger of windows (runs/<run>)
       python src/distant.py work <run> --workers N       # resumable
       python src/distant.py status <run>
       python src/distant.py stop <run>
"""
import os, sys, json, time, glob, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pyarrow.parquet as pq
from geometry import GM, observer_helio, radec_to_unit_ecl, elements
import heliolinc as H

TAG = os.environ.get('ITF_TAG', '2026-12-19')
AS = 206264.806
R_MIN, R_MAX = 30.0, 1000.0
G_MIN, G_MAX = 1 / R_MAX, 1 / R_MIN
HALF, STEP = 60.0, 30.0
ARC_MIN, MIN_NIGHTS, MIN_DT_PAIR = 7.0, 3, 0.5
SIG_PT = 0.3 / AS            # per-tracklet midpoint astrometric error (rad), conservative
TOL0 = 4.0 / AS              # model + astrometric floor for extension (rad)
VSLACK = 1.2                 # tangential speed <= VSLACK * v_esc(r)
MAX_CAND_FIT = 3000          # per window and sample, largest first
POOL_FN = f'data/derived/distant_pool30_{TAG}.npy'


# ----------------------------------------------------------------------------------------------- pool
def pool_mask(K):
    span = (K['t2'] - K['t1']) * 24
    base = (K['n'] >= 3) & (span >= 1 / 3) & (np.nan_to_num(K['rms'], nan=9) <= 1.0) & (K['note2'] != 'S')
    sig = np.maximum(np.nan_to_num(K['rms'], nan=0.3), 0.1) / AS * np.sqrt(2.0 / K['n'])
    dt = K['t2'] - K['t1']
    ok_any = np.zeros(len(dt), bool)
    for r in np.geomspace(R_MIN, R_MAX, 12):
        P = []
        for k in '12':
            O, u = K['o' + k], K['u' + k]
            ou = np.einsum('ij,ij->i', O, u)
            D = -ou + np.sqrt(np.maximum(ou ** 2 - np.einsum('ij,ij->i', O, O) + r * r, 0))
            P.append(O + D[:, None] * u)
        with np.errstate(all='ignore'):
            v = np.linalg.norm(P[1] - P[0], axis=1) / dt
            sv = r * sig * np.sqrt(2) / dt
        ok_any |= base & (v <= np.sqrt(2 * GM / r) + 3 * sv)
    return ok_any


def build_pool():
    from window import load_trk
    K = load_trk()
    ok_any = pool_mask(K); dt = K['t2'] - K['t1']
    idx = np.nonzero(ok_any)[0].astype(np.int32)
    np.save(POOL_FN, idx)
    print('pool', len(idx), 'of', len(dt))


def load_pool_window(center, half=HALF):
    from window import load_trk, sigma_of, read_dets, INJ
    K = load_trk(); idx = pool_index(K)
    m = (K['t1'][idx] > center - half) & (K['t2'][idx] < center + half)
    sel = idx[m]
    Kw = {k: v[sel] for k, v in K.items()}
    D = read_dets(center - half - 1, center + half + 1, TAG)
    mm = np.isin(D['trk'], Kw['trk']); D = {k: v[mm] for k, v in D.items()}
    o = np.argsort(D['trk'], kind='stable'); D = {k: v[o] for k, v in D.items()}
    D['O'] = observer_helio(D['mjd'], D['obs'], D['sx'], D['sy'], D['sz']) if len(D['mjd']) else np.zeros((0, 3))
    D['u'] = radec_to_unit_ecl(D['ra'], D['dec'])
    D['night'] = H.night_of(D['mjd'], D['obs'])
    D['sig'] = sigma_of(D['obs'], TAG)
    return Kw, D


_PIDX = None


def pool_index(K):
    """Pool indices into K: the saved real pool, plus injected tracklets that pass the same test."""
    global _PIDX
    if _PIDX is None:
        idx = np.load(POOL_FN)
        syn = np.nonzero(K['trk'] >= 50_000_000)[0]
        if len(syn):
            Ks = {k: v[syn] for k, v in K.items()}
            idx = np.r_[idx, syn[pool_mask(Ks)]]
        _PIDX = idx
    return _PIDX


# ----------------------------------------------------------------------------------------------- linking
def _basis(n):
    z = np.array([0, 0, 1.0])
    e1 = np.cross(z, n); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    return e1, e2


def _project(n, e1, e2, U, O):
    un = U @ n
    th = np.stack([U @ e1 / un, U @ e2 / un], 1)
    g = th * (O @ n)[:, None] - np.stack([O @ e1, O @ e2], 1)
    return th, g, un > 0.5


def link_window(K, tref):
    """Candidate tracklet sets (local indices), each with (n, A, Adot, gamma) for seeding."""
    if len(K['t1']) < MIN_NIGHTS:
        return []
    t = 0.5 * (K['t1'] + K['t2']) - tref
    U = K['u1'] + K['u2']; U /= np.linalg.norm(U, axis=1, keepdims=True)
    O = 0.5 * (K['o1'] + K['o2'])
    night = H.night_of(K['t1'], K['obs'])
    from scipy.spatial import cKDTree
    tree = cKDTree(U)
    vmax_ang = (np.sqrt(2 * GM / R_MIN) * VSLACK + 0.0175 + 0.0175) * G_MAX     # rad/d, generous
    span = 2 * HALF
    rad_win = vmax_ang * span + 1e-3
    seen, cands = set(), []
    order = np.argsort(t)
    for i in order:
        nb = np.array(tree.query_ball_point(U[i], 2 * np.sin(rad_win / 2)))
        nb = nb[(night[nb] != night[i])]
        if len(nb) < MIN_NIGHTS - 1:
            continue
        n = U[i]; e1, e2 = _basis(n)
        th, g, front = _project(n, e1, e2, U[nb], O[nb])
        thi, gi, _ = _project(n, e1, e2, U[i][None], O[i][None]); thi, gi = thi[0], gi[0]
        dtij = t[nb] - t[i]
        js = np.nonzero((dtij >= MIN_DT_PAIR) & front &
                        (np.linalg.norm(th - thi, axis=1) <= vmax_ang * np.abs(dtij) + TOL0))[0]
        for jj in js:
            dt_ = dtij[jj]
            Ad0 = (th[jj] - thi) / dt_; Ad1 = -(g[jj] - gi) / dt_
            A0 = thi - Ad0 * t[i]; A1 = -gi - Ad1 * t[i]
            c = th - (A0[None] + Ad0[None] * t[nb][:, None])
            d = A1[None] + Ad1[None] * t[nb][:, None] + g
            dd = np.einsum('ij,ij->i', d, d) + 1e-30
            gk = np.einsum('ij,ij->i', c, d) / dd
            lever = np.maximum(np.abs(t[nb] - t[i]), np.abs(t[nb] - t[nb][jj])) / dt_
            tol = np.sqrt(TOL0 ** 2 + (2 * SIG_PT * lever) ** 2)
            okk = front & (gk > 0.7 * G_MIN) & (gk < 1.3 * G_MAX)
            okk[jj] = False
            okk &= (night[nb] != night[nb][jj])
            if okk.sum() < MIN_NIGHTS - 2:
                continue
            kk = np.nonzero(okk)[0]
            # best common gamma: evaluate at each gamma_k (and the pair's allowed range) the members within tol
            gs = gk[kk]
            res = np.linalg.norm(c[kk][None, :, :] - gs[:, None, None] * d[kk][None, :, :], axis=2)   # (g, k)
            mem = res < tol[kk][None, :]
            # speed bound at each trial gamma
            Ad = Ad0[None] + gs[:, None] * Ad1[None]
            vt = np.linalg.norm(Ad, axis=1) / gs
            okg = vt <= VSLACK * np.sqrt(2 * GM * gs)
            score = np.where(okg, [len(np.unique(night[nb][kk][m])) for m in mem], -1)
            b = int(np.argmax(score))
            if score[b] < MIN_NIGHTS - 2:
                continue
            members = nb[kk][mem[b]]
            L = np.unique(np.r_[i, nb[jj], members])
            if len(np.unique(night[L])) < MIN_NIGHTS or np.ptp(t[L]) < ARC_MIN:
                continue
            key = frozenset(L.tolist())
            if key in seen:
                continue
            seen.add(key)
            gam = gs[b]
            cands.append((L, n, A0 + gam * A1, Ad0 + gam * Ad1, gam))
    return cands


# ----------------------------------------------------------------------------------------------- fitting
def bk_linear_fit(n, U, O, t, sig):
    """5-parameter linear BK fit (A, Adot, gamma) about n; returns params, cov, chi2, dof, residuals (arcsec)."""
    e1, e2 = _basis(n)
    th, g, _ = _project(n, e1, e2, U, O)
    m = len(t)
    M = np.zeros((2 * m, 5)); y = np.r_[th[:, 0], th[:, 1]]
    M[:m, 0] = 1; M[:m, 2] = t; M[:m, 4] = g[:, 0]
    M[m:, 1] = 1; M[m:, 3] = t; M[m:, 4] = g[:, 1]
    w = np.r_[1 / sig, 1 / sig] * AS
    p, *_ = np.linalg.lstsq(M * w[:, None], y * w, rcond=None)
    r = (y - M @ p) * AS
    chi2 = float(np.sum((r * w / AS) ** 2))
    try:
        cov = np.linalg.inv((M * w[:, None]).T @ (M * w[:, None]))
    except np.linalg.LinAlgError:
        cov = np.full((5, 5), np.nan)
    return p, cov, chi2, 2 * m - 5, r


def seed_state(n, A, Ad, gam):
    e1, e2 = _basis(n)
    X = (n + A[0] * e1 + A[1] * e2) / gam
    V = (Ad[0] * e1 + Ad[1] * e2) / gam
    return np.r_[X, V]


def bound_refit(seeds, tref, t, O, u, sig):
    """Best bound-by-construction fit (vet._refine 'bound') from the seeds; returns (state, chi2 p-value)."""
    import vet
    from scipy.stats import chi2 as C2
    vet._W = np.tile(vet.SIGMA / np.asarray(sig, float), 2)
    best = (None, np.inf)
    try:
        for s0 in seeds:
            s0 = np.array(s0, float); vesc = np.sqrt(2 * GM / np.linalg.norm(s0[:3]))
            if np.linalg.norm(s0[3:]) > 0.9 * vesc:
                s0[3:] *= 0.9 * vesc / np.linalg.norm(s0[3:])
            sb = vet._refine(s0, tref, t, O, u, 'bound')
            if sb is None:
                continue
            c2 = vet.chi2_of(sb, tref, t, O, u)
            if c2 < best[1]:
                best = (sb, c2)
    finally:
        vet._W = None
    if best[0] is None:
        return None, 0.0
    return best[0], float(C2.sf(best[1], max(2 * len(t) - 6, 1)))


def fit_candidates(cands, K, D, tref, budget_s=1800):
    import orbitfit as F
    from window import det_index
    from scipy.stats import chi2 as C2
    t0 = time.time(); acc = []; claimed = set(); nfit = 0; trunc = False
    cands = sorted(cands, key=lambda c: -len(c[0]))[:MAX_CAND_FIT]
    for L, n, A, Ad, gam in cands:
        if time.time() - t0 > budget_s:
            trunc = True; break
        trks = K['trk'][L]
        if len(set(trks.tolist()) - claimed) < 2:
            continue
        ii = det_index(D, trks)
        tt = D['mjd'][ii] - tref
        p, cov, c2, dof, r = bk_linear_fit(n, D['u'][ii], D['O'][ii], tt, D['sig'][ii])
        if not (p[4] > 0.5 * G_MIN) or C2.sf(c2, max(dof, 1)) < 1e-4:
            continue
        nfit += 1
        st0 = seed_state(n, p[:2], p[2:4], p[4])
        f, keep = F.prune_fit(st0, tref, D['mjd'][ii], D['O'][ii], D['u'][ii], D['trk'][ii], D['night'][ii], D['sig'][ii])
        if f is None or not f.get('accepted'):
            continue
        jj = ii[keep]
        if len(np.unique(D['night'][jj])) < MIN_NIGHTS or np.ptp(D['mjd'][jj]) < ARC_MIN:
            continue
        p2, cov2, c22, dof2, _ = bk_linear_fit(n, D['u'][jj], D['O'][jj], D['mjd'][jj] - tref, D['sig'][jj])
        state = f['state']; e_free = float(elements(state[None, :3], state[None, 3:])['e'][0]); p_bound = None
        if e_free >= 1:      # short arcs constrain distance, not velocity: accept the bound fit if it is acceptable
            sb, p_bound = bound_refit([state, seed_state(n, p2[:2], p2[2:4], p2[4])], tref, D['mjd'][jj],
                                      D['O'][jj], D['u'][jj], D['sig'][jj])
            if sb is not None and p_bound >= F.P_MIN:
                state = sb
        el = elements(state[None, :3], state[None, 3:])
        e = float(el['e'][0])
        sg = float(np.sqrt(cov2[4, 4])) if np.isfinite(cov2[4, 4]) else None
        motion = float(np.degrees(np.arccos(np.clip(D['u'][jj][0] @ D['u'][jj][-1], -1, 1))) * 3600)
        kt = np.unique(D['trk'][jj])
        acc.append(dict(trks=kt.tolist(), n_trk=int(len(kt)), n_det=int(len(jj)),
                        n_nights=int(len(np.unique(D['night'][jj]))), arc_d=float(np.ptp(D['mjd'][jj])),
                        rms=f['rms'], chi2=f['chi2'], dof=f['dof'], p=f['p'], obs=sorted(set(D['obs'][jj].tolist())),
                        mag=float(np.nanmedian(D['mag'][jj])), state=state.tolist(), e_free=e_free, p_bound=p_bound,
                        r_fit=float(np.linalg.norm(state[:3])), e=e, a=float(el['a'][0]), i=float(el['i'][0]),
                        q=float(el['q'][0]), bound=bool(e < 1),
                        gamma_bk=float(p2[4]), sigma_gamma_bk=sg, r_bk=float(1 / p2[4]) if p2[4] > 0 else None,
                        total_motion_as=motion))
        claimed |= set(kt.tolist())
    return acc, dict(n_cand=len(cands), n_fit=nfit, fit_s=time.time() - t0, truncated=trunc)


# ----------------------------------------------------------------------------------------------- runner
def process(run, key):
    tref = float(key)
    K, D = load_pool_window(tref)
    out = dict(center=tref, n_trk=int(len(K['t1'])), half=HALF)
    no_ctrl = json.load(open(f'runs/{run}/config.json')).get('no_control', False)   # injection runs
    out['control'] = dict(link_s=0.0, fit_s=0.0, links=[])
    for label in (('real',) if no_ctrl else ('real', 'control')):
        if label == 'real':
            KK, DD = K, D
        else:
            from window import control_detections
            KK = H.control_rotate(K, seed=int(tref) % 100000); DD = control_detections(K, KK, D)
        t0 = time.time(); cands = link_window(KK, tref); tl = time.time() - t0
        acc, st = fit_candidates(cands, KK, DD, tref)
        out[label] = dict(link_s=tl, **st, links=acc)
    fn = f'runs/{run}/win_{key}.json'
    json.dump(out, open(fn + '.tmp', 'w')); os.replace(fn + '.tmp', fn)
    return dict(n_trk=out['n_trk'], n_real=len(out['real']['links']), n_ctrl=len(out['control']['links']),
                bound_real=sum(a['bound'] for a in out['real']['links']),
                s=round(out['real']['link_s'] + out['real']['fit_s'] + out['control']['link_s'] + out['control']['fit_s']))


def init(run):
    from window import load_trk
    K = load_trk(); idx = pool_index(K)
    tt = 0.5 * (K['t1'][idx] + K['t2'][idx])
    os.makedirs(f'runs/{run}', exist_ok=True)
    wins = {}
    for c in np.arange(np.floor(tt.min()) + HALF / 2, tt.max(), STEP):
        m = np.abs(tt - c) < HALF
        nn = len(np.unique(H.night_of(K['t1'][idx][m], K['obs'][idx][m])))
        if nn >= MIN_NIGHTS:
            wins[f'{c:.1f}'] = dict(state='pending', n_trk=int(m.sum()))
    # largest first so the slow windows start early
    wins = dict(sorted(wins.items(), key=lambda kv: -kv[1]['n_trk']))
    json.dump(dict(track='C', half=HALF, step=STEP, r=[R_MIN, R_MAX], windows=wins),
              open(f'runs/{run}/ledger.json', 'w'), indent=0)
    json.dump(dict(track='C', half=HALF, step=STEP, r=[R_MIN, R_MAX], tol0_as=TOL0 * AS, sig_pt_as=SIG_PT * AS,
                   arc_min=ARC_MIN, vslack=VSLACK, pool=POOL_FN), open(f'runs/{run}/config.json', 'w'), indent=1)
    print(run, len(wins), 'windows; tracklets per window: median',
          int(np.median([w['n_trk'] for w in wins.values()])), 'max', max(w['n_trk'] for w in wins.values()))


def main():
    from run import Ledger, log, MIN_FREE_GB, _watch_parent
    import multiprocessing as mp, shutil
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('run', nargs='?')
    ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    if a.cmd == 'pool':
        return build_pool()
    if a.cmd == 'init':
        return init(a.run)
    if a.cmd in ('status', 'stop'):
        import run as R
        return getattr(R, a.cmd)(a.run)
    if a.cmd == 'work':
        ps = [mp.Process(target=_worker, args=(a.run, os.getpid())) for _ in range(a.workers)]
        for p in ps:
            p.start()
        for p in ps:
            p.join()
        import run as R
        R.status(a.run)


def _worker(run, ppid):
    import warnings; warnings.filterwarnings('ignore')
    from run import Ledger, log, MIN_FREE_GB, _watch_parent
    import shutil
    _watch_parent(ppid)
    L = Ledger(run)
    while True:
        if shutil.disk_usage(os.path.expanduser('~')).free / 1e9 < MIN_FREE_GB:
            log('low disk, stopping'); return
        key = L.claim()
        if key is None:
            return
        log(f'window {key} start')
        try:
            info = process(run, key)
            L.finish(key, 'done', **info); log(f'window {key} done {info}')
        except Exception:
            import traceback; traceback.print_exc()
            L.finish(key, 'failed')


if __name__ == '__main__':
    main()
