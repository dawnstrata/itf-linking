"""Link one window under a hypothesis grid: candidates -> fits -> accepted links. Used by tune.py and run.py.

Candidates from all hypotheses are pooled, deduplicated, proper subsets dropped, then fitted in order of size
(largest first). A candidate is skipped when fewer than MIN_NIGHTS of its nights are still unclaimed by accepted
links (tracklets are claimed by the first accepted link containing them).
"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import heliolinc as H, orbitfit as F
from window import det_index
from geometry import elements


def candidates(K, hyps, tref, eps, dt_v, state_filter=None, drop_sub=False):
    pool = {}
    for (r0, rd) in hyps:
        X, V, ok = H.states_at(K, r0, rd, tref, prefilter=state_filter)
        for L in H.link(K, r0, rd, tref, eps, dt_v=dt_v, state_filter=state_filter):
            key = frozenset(L.tolist())
            if key not in pool:
                pool[key] = np.r_[np.nanmean(X[L], 0), np.nanmean(V[L], 0)], (r0, rd)
    keys = [np.array(sorted(k)) for k in pool]
    if drop_sub:                 # off by default: a failing superset would hide its pure subsets
        keys = H.drop_subsets(keys)
    return [(L, *pool[frozenset(L.tolist())]) for L in keys]


def fit_candidates(cands, K, D, tref, time_budget=None):
    t0 = time.time(); claimed = set(); acc = []; nfit = 0; left = 0
    nights_trk = H.night_of(K['t1'], K['obs'])
    for L, st0, hyp in sorted(cands, key=lambda c: -len(c[0])):
        free = [i for i in L if K['trk'][i] not in claimed]
        if len(np.unique(nights_trk[free])) < H.MIN_NIGHTS:
            continue
        if time_budget and time.time() - t0 > time_budget:
            left = sum(1 for c in cands if len(c[0]) <= len(L)) - 0   # upper bound on unfitted candidates
            break
        ii = det_index(D, K['trk'][L])
        nfit += 1
        f, keep = F.prune_fit(st0, tref, D['mjd'][ii], D['O'][ii], D['u'][ii], D['trk'][ii], D['night'][ii], D['sig'][ii])
        if f is None or not f.get('accepted'):
            continue
        if len(np.unique(D['night'][ii][keep])) < H.MIN_NIGHTS:
            continue
        kt = np.unique(D['trk'][ii][keep])
        el = elements(f['state'][None, :3], f['state'][None, 3:])
        acc.append(dict(trks=kt.tolist(), n_trk=int(len(kt)), n_det=int(keep.sum()),
                        n_nights=int(len(np.unique(D['night'][ii][keep]))),
                        arc_d=float(np.ptp(D['mjd'][ii][keep])), rms=f['rms'], maxres=f['maxres'], chi2=f['chi2'], dof=f['dof'], p=f['p'],
                        obs=sorted(set(D['obs'][ii][keep].tolist())),
                        state=f['state'].tolist(), hyp=list(hyp),
                        **{k: float(v[0]) for k, v in el.items()}))
        claimed |= set(kt.tolist())
    return acc, dict(n_cand=len(cands), n_fit=nfit, fit_s=time.time() - t0, truncated=bool(left), n_unfitted_max=left,
                     fit_budget_s=time_budget)
