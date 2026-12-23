"""Injection self-test for Track C: synthetic distant objects (30-800 au) observed from T09 (Subaru HSC) are added
to a real pool window (default: the densest, centred on MJD 58585) and the Track C linker + fitter is run on the
mixture. An object is recovered if one accepted link contains >= 3 of its tracklets and no foreign tracklet, and
it must come out bound with r_fit within 30% of the truth.

usage: python src/distant_selftest.py [center] [n_per_r]
"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from geometry import observer_helio, propagate, C_AU_D, GM, radec_to_unit_ecl, unit_ecl_to_radec
import heliolinc as H, distant as DS

ID0 = 50_000_000
R_TEST = [35.0, 60.0, 100.0, 200.0, 400.0, 800.0]


def make_object(rng, tref, r, lam_c, beta_c):
    lam = lam_c + rng.uniform(-3, 3); bet = beta_c + rng.uniform(-2, 2)
    n = np.array([np.cos(np.radians(bet)) * np.cos(np.radians(lam)), np.cos(np.radians(bet)) * np.sin(np.radians(lam)),
                  np.sin(np.radians(bet))])
    x = r * n
    vc = np.sqrt(GM / r) * rng.uniform(0.6, 1.3)                   # bound: < sqrt(2) v_circ
    e1 = np.cross([0, 0, 1.0], n); e1 /= np.linalg.norm(e1); e2 = np.cross(n, e1)
    ang = rng.uniform(0, 2 * np.pi)
    v = vc * (np.cos(ang) * e1 + np.sin(ang) * e2) * np.sqrt(1 - 0.1) + vc * 0.3 * rng.uniform(-1, 1) * n
    if np.linalg.norm(v) ** 2 >= 2 * GM / r:
        v *= 0.95 * np.sqrt(2 * GM / r) / np.linalg.norm(v)
    return x, v


def observe(rng, x0, v0, tref, nights, sig_as=0.15):
    t = np.concatenate([nt + np.array([0, 0.012, 0.025]) for nt in nights])
    O = observer_helio(t, np.array(['T09'] * len(t)))
    te = t.copy()
    for _ in range(3):
        X, _ = propagate(np.repeat(x0[None], len(t), 0), np.repeat(v0[None], len(t), 0), te - tref)
        te = t - np.linalg.norm(X - O, axis=1) / C_AU_D
    u = X - O; u /= np.linalg.norm(u, axis=1, keepdims=True)
    u += rng.normal(0, sig_as / 206265, u.shape); u /= np.linalg.norm(u, axis=1, keepdims=True)
    return t, O, u


def main(center=58585.0, n_per_r=4, seed=1):
    rng = np.random.default_rng(seed)
    K, D = DS.load_pool_window(center)
    E = observer_helio(np.array([center]), np.array(['500']))[0]
    lam_opp = np.degrees(np.arctan2(E[1], E[0]))
    # HSC nights in the real window (so injected cadence follows the survey); fall back to a fixed pattern
    hsc = np.unique(np.floor(K['t1'][K['obs'] == 'T09'] - 0.3)) + 0.4
    truth = []; nid = ID0
    addK = {k: [] for k in K}; addD = {k: [] for k in D}
    for r in R_TEST:
        for _ in range(n_per_r):
            x0, v0 = make_object(rng, center, r, lam_opp + rng.uniform(-20, 20), rng.uniform(-5, 5))
            nn = rng.choice(hsc, size=min(len(hsc), rng.integers(3, 6)), replace=False) if len(hsc) >= 3 else \
                center + np.array([-20, -19, -3, 4, 18]) + 0.4
            nn = np.sort(nn)
            t, O, u = observe(rng, x0, v0, center, nn)
            ids = []
            for k in range(len(nn)):
                s = slice(3 * k, 3 * k + 3); nid += 1; ids.append(nid)
                ra, dec = [np.ravel(z) for z in unit_ecl_to_radec(u[s])]
                rec = dict(trk=nid, t1=t[s][0], t2=t[s][-1], u1=u[s][0], u2=u[s][-1], o1=O[s][0], o2=O[s][-1],
                           obs='T09', n=3, rms=0.15, rate=0.0, pa=0.0, mag=24.0, note2='C')
                for kk in K:
                    addK[kk].append(rec.get(kk, K[kk][0]))
                for j in range(3):
                    drec = dict(trk=nid, mjd=t[s][j], ra=ra[j], dec=dec[j], mag=24.0, obs='T09', note2='C',
                                sx=np.nan, sy=np.nan, sz=np.nan, O=O[s][j], u=u[s][j],
                                night=H.night_of(np.array([t[s][j]]), np.array(['T09']))[0], sig=0.17)
                    for kk in D:
                        addD[kk].append(drec[kk])
            truth.append(dict(r=r, ids=ids, n_nights=len(nn), arc=float(np.ptp(nn))))
    for kk in K:
        K[kk] = np.concatenate([K[kk], np.array(addK[kk], dtype=K[kk].dtype if K[kk].ndim == 1 else float).reshape((-1,) + K[kk].shape[1:])])
    for kk in D:
        D[kk] = np.concatenate([D[kk], np.array(addD[kk], dtype=D[kk].dtype if D[kk].ndim == 1 else float).reshape((-1,) + D[kk].shape[1:])])
    o = np.argsort(D['trk'], kind='stable'); D = {k: v[o] for k, v in D.items()}
    t0 = time.time(); cands = DS.link_window(K, center); tl = time.time() - t0
    acc, st = DS.fit_candidates(cands, K, D, center)
    print(f'window {center}: {len(K["t1"])} tracklets ({sum(len(x["ids"]) for x in truth)} injected), '
          f'{len(cands)} candidates in {tl:.0f}s, {st["n_fit"]} fits in {st["fit_s"]:.0f}s, {len(acc)} accepted')
    nrec = {}
    for tr in truth:
        ids = set(tr['ids']); ok = None
        for a in acc:
            s = set(a['trks'])
            if len(s & ids) >= 3 and s <= ids:
                ok = a; break
        arc_ok = tr['arc'] >= DS.ARC_MIN
        good = ok is not None and ok['bound'] and abs(ok['r_fit'] / tr['r'] - 1) < 0.3
        nrec.setdefault(tr['r'], [0, 0, 0]); nrec[tr['r']][1] += arc_ok; nrec[tr['r']][0] += good and arc_ok
        print(f"  r={tr['r']:6.0f} nights={tr['n_nights']} arc={tr['arc']:5.1f} -> " +
              (f"linked {len(set(ok['trks']) & ids)}/{len(ids)} r_fit={ok['r_fit']:.1f} r_bk={ok['r_bk']} e={ok['e']:.2f} rms={ok['rms']:.2f}"
               if ok else 'not recovered') + ('' if arc_ok else ' (arc < ARC_MIN, not expected)'))
    real = [a for a in acc if not (set(a['trks']) & set(i for tr in truth for i in tr['ids']))]
    mixed = [a for a in acc if (set(a['trks']) & set(i for tr in truth for i in tr['ids'])) and
             not any(set(a['trks']) <= set(tr['ids']) for tr in truth)]
    print('recovered (expected) by r:', {k: f'{v[0]}/{v[1]}' for k, v in nrec.items()})
    print('accepted links with no injected tracklet:', len(real), '; mixed injected+foreign:', len(mixed))
    tot = sum(v[0] for v in nrec.values()); exp = sum(v[1] for v in nrec.values())
    print('DISTANT SELFTEST', 'PASS' if tot >= 0.8 * exp and not mixed else 'FAIL', f'({tot}/{exp})')


if __name__ == '__main__':
    a = sys.argv[1:]
    main(float(a[0]) if a else 58585.0, int(a[1]) if len(a) > 1 else 4)
