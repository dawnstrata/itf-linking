"""Phase-1 feasibility tests on the ingested ITF (results -> results/feasibility_<tag>.json).

A. Distant pool: tracklets (n >= 3, span >= 20 min, fit rms <= 1") whose motion is consistent with a body at
   some r in [100, 1000] au: both endpoints placed at r, the implied heliocentric speed must be below
   escape speed sqrt(2GM/r) + 3 sigma_v (sigma_v from fit rms / span). Counts by survey and by year.
B. One-lunation HelioLinC test: a main-belt hypothesis grid on real tracklets vs the night-rotated control;
   candidate links are orbit-fitted; timings give the compute estimate; a sample of fitted real links is
   checked against SkyBoT (known object at the detection?).

usage: python src/feasibility.py [A|B|AB] [--mjd-center 58784] [--half 15] [--skybot 25]
"""
import sys, os, json, time, argparse, numpy as np, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from geometry import GM, C_AU_D, elements, unit_ecl_to_radec
import heliolinc as H, orbitfit as F

TAG = '2026-12-19'
AS = 206264.806


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, flush=True)


def load_trk():
    import glob
    parts = sorted(glob.glob(f'data/derived/trk_{TAG}/part_*.parquet'))
    import pyarrow as pa
    T = pa.concat_tables([pq.read_table(p) for p in parts])
    K = {k: T.column(k).to_numpy(zero_copy_only=False) for k in T.column_names}
    for p in ('u1', 'u2', 'o1', 'o2'):
        K[p] = np.stack([K.pop(p + c) for c in 'xyz'], 1)
    return K


def test_A(K):
    span = (K['t2'] - K['t1']) * 24
    base = (K['n'] >= 3) & (span >= 1 / 3) & (np.nan_to_num(K['rms'], nan=9) <= 1.0) & (K['note2'] != 'S')
    sig = np.maximum(np.nan_to_num(K['rms'], nan=0.3), 0.1) / AS * np.sqrt(2.0 / K['n'])   # endpoint error, rad
    dt = K['t2'] - K['t1']
    passes = np.zeros(len(dt), bool)
    best_r = np.full(len(dt), np.nan)
    for r in (100, 150, 200, 300, 500, 700, 1000):
        P = []
        for k in '12':
            O, u = K['o' + k], K['u' + k]
            ou = np.einsum('ij,ij->i', O, u)
            D = -ou + np.sqrt(np.maximum(ou ** 2 - np.einsum('ij,ij->i', O, O) + r * r, 0))
            P.append(O + D[:, None] * u)
        with np.errstate(divide='ignore', invalid='ignore'):
            v = np.linalg.norm(P[1] - P[0], axis=1) / dt
            sv = r * sig * np.sqrt(2) / dt
        ok = base & (v <= np.sqrt(2 * GM / r) + 3 * sv)
        best_r = np.where(ok & np.isnan(best_r), r, best_r)
        passes |= ok
    obs = K['obs']
    yr = np.floor(1858.87 + K['t1'] / 365.25).astype(int)
    oc, cnt = np.unique(obs[passes], return_counts=True); o = np.argsort(-cnt)
    ocb, cntb = np.unique(obs[base], return_counts=True); base_by = dict(zip(ocb, cntb))
    # how informative: the fraction of these with sigma_v < escape speed at 100 au (i.e. could reject a 100 au body)
    rate = K['rate']
    out = dict(n_trk=int(len(dt)), n_base=int(base.sum()), n_pool=int(passes.sum()),
               pool_by_obs=[(str(oc[i]), int(cnt[i]), int(base_by[oc[i]])) for i in o[:20]],
               pool_by_year={str(y): int(c) for y, c in zip(*np.unique(yr[passes], return_counts=True))},
               pool_rate_pct={p: float(np.percentile(rate[passes], p)) for p in (5, 50, 95)},
               base_rate_pct={p: float(np.percentile(rate[base], p)) for p in (5, 50, 95)},
               pool_first_r={str(int(r)): int(c) for r, c in zip(*np.unique(best_r[passes], return_counts=True))})
    np.save(f'data/derived/distant_pool_{TAG}.npy', np.nonzero(passes)[0].astype(np.int32))
    return out


def detections_for(trk_ids, D):
    m = np.isin(D['trk'], trk_ids)
    return {k: v[m] for k, v in D.items()}


def test_B(K, center, half, nsky):
    w = (K['t1'] > center - half) & (K['t2'] < center + half) & (K['n'] >= 2) & (K['note2'] != 'S') & \
        (np.nan_to_num(K['rms'], nan=0) <= 1.0) & ((K['t2'] - K['t1']) * 24 >= 0.25)
    idx = np.nonzero(w)[0]
    Kw = {k: v[idx] for k, v in K.items()}
    log(f'window {center}+-{half}: {len(idx)} tracklets')
    cols = ['trk', 'mjd', 'ra', 'dec', 'obs', 'note2', 'sx', 'sy', 'sz']
    D = {c: pq.read_table(f'data/derived/itf_{TAG}.parquet', columns=[c], filters=[('mjd', '>', center - half - 1),
         ('mjd', '<', center + half + 1)]).column(0).to_numpy(zero_copy_only=False) for c in cols}
    m = np.isin(D['trk'], Kw['trk']); D = {k: v[m] for k, v in D.items()}
    from geometry import observer_helio, radec_to_unit_ecl
    t0 = time.time()
    D['O'] = observer_helio(D['mjd'], D['obs'], D['sx'], D['sy'], D['sz'])
    D['u'] = radec_to_unit_ecl(D['ra'], D['dec'])
    D['night'] = H.night_of(D['mjd'], D['obs'])
    log(f'{len(D["mjd"])} detections, observer positions in {time.time() - t0:.0f} s')
    order = np.argsort(D['trk']); trk_sorted = D['trk'][order]
    def dets(trks):
        lo = np.searchsorted(trk_sorted, trks); hi = np.searchsorted(trk_sorted, trks, 'right')
        ii = np.concatenate([order[a:b] for a, b in zip(lo, hi)])
        return ii
    hyps = [(r, 0.0) for r in (2.0, 2.4, 2.8, 3.2)]
    tref = center
    out = dict(n_trk_window=int(len(idx)), n_det_window=int(len(D['mjd'])), hyps=hyps, eps=None, runs={})
    eps = 1.0e-3
    out['eps'] = eps
    for label, KK in (('real', Kw), ('control', H.control_rotate(Kw, seed=7))):
        t0 = time.time(); found = {}; used = set(); ncand = 0; tfit = 0.0
        for r0, rd in hyps:
            th = time.time()
            links = H.link(KK, r0, rd, tref, eps)
            ncand += len(links)
            log(f'  {label} r0={r0} rdot={rd}: {len(links)} candidates ({time.time() - th:.1f} s); fitted so far {len(found)}')
            X, V, ok = H.states_at(KK, r0, rd, tref)
            for L in links:
                trks = KK['trk'][L]
                if len(set(trks.tolist()) - used) < H.MIN_NIGHTS:
                    continue                    # mostly tracklets already in an accepted link
                ii = dets(trks)
                uu = D['u'][ii] if label == 'real' else None
                if label == 'control':          # rotate detections the same way as their tracklets
                    loc = np.searchsorted(Kw['trk'], D['trk'][ii])
                    ang = np.arctan2(KK['u1'][loc, 1], KK['u1'][loc, 0]) - np.arctan2(Kw['u1'][loc, 1], Kw['u1'][loc, 0])
                    uu = H.rot_z(D['u'][ii], ang)
                st0 = np.r_[np.nanmean(X[L], 0), np.nanmean(V[L], 0)]
                tf = time.time()
                f, keep = F.prune_fit(st0, tref, D['mjd'][ii], D['O'][ii], uu, D['trk'][ii], D['night'][ii])
                tfit += time.time() - tf
                if f is None or not (f['ok'] and f['rms'] <= F.RMS_MAX and f['maxres'] <= F.RES_MAX):
                    continue
                kt = np.unique(D['trk'][ii][keep])
                if len(np.unique(D['night'][ii][keep])) < H.MIN_NIGHTS:
                    continue
                el = elements(f['state'][None, :3], f['state'][None, 3:])
                found[frozenset(kt.tolist())] = dict(rms=f['rms'], n_trk=int(len(kt)), n_det=int(keep.sum()),
                    a=float(el['a'][0]), e=float(el['e'][0]), i=float(el['i'][0]), q=float(el['q'][0]),
                    hyp=(r0, rd), state=f['state'].tolist(), trks=kt.tolist(),
                    det_idx=ii[keep].tolist())
                used |= set(kt.tolist())
        dtot = time.time() - t0
        es = np.array([v['e'] for v in found.values()])
        out['runs'][label] = dict(n_candidates=ncand, n_fitted_links=len(found), seconds=dtot, fit_seconds=tfit,
                                  n_tracklets_linked=int(sum(v['n_trk'] for v in found.values())),
                                  e_pct=[float(x) for x in np.percentile(es, [5, 50, 95])] if len(es) else None,
                                  n_e_gt_1=int((es > 1).sum()))
        log(label, out['runs'][label])
        if label == 'real':
            real_links = found
    json.dump({str(i): {k: v for k, v in L.items() if k not in ('det_idx',)} for i, L in enumerate(real_links.values())},
              open(f'results/feasB_links_{TAG}.json', 'w'))
    # SkyBoT check of a random sample of real links (one detection each)
    out['skybot'] = skybot_check(real_links, D, nsky) if nsky else None
    return out


def skybot_check(links, D, n):
    from astroquery.imcce import Skybot
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import astropy.units as u
    rng = np.random.default_rng(3)
    keys = list(links.keys()); pick = rng.choice(len(keys), min(n, len(keys)), replace=False)
    res = []
    for p in pick:
        L = links[keys[p]]; j = L['det_idx'][0]
        c = SkyCoord(D['ra'][j] * u.deg, D['dec'][j] * u.deg)
        loc = str(D['obs'][j]) if D['note2'][j] != 'S' else '500'
        hit = None
        for attempt in range(4):
            try:
                tab = Skybot.cone_search(c, 60 * u.arcsec, Time(D['mjd'][j], format='mjd', scale='utc'), location=loc)
                if len(tab) == 0 or 'RA' not in tab.colnames:
                    hit = None; break             # empty answer = no known object in the cone
                d = SkyCoord(np.asarray(tab['RA'], float) * u.deg, np.asarray(tab['DEC'], float) * u.deg).separation(c).arcsec
                k = int(np.argmin(d)); hit = dict(name=str(tab['Name'][k]), num=str(tab['Number'][k]), sep=float(d[k]),
                                                  cls=str(tab['Type'][k]), V=float(tab['V'][k]))
                break
            except RuntimeError:          # no object in the cone
                break
            except Exception as e:
                time.sleep(3 * 2 ** attempt); hit = dict(error=str(e)[:80])
        res.append(dict(a=L['a'], e=L['e'], i=L['i'], n_trk=L['n_trk'], rms=L['rms'], skybot=hit))
        log('skybot', res[-1])
    nk = sum(1 for r in res if r['skybot'] and 'name' in r['skybot'])
    return dict(n_checked=len(res), n_known=nk, rows=res)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('which', default='AB', nargs='?')
    ap.add_argument('--mjd-center', type=float, default=58784.0); ap.add_argument('--half', type=float, default=15)
    ap.add_argument('--skybot', type=int, default=25)
    a = ap.parse_args()
    fn = f'results/feasibility_{TAG}.json'
    R = json.load(open(fn)) if os.path.exists(fn) else {}
    K = load_trk(); log(f'{len(K["t1"])} tracklets loaded')
    if 'A' in a.which:
        R['A'] = test_A(K); log('A', json.dumps(R['A'])[:600]); json.dump(R, open(fn, 'w'), indent=1)
    if 'B' in a.which:
        R['B'] = test_B(K, a.mjd_center, a.half, a.skybot); json.dump(R, open(fn, 'w'), indent=1)
    log('done')


if __name__ == '__main__':
    main()
