"""Injection-recovery harness: synthetic populations observed only where real surveys reported ITF tracklets.

Survey model (from the real ITF itself, per MPC observatory code):
  coverage   a synthetic object is "visited" by survey X on night N if a real X tracklet from that night lies
             within R_COV(X) deg of the object (real tracklets trace the survey's footprint that night);
  depth      V <= m_lim(X), the 95th percentile of X's ITF tracklet magnitudes;
  reporting  sky rate within X's 1st-99.5th percentile of ITF tracklet rates (surveys do not report movers they
             cannot see as moving, nor heavily trailed ones);
  fill       detected with probability FILL per visit (chip gaps, weather inside the footprint, pipeline losses);
  cadence    the synthetic tracklet copies the nearest real tracklet's span and number of detections (<= 6);
  noise      Gaussian, sigma(X) from results/sigma_obs_<tag>.json (>= 0.1"); magnitudes with 0.1 mag noise.
Codes 705 and 309 (RA-corrupted in the ITF; see STATUS.md) and space-based tracklets are excluded.

Populations (truth in data/inject/<name>/truth.json):
  iso      hyperbolic: snapshots at each window centre (+-10 d), position uniform in a sphere of R_ISO au,
           |v_inf| from the local stellar velocity distribution, isotropic directions; weight = v(r)/v_inf
           (gravitational focusing of the density); H uniform in [14, 23].
  retro    bound retrograde: a in [1, 6] au, e in [0, 0.5], i in [95, 175] deg; H uniform in [14, 22].
  distant  r log-uniform in [30, 1000] au, |beta| <= 30 deg, bound random velocity, observed over 1998-2026;
           V at opposition uniform in [18, 26].

usage: python src/inject.py make <name> --pop iso|retro|distant [--n-per-window 20 | --n 4000] [--seed 1]
       then run a track with ITF_INJECT=data/inject/<name> (window.load_trk/read_dets merge the files).
"""
import os, sys, json, argparse, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pyarrow as pa, pyarrow.parquet as pq
from scipy.spatial import cKDTree
from geometry import GM, observer_helio, propagate, C_AU_D, unit_ecl_to_radec, radec_to_unit_ecl
import heliolinc as H

TAG = '2026-12-19'
ID0 = 50_000_000
FILL = 0.8
R_COV_DEG = {'T09': 0.75, 'X05': 1.2, 'F51': 1.5, 'F52': 1.5, 'G96': 1.1, '703': 1.5, 'I41': 1.8, 'T05': 2.5,
             'T08': 2.5, 'M22': 2.5, 'W68': 2.5, 'R17': 2.5, 'W84': 1.0, '691': 0.4, '568': 0.5, '807': 0.5}
R_COV_DEFAULT = 0.7
EXCLUDE = {'705', '309'}
# wide surveys: "ideal" coverage = everything they could reach that night (dec range and minimum solar elongation
# of that night's real tracklets); the ITF alone is far too sparse to trace their footprints (median 50 F51 and
# 26 G96 unlinked tracklets per night, ~1 for ATLAS). Other codes keep the field-proximity proxy.
WIDE = {'F51', 'F52', 'G96', '703', 'E12', 'I41', 'T05', 'T08', 'M22', 'W68', 'R17', 'X05', '704', '691', 'C51'}
KM_S = 1 / 1731.456836805          # km/s -> au/d
R_ISO, R_ISO_MIN = 8.0, 0.3
TSCALE = np.radians(1.0) / 5.0     # 1 deg per 5 days in the 4-D tree


# ------------------------------------------------------------------------------------------ survey model
def survey_model(K):
    sig = json.load(open(f'results/sigma_obs_{TAG}.json'))
    ok = (K['note2'] != 'S') & ~np.isin(K['obs'], list(EXCLUDE)) & ((K['t2'] - K['t1']) * 24 >= 0.25)
    obs = K['obs'][ok]
    M = {}
    for o in np.unique(obs):
        m = ok & (K['obs'] == o)
        mags = K['mag'][m]; mags = mags[np.isfinite(mags)]
        rates = K['rate'][m]; rates = rates[np.isfinite(rates)]
        if len(rates) < 20:
            continue
        M[str(o)] = dict(m_lim=float(np.percentile(mags, 95)) if len(mags) > 20 else 21.0,
                         rmin=float(np.percentile(rates, 1)), rmax=float(np.percentile(rates, 99.5)),
                         sigma=max(float((sig['by_obs'].get(str(o)) or {}).get('sigma', 0.5)), 0.1),
                         rcov=np.radians(R_COV_DEG.get(str(o), R_COV_DEFAULT)))
    keep = ok & np.isin(K['obs'], list(M))
    idx = np.nonzero(keep)[0]
    U = K['u1'][idx] + K['u2'][idx]; U /= np.linalg.norm(U, axis=1, keepdims=True)
    tm = 0.5 * (K['t1'][idx] + K['t2'][idx])
    tree = cKDTree(np.hstack([U, (tm * TSCALE)[:, None]]))
    # survey-night table for the wide surveys
    Om = 0.5 * (K['o1'][idx] + K['o2'][idx])
    el = np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i', U, -Om / np.linalg.norm(Om, axis=1, keepdims=True)), -1, 1)))
    dec = np.degrees(np.arcsin(np.clip(U @ np.array([0, -np.sin(np.radians(23.4392911)), np.cos(np.radians(23.4392911))]), -1, 1)))
    w = np.isin(K['obs'][idx], list(WIDE))
    nights = H.night_of(K['t1'][idx][w], K['obs'][idx][w])
    key = np.char.add(K['obs'][idx][w].astype(str), np.char.add('|', nights.astype(int).astype(str)))
    uk, inv = np.unique(key, return_inverse=True)
    SN = dict(obs=np.array([k.split('|')[0] for k in uk]), t=np.zeros(len(uk)), dmin=np.zeros(len(uk)),
              dmax=np.zeros(len(uk)), elmin=np.zeros(len(uk)), rep=np.zeros(len(uk), int))
    o = np.argsort(inv, kind='stable'); bounds = np.r_[0, np.cumsum(np.bincount(inv))]
    wi = np.nonzero(w)[0]
    for j in range(len(uk)):
        sel = wi[o[bounds[j]:bounds[j + 1]]]
        SN['t'][j] = np.median(tm[sel]); SN['dmin'][j] = dec[sel].min() - 3; SN['dmax'][j] = dec[sel].max() + 3
        SN['elmin'][j] = max(el[sel].min() - 3, 40.0); SN['rep'][j] = idx[sel[len(sel) // 2]]
    return M, idx, U, tm, tree, max(v['m_lim'] for v in M.values()), SN


# ------------------------------------------------------------------------------------------ orbits
def kep_to_state(a, e, i, node, peri, M0):
    E = M0.copy() if np.ndim(M0) else np.array(M0)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M0) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    r = a * (1 - e * np.cos(E)); p = a * (1 - e ** 2)
    xo = np.array([r * np.cos(nu), r * np.sin(nu), 0.0])
    vo = np.sqrt(GM / p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
    cO, sO, ci, si, cw, sw = np.cos(node), np.sin(node), np.cos(i), np.sin(i), np.cos(peri), np.sin(peri)
    R = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                  [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                  [sw * si, cw * si, ci]])
    return R @ xo, R @ vo


def rand_unit(rng):
    v = rng.normal(size=3); return v / np.linalg.norm(v)


def vinf_sample(rng):
    """|v_inf| (km/s): Sun-relative velocity of local field stars (velocity ellipsoid 35/25/20 km/s about the
    reflex of the solar peculiar motion 11.1/12.2/7.3 km/s)."""
    return float(np.linalg.norm(rng.normal([11.1, 12.24, 7.25], [35.0, 25.0, 20.0])))


def phase_mag(Hm, X, O, G=0.15):
    r = np.linalg.norm(X, axis=-1); d = np.linalg.norm(X - O, axis=-1)
    cosa = np.einsum('...i,...i->...', X, X - O) / (r * d)
    al = np.arccos(np.clip(cosa, -1, 1))
    p1 = np.exp(-3.33 * np.tan(al / 2) ** 0.63); p2 = np.exp(-1.87 * np.tan(al / 2) ** 1.22)
    return Hm + 5 * np.log10(r * d) - 2.5 * np.log10((1 - G) * p1 + G * p2)


def topo(x0, v0, t0, t, O):
    te = t.copy()
    for _ in range(3):
        X, _ = propagate(np.repeat(x0[None], len(t), 0), np.repeat(v0[None], len(t), 0), te - t0)
        te = t - np.linalg.norm(X - O, axis=1) / C_AU_D
    u = X - O; u /= np.linalg.norm(u, axis=1, keepdims=True)
    return u, X


# ------------------------------------------------------------------------------------------ observing
def observe(rng, obj, K, SM, t_lo, t_hi, step, mode='ideal'):
    M, idx, U, tm, tree, _, SN = SM
    x0, v0, t0, Hm = obj['x0'], obj['v0'], obj['t0'], obj['H']
    tg = np.arange(t_lo, t_hi + step, step)
    Og = observer_helio(tg, np.array(['500'] * len(tg)))
    ug, Xg = topo(x0, v0, t0, tg, Og)
    Vg = phase_mag(Hm, Xg, Og)
    if np.min(Vg) > SM[5] + 0.5:          # fainter than every survey everywhere: skip
        return []
    # candidate real tracklets near the path (radius: largest coverage + motion over half a step)
    mot = np.r_[np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i', ug[1:], ug[:-1]), -1, 1))), 0]
    rad = np.radians(2.6 + mot.max()) + TSCALE * step / 2
    cand = set()
    for nb in tree.query_ball_point(np.hstack([ug, (tg * TSCALE)[:, None]]), rad):
        cand.update(nb)
    if not cand:
        return []
    cand = np.array(sorted(cand))
    ci = idx[cand]
    obs = K['obs'][ci]; t1 = K['t1'][ci]; t2 = K['t2'][ci]
    night = H.night_of(t1, obs)
    # exact topocentric direction at each candidate's mid time, from its own site
    tmid = 0.5 * (t1 + t2)
    Om = observer_helio(tmid, obs)
    um, Xm = topo(x0, v0, t0, tmid, Om)
    sep = np.arccos(np.clip(np.einsum('ij,ij->i', um, U[cand]), -1, 1))
    rcov = np.array([M[o]['rcov'] for o in obs])
    good = sep < rcov
    visits = {}                                   # (obs, night) -> (t1, t2, n, proxy_flag)
    for j in np.nonzero(good)[0][np.argsort(sep[good])]:
        key = (str(obs[j]), int(night[j]))
        if key not in visits:
            visits[key] = (t1[j], t2[j], int(K['n'][ci[j]]), True)
    if mode == 'ideal':
        sn = np.nonzero((SN['t'] >= t_lo - 0.5) & (SN['t'] <= t_hi + 0.5))[0]
        if len(sn):
            Os = observer_helio(SN['t'][sn], np.array(['500'] * len(sn)))
            us, _ = topo(x0, v0, t0, SN['t'][sn], Os)
            el = np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i', us, -Os / np.linalg.norm(Os, axis=1, keepdims=True)), -1, 1)))
            dec = np.degrees(np.arcsin(np.clip(us @ np.array([0, -np.sin(np.radians(23.4392911)), np.cos(np.radians(23.4392911))]), -1, 1)))
            okv = (el >= SN['elmin'][sn]) & (dec >= SN['dmin'][sn]) & (dec <= SN['dmax'][sn])
            for j in sn[okv]:
                r = SN['rep'][j]; o = str(SN['obs'][j])
                key = (o, int(H.night_of(np.array([K['t1'][r]]), np.array([o]))[0]))
                if key not in visits:
                    visits[key] = (K['t1'][r], K['t2'][r], int(K['n'][r]), False)
    # one batched observer-position call per object (astropy per-call overhead dominates otherwise)
    vl = []
    for (o, nt), (a1, a2, nn, proxy) in visits.items():
        if o not in M:
            continue
        # cheap pre-cut with the geocentric grid: skip visits clearly too faint
        if np.interp(0.5 * (a1 + a2), tg, Vg) > M[o]['m_lim'] + 0.5:
            continue
        n = int(min(max(nn, 2), 6))
        vl.append((o, np.linspace(a1, a2, n), proxy))
    out = []
    if not vl:
        return out
    Tall = np.concatenate([v[1] for v in vl]); Sall = np.concatenate([[v[0]] * len(v[1]) for v in vl])
    Oall = observer_helio(Tall, Sall)
    k0 = 0
    for o, tt, proxy in vl:
        n = len(tt); Ot = Oall[k0:k0 + n]; k0 += n
        sm = M[o]
        ut, Xt = topo(x0, v0, t0, tt, Ot)
        V = float(np.mean(phase_mag(Hm, Xt, Ot)))
        dt = (tt[-1] - tt[0]) * 24
        rate = np.degrees(np.arccos(np.clip(ut[0] @ ut[-1], -1, 1))) * 3600 / max(dt, 1e-6)
        if V > sm['m_lim'] or rate < sm['rmin'] or rate > sm['rmax'] or rng.random() > FILL:
            continue
        ut = ut + rng.normal(0, sm['sigma'] / 206264.806, ut.shape); ut /= np.linalg.norm(ut, axis=1, keepdims=True)
        out.append(dict(obs=o, t=tt, u=ut, O=Ot, mag=V + rng.normal(0, 0.1, n), V=V, rate=rate, proxy=proxy))
    return out


# ------------------------------------------------------------------------------------------ populations
def make_objects(pop, rng, args, K):
    objs = []
    if pop in ('iso', 'retro'):
        led = json.load(open('runs/trkA_v1/ledger.json'))['windows']
        centers = sorted(float(c) for c in led)
        for c in centers:
            for _ in range(args.n_per_window):
                t0 = c + rng.uniform(-10, 10)
                if pop == 'iso':
                    # importance sampling: p(r) ~ r on [R_ISO_MIN, R_ISO] instead of r^2; w_imp restores uniform density
                    r = np.sqrt(R_ISO_MIN ** 2 + rng.random() * (R_ISO ** 2 - R_ISO_MIN ** 2))
                    x = rand_unit(rng) * r
                    w_imp = (3 * r ** 2 / (R_ISO ** 3 - R_ISO_MIN ** 3)) / (2 * r / (R_ISO ** 2 - R_ISO_MIN ** 2))
                    vinf = vinf_sample(rng)
                    v = rand_unit(rng) * np.sqrt((vinf * KM_S) ** 2 + 2 * GM / r)
                    objs.append(dict(cls='iso', x0=x, v0=v, t0=t0, H=rng.uniform(14, 23), vinf=vinf,
                                     weight=float(np.linalg.norm(v) / (vinf * KM_S)), w_imp=float(w_imp), win=c))
                else:
                    a = rng.uniform(1.0, 6.0); e = rng.uniform(0, min(0.5, 1 - 0.5 / a))
                    x, v = kep_to_state(a, e, np.radians(rng.uniform(95, 175)), rng.uniform(0, 2 * np.pi),
                                        rng.uniform(0, 2 * np.pi), rng.uniform(0, 2 * np.pi))
                    objs.append(dict(cls='retro', x0=x, v0=v, t0=t0, H=rng.uniform(14, 22), a=a, e=e, win=c))
    else:
        for _ in range(args.n):
            t0 = rng.uniform(52640, 61400)
            r = float(np.exp(rng.uniform(np.log(30), np.log(1000))))
            lam = rng.uniform(0, 2 * np.pi); bet = np.arcsin(rng.uniform(-0.5, 0.5))
            n = np.array([np.cos(bet) * np.cos(lam), np.cos(bet) * np.sin(lam), np.sin(bet)])
            x = r * n
            v = rand_unit(rng) * np.sqrt(2 * GM / r) * rng.uniform(0.3, 0.95)
            Vopp = rng.uniform(18, 26)
            objs.append(dict(cls='distant', x0=x, v0=v, t0=t0, H=float(Vopp - 5 * np.log10(r * (r - 1))), r=r,
                             V_opp=Vopp))
    return objs


def make(name, pop, args):
    from window import load_trk
    rng = np.random.default_rng(args.seed)
    K = load_trk()
    assert K['trk'].max() < ID0
    t0 = time.time(); SM = survey_model(K)
    print(f'survey model: {len(SM[0])} codes, {len(SM[1])} real tracklets in the coverage tree ({time.time() - t0:.0f}s)', flush=True)
    objs = make_objects(pop, rng, args, K)
    if args.workers > 1:
        import multiprocessing as mp           # spawn (fork deadlocks with pyarrow threads); each worker rebuilds the model
        chunks = [(i, objs[i::args.workers], args.seed * 1000 + i, pop) for i in range(args.workers)]
        with mp.get_context('spawn').Pool(args.workers) as P:
            parts = P.map(_chunk, chunks)
        return _write(name, pop, args, parts)
    parts = [_chunk((0, objs, args.seed * 1000, pop), K, SM, pop)]
    return _write(name, pop, args, parts)


_G = None


def _chunk(job, K=None, SM=None, pop=None):
    import warnings; warnings.filterwarnings('ignore')
    ci, objs, seed = job[:3]
    if K is None:
        from window import load_trk
        pop = job[3]; K = load_trk(); SM = survey_model(K)
    rng = np.random.default_rng(seed)
    trows = {k: [] for k in ['trk', 'n', 't1', 't2', 'rate', 'pa', 'rms', 'mag', 'obs', 'note2'] +
             [p + c for p in ('u1', 'u2', 'o1', 'o2') for c in 'xyz']}
    drows = {k: [] for k in ['trk', 'trksub', 'mjd', 'ra', 'dec', 'mag', 'band', 'obs', 'note2', 'sig_ra', 'sx', 'sy', 'sz']}
    truth = []; base = ID0 + ci * 2_000_000; nid = base; t0 = time.time()
    for k, ob in enumerate(objs):
        if pop == 'distant':
            trs = observe(rng, ob, K, SM, 52640.0, 61400.0, 10.0)
        else:
            trs = observe(rng, ob, K, SM, ob['win'] - 15, ob['win'] + 15, 1.0)
        ids = []
        for tr in trs:
            nid += 1; ids.append(nid); n = len(tr['t'])
            for key, val in dict(trk=nid, n=n, t1=tr['t'][0], t2=tr['t'][-1], rate=tr['rate'], pa=0.0, rms=0.0,
                                 mag=float(np.mean(tr['mag'])), obs=tr['obs'], note2='').items():
                trows[key].append(val)
            for p, arr in (('u1', tr['u'][0]), ('u2', tr['u'][-1]), ('o1', tr['O'][0]), ('o2', tr['O'][-1])):
                for c, x in zip('xyz', arr):
                    trows[p + c].append(float(x))
            ra, dec = [np.ravel(z) for z in unit_ecl_to_radec(tr['u'])]
            for j in range(n):
                for key, val in dict(trk=nid, trksub=f'SYN{nid}', mjd=tr['t'][j], ra=ra[j], dec=dec[j],
                                     mag=float(tr['mag'][j]), band='V', obs=tr['obs'], note2='', sig_ra=np.nan,
                                     sx=np.nan, sy=np.nan, sz=np.nan).items():
                    drows[key].append(val)
        nn = len(set(H.night_of(np.array([trows['t1'][i - base - 1] for i in ids]),
                                np.array([trows['obs'][i - base - 1] for i in ids])).tolist())) if ids else 0
        pidx = [i for i, tr in zip(ids, trs) if tr['proxy']]
        nn_proxy = len(set(H.night_of(np.array([trows['t1'][i - base - 1] for i in pidx]),
                                      np.array([trows['obs'][i - base - 1] for i in pidx])).tolist())) if pidx else 0
        rec = {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in ob.items()}
        rec['n_nights_proxy'] = nn_proxy; rec['proxy_trks'] = pidx
        rec.update(id=k, trks=ids, n_trk=len(ids), n_nights=nn,
                   V_min=float(min(tr['V'] for tr in trs)) if trs else None,
                   surveys=sorted(set(tr['obs'] for tr in trs)))
        truth.append(rec)
        if k % 1000 == 0:
            print(f'  chunk {ci}: {k}/{len(objs)} objects, {nid - base} synthetic tracklets ({time.time() - t0:.0f}s)', flush=True)
    return trows, drows, truth


def _write(name, pop, args, parts):
    trows = {k: sum((p[0][k] for p in parts), []) for k in parts[0][0]}
    drows = {k: sum((p[1][k] for p in parts), []) for k in parts[0][1]}
    truth = sum((p[2] for p in parts), [])
    for k, t in enumerate(truth):
        t['id'] = k
    d = f'data/inject/{name}'; os.makedirs(d, exist_ok=True)
    schema_t = pq.read_schema(sorted(__import__('glob').glob(f'data/derived/trk_{TAG}/part_*.parquet'))[0])
    pq.write_table(pa.table({k: pa.array(v, type=schema_t.field(k).type) for k, v in trows.items()}), f'{d}/trk.parquet')
    schema_d = pq.read_schema(f'data/derived/itf_{TAG}.parquet')
    pq.write_table(pa.table({k: pa.array(v, type=schema_d.field(k).type) for k, v in drows.items()}), f'{d}/det.parquet')
    json.dump(dict(pop=pop, seed=args.seed, fill=FILL, r_iso=R_ISO, objects=truth), open(f'{d}/truth.json', 'w'))
    det = [t for t in truth if t['n_nights'] >= 3]
    print(f"{name}: {len(truth)} objects, {len(trows['trk'])} synthetic tracklets; {len(det)} observed on >= 3 nights")


def resummarise(name):
    """Re-derive the synthetic tracklet table from det.parquet with the SAME code that built the real one
    (tracklets.summarise: linear-fit endpoints, fitted rate and measured rms). v1 tables used raw noisy endpoints
    and rms = 0, which made distant.pool_mask assume 0.1" errors and reject slow distant objects."""
    import tracklets as TR
    d = f'data/inject/{name}'
    tb = pq.read_table(f'{d}/det.parquet')
    T = {c: tb.column(c).to_numpy(zero_copy_only=False) for c in tb.column_names}
    T['sx'] = np.nan_to_num(T['sx'].astype(float), nan=np.nan)
    ids = np.unique(T['trk'])
    parts = []
    # contiguous id blocks (one per generator chunk)
    br = np.nonzero(np.diff(ids) > 1)[0]
    for blk in np.split(ids, br + 1):
        lo, hi = int(blk[0]), int(blk[-1]) + 1
        for a in range(lo, hi, 200_000):
            S = TR.summarise(T, a, min(a + 200_000, hi))
            keep = S['n'] > 0
            parts.append({k: v[keep] for k, v in S.items()})
    S = {k: np.concatenate([p_[k] for p_ in parts]) for k in parts[0]}
    schema_t = pq.read_schema(sorted(__import__('glob').glob(f'data/derived/trk_{TAG}/part_*.parquet'))[0])
    old = pq.read_table(f'{d}/trk.parquet')
    os.replace(f'{d}/trk.parquet', f'{d}/trk_v1_rawendpoints.parquet')
    pq.write_table(pa.table({k: pa.array(S[k], type=schema_t.field(k).type) for k in schema_t.names}), f'{d}/trk.parquet')
    print(f'{name}: {len(S["trk"])} tracklets re-summarised (was {old.num_rows}); median rms {np.nanmedian(S["rms"]):.2f}"')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('name')
    ap.add_argument('--pop', default=None); ap.add_argument('--n-per-window', type=int, default=20)
    ap.add_argument('--n', type=int, default=4000); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--workers', type=int, default=1)
    a = ap.parse_args()
    if a.cmd == 'make':
        make(a.name, a.pop, a)
        resummarise(a.name)
    elif a.cmd == 'resum':
        resummarise(a.name)
