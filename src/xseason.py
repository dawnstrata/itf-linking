"""Cross-season extension of Track C objects: do their orbits pick up ITF tracklets in other seasons?

For each object (results/trackC_objects_<date>.json):
1. Orbit family: the single-season arc fixes position, distance and angular rate, but not the radial velocity.
   For a grid of radial velocities rdot in [-v_esc, v_esc], refit the other 5 parameters (rdot held fixed) and
   keep the members with an acceptable chi^2. Members span the prediction region in other seasons.
2. Search set: every ITF tracklet with rate < RATE_MAX "/h, not space-based, outside the object's own season
   (|t - t_obj| > SEASON_GAP d). For each, the smallest separation from any family member's prediction at the
   tracklet's time (topocentric, light-time corrected).
3. Matches within SEARCH_AS are grouped by season; each season group (and every single matched tracklet) is
   refitted together with the original detections (orbitfit.prune_fit, per-site sigma). An extension counts as
   CONFIRMED when the combined fit is accepted, keeps the new tracklets, and they cover >= 2 nights in the new
   season; a single kept tracklet is a "tentative" extension.
4. Control: the same search with the search set night-rotated by +-1-3 deg (H.control_rotate), so chance
   matches are measured with the same family and radius.

usage: python src/xseason.py [objects.json]
"""
import os, sys, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pyarrow.parquet as pq
from scipy.optimize import least_squares
from scipy.stats import chi2 as C2
from geometry import GM, observer_helio, radec_to_unit_ecl, elements, propagate, C_AU_D
import heliolinc as H, orbitfit as F
from window import load_trk, sigma_of, det_index

TAG = '2026-12-19'
RATE_MAX, SEASON_GAP, SEARCH_AS = 8.0, 120.0, 300.0
N_RDOT = 25
AS = 206264.806


def detections(trks):
    tb = pq.read_table(f'data/derived/itf_{TAG}.parquet', columns=['trk', 'mjd', 'ra', 'dec', 'mag', 'obs', 'note2', 'sx', 'sy', 'sz'],
                       filters=[('trk', 'in', list(map(int, trks)))])
    D = {c: tb.column(c).to_numpy(zero_copy_only=False) for c in tb.column_names}
    o = np.argsort(D['trk'], kind='stable'); D = {k: v[o] for k, v in D.items()}
    D['O'] = observer_helio(D['mjd'], D['obs'], D['sx'], D['sy'], D['sz'])
    D['u'] = radec_to_unit_ecl(D['ra'], D['dec'])
    D['night'] = H.night_of(D['mjd'], D['obs'])
    D['sig'] = sigma_of(D['obs'], TAG)
    return D


def wres(st, tref, t, O, u, sig):
    te = F.emission_times(st, tref, t, O)
    return F.residuals(st, tref, te, O, u) / np.r_[sig, sig]


def family(state, tref, D):
    """Orbits with fixed radial velocity over a grid in [-v_esc, v_esc], others refitted; acceptable ones kept."""
    x0 = np.array(state[:3]); r = np.linalg.norm(x0); rh = x0 / r
    vesc = np.sqrt(2 * GM / r)
    t, O, u, sig = D['mjd'], D['O'], D['u'], D['sig']
    dof = max(2 * len(t) - 5, 1)
    fam = []
    v0 = np.array(state[3:])
    for rd in np.linspace(-0.98 * vesc, 0.98 * vesc, N_RDOT):
        vt0 = v0 - (v0 @ rh) * rh
        # parameters: dx (3), tangential velocity (2 comps in the plane normal to rh)
        e1 = np.cross([0, 0, 1.0], rh); e1 /= np.linalg.norm(e1); e2 = np.cross(rh, e1)
        p0 = np.r_[0, 0, 0, vt0 @ e1, vt0 @ e2]

        def st_of(p):
            return np.r_[x0 + p[:3], p[3] * e1 + p[4] * e2 + rd * rh]
        try:
            res = least_squares(lambda p: wres(st_of(p), tref, t, O, u, sig), p0, method='lm', max_nfev=300,
                                x_scale=np.r_[np.full(3, r * 1e-3), 1e-4, 1e-4])
        except Exception:
            continue
        st = st_of(res.x)
        if np.linalg.norm(st[3:]) ** 2 >= 2 * GM / np.linalg.norm(st[:3]):
            continue
        c2 = float(np.sum(res.fun ** 2))
        if C2.sf(c2, dof) >= 1e-3:
            fam.append((st, c2))
    return fam


def predict_dirs(st, tref, t, O):
    te = F.emission_times(st, tref, t, O)
    return F.predict(st, tref, te, O)


def search(fam, tref, S, t_obj):
    far = np.abs(S['tm'] - t_obj) > SEASON_GAP
    idx = np.nonzero(far)[0]
    if not len(idx) or not fam:
        return np.zeros(0, int), np.zeros(0)
    # cheap pre-cut: the family centre's prediction within 10 deg
    best = np.full(len(idx), np.inf)
    for st, _ in fam:
        p = predict_dirs(st, tref, S['tm'][idx], S['O'][idx])
        sep = np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i', p, S['U'][idx]), -1, 1))) * 3600
        best = np.minimum(best, sep)
    m = best < SEARCH_AS
    return idx[m], best[m]


def refit_with(state, tref, Dorig, new_trks, rot=None):
    Dn = detections(new_trks)
    if rot is not None:                      # control: rotate the new detections like their tracklets
        a = np.array([rot[int(t)] for t in Dn['trk']])
        Dn['u'] = H.rot_z(Dn['u'], a)
    D = {k: np.concatenate([Dorig[k], Dn[k]]) for k in Dorig}
    o = np.argsort(D['trk'], kind='stable'); D = {k: v[o] for k, v in D.items()}
    f, keep = F.prune_fit(np.array(state), tref, D['mjd'], D['O'], D['u'], D['trk'], D['night'], D['sig'])
    if f is None or not f.get('accepted'):
        return None
    kt = set(np.unique(D['trk'][keep]).tolist())
    new_kept = sorted(kt & set(map(int, new_trks)))
    nn = len(np.unique(D['night'][keep][np.isin(D['trk'][keep], new_kept)])) if new_kept else 0
    el = elements(f['state'][None, :3], f['state'][None, 3:])
    return dict(new_kept=new_kept, new_nights=int(nn), rms=f['rms'], p=f['p'], n_det=int(keep.sum()),
                arc_d=float(np.ptp(D['mjd'][keep])), a=float(el['a'][0]), e=float(el['e'][0]), i=float(el['i'][0]),
                q=float(el['q'][0]), r_tref=float(np.linalg.norm(f['state'][:3])), state=f['state'].tolist(),
                orig_kept=bool(set(map(int, Dorig['trk'])) <= kt))


def build_search_set(K, control=False):
    m = (K['rate'] < RATE_MAX) & (K['note2'] != 'S') & ((K['t2'] - K['t1']) * 24 >= 0.25)
    idx = np.nonzero(m)[0]
    KS = {k: v[idx] for k, v in K.items()}
    ang = np.zeros(len(idx))
    if control:
        K0 = KS; KS = H.control_rotate(KS, seed=7)
        ang = np.arctan2(KS['u1'][:, 1], KS['u1'][:, 0]) - np.arctan2(K0['u1'][:, 1], K0['u1'][:, 0])
    U = KS['u1'] + KS['u2']; U /= np.linalg.norm(U, axis=1, keepdims=True)
    return dict(trk=KS['trk'], tm=0.5 * (KS['t1'] + KS['t2']), O=0.5 * (KS['o1'] + KS['o2']), U=U,
                night=H.night_of(KS['t1'], KS['obs']), obs=KS['obs'], mag=KS['mag'], ang=ang)


def main(fn='results/trackC_objects_2026-12-23.json'):
    rows = json.load(open(fn))
    K = load_trk()
    sets = dict(real=build_search_set(K), control=build_search_set(K, control=True))
    print('search set', len(sets['real']['trk']), 'tracklets (rate <', RATE_MAX, '"/h)', flush=True)
    out = []
    for k, row in enumerate(rows):
        t0 = time.time()
        D = detections(row['trks'])
        tref = float(row['win'])
        fam = family(row['state'], tref, D)
        rec = dict(obj=k, r_bk=row['r_bk'], win=tref, trks=row['trks'], n_family=len(fam))
        for lab, S in sets.items():
            hits, sep = search(fam, tref, S, np.mean(D['mjd']))
            hits = [h for h in hits if int(S['trk'][h]) not in set(row['trks'])]
            res = []
            if hits:
                ht = np.array([int(S['trk'][h]) for h in hits])
                seas = np.round((S['tm'][hits] - tref) / 365.25).astype(int)
                tried = set()
                for sv in np.unique(seas):
                    grp = ht[seas == sv]
                    for cand in [list(grp)] + [[x] for x in grp]:
                        key = tuple(sorted(cand))
                        if key in tried or len(cand) > 15:
                            continue
                        tried.add(key)
                        rot = {int(S['trk'][h]): S['ang'][h] for h in hits} if lab == 'control' else None
                        rf = refit_with(row['state'], tref, D, cand, rot)
                        if rf and rf['new_kept'] and rf['orig_kept']:
                            rf['season_offset_yr'] = int(sv); res.append(rf)
            rec[lab] = dict(n_region=len(hits), sep_min=float(np.min(sep)) if len(sep) else None, extensions=res)
        for lab in ('real', 'control'):
            ex = rec[lab]['extensions']
            rec[lab]['status'] = 'confirmed' if any(x['new_nights'] >= 2 for x in ex) else ('tentative' if ex else 'none')
        rec['status'] = rec['real']['status']
        out.append(rec)
        print(f"{k:2d} r={row['r_bk']:5.1f} family={len(fam):2d} region real={rec['real']['n_region']:4d} "
              f"ctrl={rec['control']['n_region']:4d} ext={len(rec['real']['extensions'])} -> {rec['status']} "
              f"| control ext={len(rec['control']['extensions'])} -> {rec['control']['status']} "
              f"({time.time() - t0:.0f}s)", flush=True)
        json.dump(out, open('results/xseason_2026-12-23.json.tmp', 'w'), indent=0)
        os.replace('results/xseason_2026-12-23.json.tmp', 'results/xseason_2026-12-23.json')


if __name__ == '__main__':
    main(*sys.argv[1:])
