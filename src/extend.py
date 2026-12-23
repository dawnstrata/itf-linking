"""Hold-out / extension test for a vetted link: does the orbit predict further ITF tracklets?

For the link's free (unusual) orbit and its best constrained (bound / prograde) orbit, predict the position and
rate at the first epoch of every ITF tracklet within +-HALF days of the window centre (topocentric, light-time
corrected), and list tracklets within MATCH_AS arcsec whose rate and position angle also agree. A real unusual
object should gain tracklets under its own orbit and not under the constrained one.

usage: python src/extend.py <run> <window-key> <trk,trk,...> [--half 45]
"""
import os, sys, json, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import heliolinc as H, orbitfit as F, vet
from window import load_window, det_index
from vetrun import vet_sigma

MATCH_AS, RATE_TOL, PA_TOL = 120.0, 0.25, 15.0      # arcsec; fractional rate; degrees


def sky_rate(state, tref, t1, t2, O1, O2):
    p1 = F.predict(state, tref, F.emission_times(state, tref, t1, O1), O1)
    p2 = F.predict(state, tref, F.emission_times(state, tref, t2, O2), O2)
    return p1, p2


def angle_rate_pa(u1, u2, dt):
    """Rate (arcsec/h) and position angle (deg) between two unit vectors in ecliptic frame (approximate)."""
    from geometry import unit_ecl_to_radec
    ra1, de1 = [np.ravel(x) for x in unit_ecl_to_radec(u1)]
    ra2, de2 = [np.ravel(x) for x in unit_ecl_to_radec(u2)]
    dra = ((ra2 - ra1 + 180) % 360 - 180) * np.cos(np.radians(de1)); dde = de2 - de1
    return np.hypot(dra, dde) * 3600 / (dt * 24), np.degrees(np.arctan2(dra, dde)) % 360


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('key'); ap.add_argument('trks')
    ap.add_argument('--half', type=float, default=45.0); a = ap.parse_args()
    c = float(a.key); trks = [int(x) for x in a.trks.split(',')]
    W = json.load(open(f'runs/{a.run}/win_{a.key}.json'))
    L = [x for x in W['real']['links'] if sorted(x['trks']) == sorted(trks)][0]
    K, D = load_window(c, 15.0)
    pos = {t: i for i, t in enumerate(K['trk'])}
    ii = det_index(D, np.array(trks)); Ks = {k: v[[pos[t] for t in trks]] for k, v in K.items()}
    st = np.array(L['state'])
    kinds = [k for k, cond in (('bound', L['e'] > 1), ('prograde', L['i'] > 90)) if cond]
    orbits = {'free': st}
    for k in kinds:
        s = vet.significance(st, c, D['mjd'][ii], D['O'][ii], D['u'][ii], k, Ks, sig=vet_sigma(D['obs'][ii]))
        if s.get('state_constrained') is not None:
            orbits[k] = np.array(s['state_constrained'])
        print(f"{k}: dchi2 = {s['dchi2']}")
    KX, _ = load_window(c, a.half)
    keep = ~np.isin(KX['trk'], trks); KX = {k: v[keep] for k, v in KX.items()}
    dt = KX['t2'] - KX['t1']
    obs_rate, obs_pa = angle_rate_pa(KX['u1'], KX['u2'], dt)
    out = {}
    for name, s in orbits.items():
        p1, p2 = sky_rate(s, c, KX['t1'], KX['t2'], KX['o1'], KX['o2'])
        sep = np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i', p1, KX['u1']), -1, 1))) * 3600
        pr, ppa = angle_rate_pa(p1, p2, dt)
        dpa = np.abs((obs_pa - ppa + 180) % 360 - 180)
        m = (sep < MATCH_AS) & (np.abs(obs_rate / pr - 1) < RATE_TOL) & (dpa < PA_TOL)
        near = np.argsort(sep)[:3]
        out[name] = dict(n_match=int(m.sum()), matches=[dict(trk=int(KX['trk'][j]), t=float(KX['t1'][j]), obs=str(KX['obs'][j]),
                         sep_as=float(sep[j]), rate=float(obs_rate[j]), pred_rate=float(pr[j]), dpa=float(dpa[j]),
                         mag=float(KX['mag'][j])) for j in np.where(m)[0]],
                         nearest_as=[round(float(sep[j]), 1) for j in near])
        print(name, 'matches:', out[name]['n_match'], 'nearest (arcsec):', out[name]['nearest_as'])
        for x in out[name]['matches']:
            print('   ', x)
    fn = f'runs/{a.run}/extend_{a.key}.json'
    json.dump(dict(trks=trks, half=a.half, orbits={k: v.tolist() for k, v in orbits.items()}, result=out),
              open(fn, 'w'), indent=1)


if __name__ == '__main__':
    main()
