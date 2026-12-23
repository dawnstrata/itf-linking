"""Vet the accepted links of a run: unusual-orbit significance, plausibility, provenance -> runs/<run>/vetted.json.

For every accepted link (real and control) with e > 1 (test 'bound') or i > 90 deg (test 'prograde'):
  dchi2 from vet.significance (constrained minus free), implied v_inf (km/s), geocentric distance, surveys, arc.
A link is an "unusual-orbit candidate" only if: dchi2 >= vet.DCHI2_MIN (per-site sigma), v_inf <= VINF_MAX,
>= MIN_NIGHTS nights, no detection near a giant planet, and no SkyBoT object (satellites included) within 10".
The same flags are computed for control links, whose candidate count is the chance rate for the class.

usage: python src/vetrun.py <run>
"""
import os, sys, json, glob, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import heliolinc as H, vet
from window import load_window, det_index, control_detections
from geometry import sun_earth_helio, elements

VINF_MAX = 100.0      # km/s: far above known ISOs (26, 32, 58 km/s); faster is treated as implausible
SIG_UNKNOWN = 1.0     # arcsec: vetting sigma for sites without a noise estimate (acceptance keeps its default)
# planetary satellites are not identified by the MPC and stay in the ITF (Himalia was the first "candidate",
# 2026-12-23): flag any link with a detection within this many degrees of a giant planet
PLANET_RADIUS_DEG = dict(jupiter=3.0, saturn=2.0, uranus=0.5, neptune=0.5, mars=0.2)
_SIGOBS = json.load(open(sorted(glob.glob('results/sigma_obs_*.json'))[-1]))['by_obs']


def vet_sigma(obs):
    return np.array([(_SIGOBS.get(str(o)) or {}).get('sigma', SIG_UNKNOWN) for o in obs], float)


def near_planet(mjd, u):
    """Name and separation (deg) of the closest giant planet within PLANET_RADIUS_DEG of any detection, else None."""
    from astropy.coordinates import get_body, SkyCoord
    from astropy.time import Time
    from geometry import unit_ecl_to_radec
    import astropy.units as un
    ra, dec = unit_ecl_to_radec(u)
    c = SkyCoord(np.ravel(ra) * un.deg, np.ravel(dec) * un.deg)
    best = None
    for name, rad in PLANET_RADIUS_DEG.items():
        pl = get_body(name, Time(mjd, format='mjd', scale='utc'))
        sep = SkyCoord(pl.ra, pl.dec).separation(c).deg      # geocentric is enough at these radii
        if sep.min() < rad and (best is None or sep.min() < best[1]):
            best = (name, float(sep.min()))
    return best


def skybot_known(mjd, u, obs, radius_as=60):
    """Closest SkyBoT object (any class, satellites included) to the first detection; None if the cone is empty."""
    from astroquery.imcce import Skybot
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from geometry import unit_ecl_to_radec
    import astropy.units as un
    ra, dec = unit_ecl_to_radec(u[:1])
    c = SkyCoord(float(np.ravel(ra)[0]) * un.deg, float(np.ravel(dec)[0]) * un.deg)
    for a in range(4):
        try:
            tab = Skybot.cone_search(c, radius_as * un.arcsec, Time(mjd[0], format='mjd', scale='utc'), location=str(obs[0]))
            if len(tab) == 0 or 'RA' not in tab.colnames:
                return None
            d = SkyCoord(np.asarray(tab['RA'], float) * un.deg, np.asarray(tab['DEC'], float) * un.deg).separation(c).arcsec
            k = int(np.argmin(d))
            return dict(name=str(tab['Name'][k]), cls=str(tab['Type'][k]), sep_as=float(d[k]), V=float(tab['V'][k]))
        except RuntimeError:
            return None
        except Exception as e:
            err = str(e)[:80]; time.sleep(3 * 2 ** a)
    return dict(error=err)


def main(run):
    out = {}
    fn = f'runs/{run}/vetted.json'
    if os.path.exists(fn):
        out = json.load(open(fn))
    for wf in sorted(glob.glob(f'runs/{run}/win_*.json')):
        key = wf.split('win_')[1][:-5]
        W = json.load(open(wf))
        todo = {lab: [a for a in W[lab]['links'] if a['e'] > 1 or a['i'] > 90] for lab in ('real', 'control')}
        if key in out or not (todo['real'] or todo['control']):
            out.setdefault(key, dict(n_real=len(W['real']['links']), n_ctrl=len(W['control']['links']), rows=[]))
            continue
        c = W['center']; K, D = load_window(c, 15.0)
        rows = []
        for lab in ('real', 'control'):
            KK, DD = K, D
            if lab == 'control':
                KK = H.control_rotate(K, seed=int(c) % 100000); DD = control_detections(K, KK, D)
            pos = {t: i for i, t in enumerate(KK['trk'])}
            E = sun_earth_helio(np.array([c]))[0]
            for a in todo[lab]:
                ii = det_index(DD, np.array(a['trks']))
                Ks = {k: v[[pos[t] for t in a['trks']]] for k, v in KK.items()}
                args = (c, DD['mjd'][ii], DD['O'][ii], DD['u'][ii])
                st = np.array(a['state'])
                tests = [k for k, cond in (('bound', a['e'] > 1), ('prograde', a['i'] > 90)) if cond]
                sv = vet_sigma(DD['obs'][ii])
                sig = {k: vet.significance(st, *args, k, Ks, sig=sv) for k in tests}
                for s in sig.values():
                    s.pop('state_constrained', None)
                vinf = elements(st[None, :3], st[None, 3:])['vinf'][0]
                planet = near_planet(DD['mjd'][ii], DD['u'][ii])
                cand = all(s['significant'] for s in sig.values()) and (not np.isfinite(vinf) or vinf <= VINF_MAX) \
                    and a['n_nights'] >= H.MIN_NIGHTS and planet is None
                known = skybot_known(DD['mjd'][ii], DD['u'][ii], DD['obs'][ii]) if cand else None
                if known and 'name' in known and known['sep_as'] < 10:
                    cand = False
                rows.append(dict(sample=lab, trks=a['trks'], e=a['e'], i=a['i'], q=a['q'], a=a['a'],
                                 vinf_kms=None if not np.isfinite(vinf) else float(vinf),
                                 geo_au=float(np.linalg.norm(st[:3] - E)), arc_d=a['arc_d'], n_nights=a['n_nights'],
                                 rms=a['rms'], p=a.get('p'), obs=a.get('obs'), tests=sig, near_planet=planet, skybot=known,
                                 candidate=bool(cand)))
        out[key] = dict(n_real=len(W['real']['links']), n_ctrl=len(W['control']['links']), rows=rows)
        json.dump(out, open(fn + '.tmp', 'w'), indent=0); os.replace(fn + '.tmp', fn)
        print(time.strftime('%H:%M:%S'), key, f"{len(rows)} unusual, {sum(r['candidate'] for r in rows)} pass", flush=True)
    json.dump(out, open(fn + '.tmp', 'w'), indent=0); os.replace(fn + '.tmp', fn)
    R = [r for w in out.values() for r in w['rows']]
    for lab in ('real', 'control'):
        rr = [r for r in R if r['sample'] == lab]
        print(f"{run} {lab}: unusual fits {len(rr)}, passing all vets {sum(r['candidate'] for r in rr)}")


if __name__ == '__main__':
    main(sys.argv[1])
