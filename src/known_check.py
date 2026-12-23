"""Known-object check of linked objects against JPL's Small-Body Identification API (sb_ident, current orbits of
all numbered and unnumbered objects, with ephemeris uncertainties).

For every tracklet of an object: query a FOV (default 1 deg half-width) at the first detection's time and site,
keep catalogued objects moving slower than RATE_MAX "/h (TNO-like), and report their offset from our detection
in units of their ephemeris uncertainty. A known object is a match if it is within max(30", 3 sigma) on all
queried epochs.

usage: python src/known_check.py <trk,trk,...> [<label>]
"""
import os, sys, json, time, urllib.request, urllib.parse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pyarrow.parquet as pq
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u

API = 'https://ssd-api.jpl.nasa.gov/sb_ident.api'
HW, RATE_MAX = 1.0, 8.0


def sexa(ra, dec):
    c = SkyCoord(ra * u.deg, dec * u.deg)
    h, m, s = c.ra.hms; sg = '-' if dec < 0 else ''
    d, dm, ds = abs(c.dec.dms[0]), abs(c.dec.dms[1]), abs(c.dec.dms[2])
    return f'{int(h):02d}-{int(m):02d}-{s:05.2f}', f'{sg}{int(d):02d}-{int(dm):02d}-{ds:04.1f}'


def query(obs, mjd, ra, dec):
    rs, ds = sexa(ra, dec)
    q = dict(**{'mpc-code': obs, 'obs-time': Time(mjd, format='mjd').utc.strftime('%Y-%m-%d_%H:%M:%S'),
                'fov-ra-center': rs, 'fov-dec-center': ds, 'fov-ra-hwidth': HW, 'fov-dec-hwidth': HW})
    url = API + '?' + urllib.parse.urlencode(q)
    for a in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'itf-linking/0.1'}), timeout=180) as r:
                return json.loads(r.read())
        except Exception as e:
            err = e; time.sleep(5 * 2 ** a)
    raise RuntimeError(err)


def main(trks, label='obj'):
    trks = [int(x) for x in trks.split(',')]
    tb = pq.read_table('data/derived/itf_2026-12-19.parquet', columns=['trk', 'mjd', 'ra', 'dec', 'obs'],
                       filters=[('trk', 'in', trks)])
    T = {c: tb.column(c).to_numpy(zero_copy_only=False) for c in tb.column_names}
    out = []
    for t in trks:
        j = np.nonzero(T['trk'] == t)[0][0]
        J = query(str(T['obs'][j]), float(T['mjd'][j]), float(T['ra'][j]), float(T['dec'][j]))
        f = J.get('fields_first', []); rows = J.get('data_first_pass', [])
        ix = {k: f.index(k) for k in f}
        me = SkyCoord(T['ra'][j] * u.deg, T['dec'][j] * u.deg)
        slow = []
        for r in rows:
            try:
                rr = np.hypot(float(r[ix['RA rate ("/h)']]), float(r[ix['Dec rate ("/h)']]))
            except ValueError:
                continue
            if rr > RATE_MAX:
                continue
            c = SkyCoord(r[ix['Astrometric RA (hh:mm:ss)']], r[ix['Astrometric Dec (dd mm\'ss")']].replace("'", ' ').replace('"', ''),
                         unit=(u.hourangle, u.deg))
            sep = float(c.separation(me).arcsec)
            err = float(np.hypot(float(r[ix['Est. error RA (")']]), float(r[ix['Est. error Dec (")']])))
            slow.append(dict(name=r[0], sep_as=round(sep, 1), err_as=round(err, 1), V=r[ix['Visual magnitude (V)']], rate=round(rr, 2)))
        slow.sort(key=lambda x: x['sep_as'])
        out.append(dict(trk=t, obs=str(T['obs'][j]), mjd=float(T['mjd'][j]), n_fov=len(rows), slow=slow))
        print(f"{label} trk {t} {T['obs'][j]} {Time(T['mjd'][j], format='mjd').iso[:16]}: {len(rows)} objects in FOV, "
              f"{len(slow)} slow; nearest slow: {slow[:3]}", flush=True)
    names = [set(x['name'] for x in o['slow'] if x['sep_as'] < max(30, 3 * x['err_as'])) for o in out]
    match = set.intersection(*names) if names else set()
    print(f'{label}: known object consistent at all epochs: {sorted(match) if match else "none"}')
    json.dump(dict(label=label, trks=trks, epochs=out, match=sorted(match)), open(f'results/known_check_{label}.json', 'w'), indent=1)


if __name__ == '__main__':
    main(*sys.argv[1:])
