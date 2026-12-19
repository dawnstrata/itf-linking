"""Observer positions, unit vectors and two-body propagation (heliocentric, ecliptic J2000, au, days).

Frame: heliocentric ecliptic J2000. Earth/Sun from astropy's 'builtin' (ERFA epv00, ~km accuracy) by default;
set ITF_EPH=de440s to use a JPL kernel (jplephem) for production fits.
Observatory geocentric offsets from MPC parallax constants (refs/ObsCodes.html) rotated with astropy ITRS->GCRS.
Space-based observers (note2 == 'S') use the geocentric offsets given in the ITF 's' lines.
"""
import os, numpy as np
from astropy.time import Time
from astropy import units as u
from astropy.coordinates import (get_body_barycentric_posvel, solar_system_ephemeris, EarthLocation,
                                 CartesianRepresentation, ITRS, GCRS)

GM = 2.959122082855911e-4        # au^3/d^2 (k^2), Sun only
C_AU_D = 173.1446326846693       # speed of light, au/day
EPS = np.deg2rad(84381.448 / 3600)
R_EQ2EC = np.array([[1, 0, 0], [0, np.cos(EPS), np.sin(EPS)], [0, -np.sin(EPS), np.cos(EPS)]])
EARTH_R_AU = 6378.137 / 149597870.7
_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_obscodes(path=f'{_ROOT}/refs/ObsCodes.html'):
    oc = {}
    for line in open(path, encoding='latin-1'):
        if len(line) < 30 or line.startswith(('<', 'Code')):
            continue
        try:
            oc[line[:3]] = (float(line[4:13]), float(line[13:21]), float(line[21:30]))
        except ValueError:
            oc[line[:3]] = None              # space-based / roving: no fixed site
    return oc


_OC = None


def radec_to_unit_ecl(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    v = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)
    return v @ R_EQ2EC.T


def unit_ecl_to_radec(v):
    q = v @ R_EQ2EC                          # back to equatorial
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    return np.rad2deg(np.arctan2(q[..., 1], q[..., 0])) % 360, np.rad2deg(np.arcsin(np.clip(q[..., 2], -1, 1)))


def sun_earth_helio(mjd_utc):
    """Heliocentric ecliptic position (au) of the geocentre at the given UTC MJDs."""
    t = Time(mjd_utc, format='mjd', scale='utc')
    eph = os.environ.get('ITF_EPH', 'builtin')
    with solar_system_ephemeris.set(eph):
        pe, _ = get_body_barycentric_posvel('earth', t)
        ps, _ = get_body_barycentric_posvel('sun', t)
    x = (pe.xyz - ps.xyz).to(u.au).value.T
    return x @ R_EQ2EC.T


def observer_helio(mjd_utc, obs, sx=None, sy=None, sz=None):
    """Heliocentric ecliptic observer positions (au), vectorised by observatory code."""
    global _OC
    if _OC is None:
        _OC = load_obscodes()
    mjd_utc = np.asarray(mjd_utc, float); obs = np.asarray(obs)
    X = sun_earth_helio(mjd_utc)
    geo = np.zeros_like(X)
    for code in np.unique(obs):
        m = obs == code
        pc = _OC.get(code)
        if pc is None or code == '500':
            if sx is not None:                # satellite offsets (equatorial, au) from the ITF
                v = np.stack([sx[m], sy[m], sz[m]], -1)
                v = np.where(np.isfinite(v), v, 0.0)
                geo[m] = v @ R_EQ2EC.T
            continue
        lon, rc, rs = pc
        lam = np.deg2rad(lon)
        itrs_xyz = np.array([rc * np.cos(lam), rc * np.sin(lam), rs]) * EARTH_R_AU
        t = Time(mjd_utc[m], format='mjd', scale='utc')
        it = ITRS(CartesianRepresentation(np.repeat(itrs_xyz[:, None], m.sum(), 1) * u.au), obstime=t)
        g = it.transform_to(GCRS(obstime=t)).cartesian.xyz.to(u.au).value.T
        geo[m] = g @ R_EQ2EC.T
    return X + geo


# ------------------------------------------------------------------ universal-variable two-body propagation
def _stumpff(z):
    c2 = np.empty_like(z); c3 = np.empty_like(z)
    s = np.abs(z) < 0.1                     # series (error < 1e-16 for |z| < 0.1): the common short-arc case
    zs = z[s]
    c2[s] = 0.5 - zs / 24 + zs ** 2 / 720 - zs ** 3 / 40320 + zs ** 4 / 3628800 - zs ** 5 / 479001600
    c3[s] = 1 / 6 - zs / 120 + zs ** 2 / 5040 - zs ** 3 / 362880 + zs ** 4 / 39916800 - zs ** 5 / 6227020800
    p = (z >= 0.1); n = (z <= -0.1)
    sz = np.sqrt(z[p]); c2[p] = (1 - np.cos(sz)) / z[p]; c3[p] = (sz - np.sin(sz)) / sz ** 3
    sz = np.sqrt(-z[n]); c2[n] = (np.cosh(sz) - 1) / -z[n]; c3[n] = (np.sinh(sz) - sz) / (-z[n]) ** 1.5
    return c2, c3


def propagate(r0, v0, dt, mu=GM, iters=50):
    """Two-body propagation of states (N,3) by dt (N,) days; works for elliptic, parabolic and hyperbolic."""
    r0 = np.atleast_2d(r0); v0 = np.atleast_2d(v0); dt = np.broadcast_to(np.asarray(dt, float), (len(r0),)).copy()
    rn = np.linalg.norm(r0, axis=1); vr = np.einsum('ij,ij->i', r0, v0) / rn
    alpha = 2 / rn - np.einsum('ij,ij->i', v0, v0) / mu
    sm = np.sqrt(mu)
    chi = sm * np.abs(alpha) * dt
    with np.errstate(all='ignore'):
        period = np.where(alpha > 0, 2 * np.pi / np.sqrt(mu * np.abs(alpha) ** 3), np.inf)
    short = np.abs(dt) < 0.1 * np.minimum(period, 1e9)
    chi_short = sm * dt / rn * (1 - 0.5 * vr * dt / rn)
    hyp = alpha < -1e-12
    with np.errstate(all='ignore'):
        a = 1 / alpha
        guess_h = np.sign(dt) * np.sqrt(-a) * np.log(np.abs((-2 * mu * alpha * dt) /
                  (np.einsum('ij,ij->i', r0, v0) + np.sign(dt) * np.sqrt(-mu * a) * (1 - rn * alpha)) + 1e-300))
    chi = np.where(hyp & np.isfinite(guess_h), guess_h, chi)
    chi = np.where(np.abs(alpha) < 1e-12, sm * dt / rn, chi)
    chi = np.where(short, chi_short, chi)
    for _ in range(iters):
        z = alpha * chi ** 2
        c2, c3 = _stumpff(z)
        r = chi ** 2 * c2 + rn * vr / sm * chi * (1 - z * c3) + rn * (1 - z * c2)
        F = rn * vr / sm * chi ** 2 * c2 + (1 - alpha * rn) * chi ** 3 * c3 + rn * chi - sm * dt
        d = F / r
        chi = chi - d
        if np.all(np.abs(d) < 1e-12):
            break
    z = alpha * chi ** 2; c2, c3 = _stumpff(z)
    r = chi ** 2 * c2 + rn * vr / sm * chi * (1 - z * c3) + rn * (1 - z * c2)
    f = 1 - chi ** 2 / rn * c2; g = dt - chi ** 3 / sm * c3
    rv = f[:, None] * r0 + g[:, None] * v0
    rvn = np.linalg.norm(rv, axis=1)
    fd = sm / (rvn * rn) * (alpha * chi ** 3 * c3 - chi); gd = 1 - chi ** 2 / rvn * c2
    vv = fd[:, None] * r0 + gd[:, None] * v0
    return rv, vv


def elements(r, v, mu=GM):
    """a, e, i(deg), q, v_inf (km/s, nan if bound) from heliocentric ecliptic states."""
    r = np.atleast_2d(r); v = np.atleast_2d(v)
    rn = np.linalg.norm(r, axis=1); v2 = np.einsum('ij,ij->i', v, v)
    h = np.cross(r, v); hn = np.linalg.norm(h, axis=1)
    ev = np.cross(v, h) / mu - r / rn[:, None]; e = np.linalg.norm(ev, axis=1)
    en = v2 / 2 - mu / rn
    with np.errstate(divide='ignore', invalid='ignore'):
        a = -mu / (2 * en)
        q = hn ** 2 / mu / (1 + e)
        vinf = np.where(en > 0, np.sqrt(2 * en) * 1731.456836805, np.nan)   # au/d -> km/s
    inc = np.rad2deg(np.arccos(np.clip(h[:, 2] / hn, -1, 1)))
    return dict(a=a, e=e, i=inc, q=q, vinf=vinf)
