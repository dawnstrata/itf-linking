"""HelioLinC-style linking prototype (Holman et al. 2018; Heinze et al. HelioLinC3D) for one time window.

For a hypothesis (r0, rdot) at reference epoch tref, every tracklet's two fitted endpoints are placed at
heliocentric distance r(t) = r0 + rdot (t - tref) - GM/(2 r0^2) (t - tref)^2, giving a heliocentric state
(position + velocity from the endpoint difference), which is propagated two-body to tref. Tracklets of the same
object under the right hypothesis land together; neighbourhoods within eps (au) on >= MIN_NIGHTS nights are
candidate links, then fitted (orbitfit.py).

Control: --control rotates every night's tracklets about the ecliptic pole by a random +-[1,3] deg (same
geometry, links broken); the number of links that survive the fit measures chance linkage.
"""
import sys, os, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import GM, C_AU_D, propagate

MIN_NIGHTS = 3
MAX_MEMBERS = 12
DT_V = 5.0          # days: velocity weight in the clustering metric (Holman et al. 2018)


_LON = None


def site_lon(obs):
    """East longitude (deg) per observatory code; 0 for space-based / unknown."""
    global _LON
    if _LON is None:
        from geometry import load_obscodes
        _LON = {k: (v[0] if v else 0.0) for k, v in load_obscodes().items()}
    obs = np.asarray(obs); un, inv = np.unique(obs, return_inverse=True)
    return np.array([_LON.get(o, 0.0) for o in un])[inv]


def night_of(t, obs):
    """Integer night id: local-noon boundaries at the observatory (Hawaiian nights straddle 12h UTC)."""
    lon = np.where(site_lon(obs) > 180, site_lon(obs) - 360, site_lon(obs))
    return np.floor(t + lon / 360.0 - 0.5).astype(np.int64)


def rot_z(v, ang):
    c, s = np.cos(ang), np.sin(ang)
    out = v.copy(); out[..., 0] = c * v[..., 0] - s * v[..., 1]; out[..., 1] = s * v[..., 0] + c * v[..., 1]
    return out


def control_rotate(K, seed=1):
    """Rotate each night's tracklet directions by a random angle about the ecliptic pole (observer fixed)."""
    rng = np.random.default_rng(seed)
    nights = night_of(K['t1'], K['obs'])
    un, inv = np.unique(nights, return_inverse=True)
    ang = np.deg2rad(rng.uniform(1, 3, len(un)) * rng.choice([-1, 1], len(un)))[inv]
    K = dict(K)
    K['u1'] = rot_z(K['u1'], ang); K['u2'] = rot_z(K['u2'], ang)
    return K


def states_at(K, r0, rdot, tref, prefilter=None):
    """Heliocentric states at tref for all tracklets under one (r0, rdot) hypothesis; invalid -> nan."""
    out = []
    P, T = [], []
    for k in ('1', '2'):
        t = K['t' + k]; O = K['o' + k]; u = K['u' + k]
        r = r0 + rdot * (t - tref) - 0.5 * GM / r0 ** 2 * (t - tref) ** 2
        ou = np.einsum('ij,ij->i', O, u)
        disc = ou ** 2 - np.einsum('ij,ij->i', O, O) + r ** 2
        with np.errstate(invalid='ignore'):
            D = -ou + np.sqrt(disc)
        D = np.where((disc > 0) & (D > 0), D, np.nan)
        P.append(O + D[:, None] * u); T.append(t - D / C_AU_D)
    dt = T[1] - T[0]
    V = (P[1] - P[0]) / dt[:, None]
    Pm = 0.5 * (P[0] + P[1]); tm = 0.5 * (T[0] + T[1])
    ok = np.isfinite(Pm).all(1) & np.isfinite(V).all(1) & (dt > 0)
    if prefilter is not None:          # energy and angular momentum are conserved: filter before propagating
        ok &= np.where(ok, prefilter(np.nan_to_num(Pm), np.nan_to_num(V)), False)
    X = np.full_like(Pm, np.nan); W = np.full_like(V, np.nan)
    if ok.any():
        X[ok], W[ok] = propagate(Pm[ok], V[ok], tref - tm[ok])
    return X, W, ok


def drop_subsets(links):
    """Remove links whose tracklet set is a proper subset of another link (Holman et al. 2018, sec. 5.1)."""
    sets = sorted((frozenset(L.tolist()) for L in links), key=len, reverse=True)
    by_elem, keep = {}, []
    for S in sets:
        cands = set.intersection(*(set(by_elem.get(e, ())) for e in S)) if all(e in by_elem for e in S) else set()
        if cands:                     # contained in an already-kept (larger or equal) set
            continue
        k = len(keep); keep.append(S)
        for e in S:
            by_elem.setdefault(e, []).append(k)
    return [np.array(sorted(S)) for S in keep]


def link(K, r0, rdot, tref, eps, vmax=None, vmin_frac=None, dt_v=DT_V, state_filter=None, drop_sub=False):
    """Candidate links: arrays of local tracklet indices covering >= MIN_NIGHTS distinct nights.

    Clustering is in position and velocity at tref (Heinze et al. 2022; Holman et al. 2018 eq. 11):
    d^2 = |dx|^2 + dt_v^2 |dv|^2, with dt_v in days (Holman: dt = 5 d) and eps in au.
    state_filter(X, V) -> bool mask restricts which tracklet states enter (track-specific filters)."""
    X, V, ok = states_at(K, r0, rdot, tref, prefilter=state_filter)
    if vmax is not None:      # drop states faster than allowed (e.g. hyperbolic excess cap)
        ok &= np.linalg.norm(V, axis=1) <= vmax
    idx = np.nonzero(ok)[0]
    if len(idx) < MIN_NIGHTS:
        return []
    P = np.hstack([X[idx], dt_v * V[idx]])
    tree = cKDTree(P)
    nights = night_of(K['t1'], K['obs'])[idx]
    seen, links = set(), []
    for a, nb in enumerate(tree.query_ball_point(P, eps)):
        if len(nb) < MIN_NIGHTS:
            continue
        nb = np.array(nb)
        if len(np.unique(nights[nb])) < MIN_NIGHTS:
            continue
        if len(nb) > MAX_MEMBERS:          # keep the nearest MAX_MEMBERS to the seed
            d = np.linalg.norm(P[nb] - P[a], axis=1)
            nb = nb[np.argsort(d)[:MAX_MEMBERS]]
        key = frozenset(idx[nb].tolist())
        if key in seen:
            continue
        seen.add(key); links.append(np.array(sorted(key)))
    return drop_subsets(links) if drop_sub else links


MBA_BOX = dict(r=2.5, lon=(-3.5e-3, 5.5e-3), lat=2e-3)   # rad/d; Holman et al. 2018 sec. 4.6 (gamma = 0.4, gdot = 0)


def mba_box(K, box=MBA_BOX):
    """True for tracklets whose heliocentric angular rates at r = 2.5 au (rdot = 0), at their own epoch, fall
    in the main-belt box of Holman et al. 2018. Used to thin the input of the non-main-belt tracks."""
    r = box['r']; P = []
    for k in '12':
        O, u = K['o' + k], K['u' + k]
        ou = np.einsum('ij,ij->i', O, u); disc = ou ** 2 - np.einsum('ij,ij->i', O, O) + r * r
        D = -ou + np.sqrt(np.where(disc > 0, disc, np.nan)); P.append(O + D[:, None] * u)
    lon = [np.arctan2(p[:, 1], p[:, 0]) for p in P]
    lat = [np.arcsin(np.clip(p[:, 2] / np.linalg.norm(p, axis=1), -1, 1)) for p in P]
    dt = K['t2'] - K['t1']
    with np.errstate(invalid='ignore', divide='ignore'):
        dlon = ((lon[1] - lon[0] + np.pi) % (2 * np.pi) - np.pi) * np.cos(lat[0]) / dt
        dlat = (lat[1] - lat[0]) / dt
    return (dlon > box['lon'][0]) & (dlon < box['lon'][1]) & (np.abs(dlat) < box['lat'])
