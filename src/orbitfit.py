"""Least-squares two-body orbit fit to the detections of a candidate link (topocentric, light-time corrected).

Parameters: heliocentric ecliptic state (r, v) at tref. Residuals in arcsec in the tangent plane. Works for
elliptic and hyperbolic orbits (universal-variable propagation). A link is accepted if rms <= RMS_MAX and no
single residual exceeds RES_MAX; outlier tracklets can be dropped one at a time (prune_fit).
"""
import sys, os, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import propagate, C_AU_D, elements

AS = np.rad2deg(1) * 3600
RMS_MAX, RES_MAX = 1.5, 4.0          # arcsec: hard caps (the per-survey chi^2 test below is the real criterion)
P_MIN, NRES_MAX = 1e-3, 5.0          # chi^2 p-value floor; max |residual|/sigma
MAX_NFEV, MAX_DROPS = 120, 3


def emission_times(state, tref, t, O):
    """Light-time corrected emission times for a trial state (two iterations)."""
    n = len(t); R0 = np.repeat(state[None, :3], n, 0); V0 = np.repeat(state[None, 3:], n, 0)
    te = t.copy()
    for _ in range(2):
        X, _ = propagate(R0, V0, te - tref)
        te = t - np.linalg.norm(X - O, axis=1) / C_AU_D
    return te


def predict(state, tref, te, O):
    """Unit vectors observer->object for fixed emission times te (light-time already applied)."""
    n = len(te)
    X, _ = propagate(np.repeat(state[None, :3], n, 0), np.repeat(state[None, 3:], n, 0), te - tref)
    d = X - O
    return d / np.linalg.norm(d, axis=1, keepdims=True)


def residuals(state, tref, te, O, u):
    p = predict(state, tref, te, O)
    # tangent-plane residual: component of (u - p) perpendicular to p, as two numbers
    e1 = np.cross(p, np.array([0, 0, 1.0])); e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(p, e1)
    diff = u - p
    return np.concatenate([np.einsum('ij,ij->i', diff, e1), np.einsum('ij,ij->i', diff, e2)]) * AS


def fit(state0, tref, t, O, u, relight=True):
    """Light-time is computed from the starting state and held fixed during the solve (the change in emission time
    from the state update is ~|d rho|/c, i.e. seconds, negligible for arcsec residuals); recomputed once at the end."""
    scale = np.r_[np.full(3, max(np.linalg.norm(state0[:3]), 1) * 1e-3), np.full(3, 1e-4)]
    te = emission_times(state0, tref, t, O)
    try:
        res = least_squares(lambda x: residuals(state0 + x * scale, tref, te, O, u), np.zeros(6),
                            method='lm', max_nfev=MAX_NFEV, x_scale=1.0)
        st = state0 + res.x * scale
        if relight:
            te = emission_times(st, tref, t, O)
            res = least_squares(lambda x: residuals(st + x * scale, tref, te, O, u), np.zeros(6),
                                method='lm', max_nfev=MAX_NFEV // 4, x_scale=1.0)
            st = st + res.x * scale
    except Exception:
        return None
    r = residuals(st, tref, emission_times(st, tref, t, O), O, u)
    n = len(t)
    resid = np.hypot(r[:n], r[n:])
    return dict(state=st, rms=float(np.sqrt(np.mean(resid ** 2))), maxres=float(resid.max()), resid=resid,
                ok=bool(np.isfinite(resid).all()), nfev=res.nfev)


def accept(f, sig):
    """Per-survey noise model: chi^2 = sum(|res_i|^2 / sig_i^2) over 2n coordinates, dof = 2n - 6."""
    from scipy.stats import chi2 as C2
    if f is None or not f['ok']:
        return False, None
    n = len(f['resid']); dof = max(2 * n - 6, 1)
    c2 = float(np.sum((f['resid'] / sig) ** 2))
    p = float(C2.sf(c2, dof))
    f['chi2'], f['dof'], f['p'] = c2, dof, p
    ok = (p >= P_MIN) and (np.max(f['resid'] / sig) <= NRES_MAX) and f['rms'] <= RMS_MAX and f['maxres'] <= RES_MAX
    return ok, p


def prune_fit(state0, tref, t, O, u, trk, night, sig=None, min_nights=3):
    """Fit; while it fails, drop the tracklet with the largest mean normalised residual (keep >= min_nights)."""
    sig = np.full(len(t), 0.25) if sig is None else np.asarray(sig, float)
    keep = np.ones(len(t), bool); drops = 0
    while True:
        f = fit(state0, tref, t[keep], O[keep], u[keep])
        if f is None:
            return None, keep
        ok, _ = accept(f, sig[keep])
        f['accepted'] = ok
        if ok:
            return f, keep
        tk = trk[keep]; ut = np.unique(tk)
        nres = f['resid'] / sig[keep]
        worst = ut[np.argmax([nres[tk == x].mean() for x in ut])]
        keep[trk == worst] = False; drops += 1
        if drops > MAX_DROPS:
            return f, keep
        if len(np.unique(night[keep])) < min_nights:
            return f, keep
        state0 = f['state'] if f['ok'] else state0
