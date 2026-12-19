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
RMS_MAX, RES_MAX = 0.6, 2.0          # arcsec (ITF quantization is 0.004-0.04"; survey errors ~0.1-0.3")
MAX_NFEV, MAX_DROPS = 120, 3


def predict(state, tref, t, O):
    r0, v0 = state[None, :3], state[None, 3:]
    n = len(t)
    R0 = np.repeat(r0, n, 0); V0 = np.repeat(v0, n, 0)
    te = t.copy()
    for _ in range(2):                   # light-time iteration
        X, _ = propagate(R0, V0, te - tref)
        rho = np.linalg.norm(X - O, axis=1)
        te = t - rho / C_AU_D
    X, _ = propagate(R0, V0, te - tref)
    d = X - O
    return d / np.linalg.norm(d, axis=1, keepdims=True)


def residuals(state, tref, t, O, u):
    p = predict(state, tref, t, O)
    # tangent-plane residual: component of (u - p) perpendicular to p, as two numbers
    e1 = np.cross(p, np.array([0, 0, 1.0])); e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(p, e1)
    diff = u - p
    return np.concatenate([np.einsum('ij,ij->i', diff, e1), np.einsum('ij,ij->i', diff, e2)]) * AS


def fit(state0, tref, t, O, u):
    scale = np.r_[np.full(3, max(np.linalg.norm(state0[:3]), 1) * 1e-3), np.full(3, 1e-4)]
    try:
        res = least_squares(lambda x: residuals(state0 + x * scale, tref, t, O, u), np.zeros(6),
                            method='lm', max_nfev=MAX_NFEV, x_scale=1.0)
    except Exception:
        return None
    st = state0 + res.x * scale
    r = residuals(st, tref, t, O, u)
    n = len(t)
    resid = np.hypot(r[:n], r[n:])
    return dict(state=st, rms=float(np.sqrt(np.mean(resid ** 2))), maxres=float(resid.max()), resid=resid,
                ok=bool(np.isfinite(resid).all()), nfev=res.nfev)


def prune_fit(state0, tref, t, O, u, trk, night, min_nights=3):
    """Fit; while it fails, drop the tracklet with the largest mean residual (keep >= min_nights nights)."""
    keep = np.ones(len(t), bool); drops = 0
    while True:
        f = fit(state0, tref, t[keep], O[keep], u[keep])
        if f is None:
            return None, keep
        if f['ok'] and f['rms'] <= RMS_MAX and f['maxres'] <= RES_MAX:
            return f, keep
        tk = trk[keep]; ut = np.unique(tk)
        worst = ut[np.argmax([f['resid'][tk == x].mean() for x in ut])]
        keep[trk == worst] = False; drops += 1
        if drops > MAX_DROPS:
            return f, keep
        if len(np.unique(night[keep])) < min_nights:
            return f, keep
        state0 = f['state'] if f['ok'] else state0
