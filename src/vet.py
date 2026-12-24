"""Significance of "unusual" orbit properties: is e > 1 (or i > 90 deg) required by the data?

Refit the same detections with a penalty that forces the property to its ordinary side (bound: e <= 1;
prograde: i <= 90 deg), starting from several seeds, and compare chi^2 with the free fit:
    dchi2 = chi2_constrained - chi2_free,  chi2 = sum(resid^2) / SIGMA^2.
dchi2 < DCHI2_MIN means the data are equally well fitted by an ordinary orbit: the property is not significant
(the usual case for short arcs; see LOG.md 2026-12-19 self-test, e = 43 for a 300 au circular orbit on 17 d).
"""
import os, sys, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import GM, propagate
import orbitfit as F

SIGMA = 0.25          # arcsec per coordinate (conservative for ITF surveys)
DCHI2_MIN = 9.0       # ~3 sigma for one constrained parameter
PEN = 1e4


def _penalty(state, kind):
    r, v = state[:3], state[3:]
    if kind == 'bound':
        E = 0.5 * v @ v - GM / np.linalg.norm(r)            # <= 0 for bound
        return PEN * max(0.0, E) / (GM / np.linalg.norm(r))
    if kind == 'prograde':
        h = np.cross(r, v)
        return PEN * max(0.0, -h[2] / np.linalg.norm(h))
    raise ValueError(kind)


_W = None   # per-coordinate weights SIGMA / sigma_i, set by significance(); None = uniform SIGMA


def _res(state, tref, te, O, u):
    r = F.residuals(state, tref, te, O, u)
    return r if _W is None else r * _W


def chi2_of(state, tref, t, O, u):
    te = F.emission_times(state, tref, t, O)
    r = _res(state, tref, te, O, u)
    return float(np.sum(r ** 2) / SIGMA ** 2)


def constrained_fit(seeds, tref, t, O, u, kind):
    best = None
    for st0 in seeds:
        scale = np.r_[np.full(3, max(np.linalg.norm(st0[:3]), 1) * 1e-3), np.full(3, 1e-4)]
        te = F.emission_times(st0, tref, t, O)
        fun = lambda x: np.r_[F.residuals(st0 + x * scale, tref, te, O, u), _penalty(st0 + x * scale, kind)]
        try:
            res = least_squares(fun, np.zeros(6), method='lm', max_nfev=300)
        except Exception:
            continue
        st = st0 + res.x * scale
        if _penalty(st, kind) > 1e-6:
            continue
        c2 = chi2_of(st, tref, t, O, u)
        if best is None or c2 < best[0]:
            best = (c2, st)
    return best


def ordinary_seeds(state, kind):
    """Seeds on the ordinary side: the free state with velocity scaled down (bound) or with the out-of-plane
    velocity component flipped (prograde), plus a circular-speed state at the same position."""
    r, v = state[:3], state[3:]
    rn = np.linalg.norm(r); vc = np.sqrt(GM / rn)
    seeds = []
    if kind == 'bound':
        for s in (0.95, 0.8, 0.6):
            vmax = np.sqrt(2 * GM / rn)
            seeds.append(np.r_[r, v * min(1.0, s * vmax / np.linalg.norm(v))])
    else:
        h = np.cross(r, v); vv = v.copy()
        seeds.append(np.r_[r, -v])
        zhat = np.array([0, 0, 1.0]); t_hat = np.cross(zhat, r / rn); t_hat /= np.linalg.norm(t_hat)
        seeds.append(np.r_[r, vc * t_hat + (v @ r / rn) * r / rn])
    tdir = np.cross(np.array([0, 0, 1.0]), r / rn); tdir /= np.linalg.norm(tdir)
    seeds.append(np.r_[r, vc * tdir])
    return seeds


SEED_R = np.geomspace(0.4, 60.0, 24)
SEED_RDOT = np.linspace(-0.012, 0.012, 13)
N_REFINE = 8


def _side_ok(st, kind):
    return kind is None or _penalty(st, kind) <= 1e-9


def seeds_from_tracklets(Ksub, tref, r_grid=SEED_R, rd_grid=SEED_RDOT):
    """HelioLinC states of the link's own tracklets under a grid of (r, rdot): their mean is a seed orbit."""
    import heliolinc as H
    out = []
    for r in r_grid:
        for rd in rd_grid:
            X, V, ok = H.states_at(Ksub, r, rd, tref)
            if ok.sum() >= 2:
                out.append(np.r_[X[ok].mean(0), V[ok].mean(0)])
    return out


def prograde_mirrors(st):
    """Prograde seeds from a retrograde state: reverse/shrink the azimuthal velocity (h_z = |r_xy| v_phi), keeping
    radial and vertical motion. Without these, a truly retrograde link has no prograde seed at all (its own
    HelioLinC states are all retrograde) and the constrained fit fails (dchi2 None) instead of being tested."""
    st = np.asarray(st, float); r, v = st[:3], st[3:]
    zr = np.cross([0.0, 0.0, 1.0], r); n = np.linalg.norm(zr)
    if n == 0:
        return []
    ph = zr / n; vphi = v @ ph
    if vphi >= 0:
        return []
    out = []
    for f in (1.0, 0.5, 0.2, 0.05, 0.01):
        out.append(np.r_[r, v - vphi * ph + f * abs(vphi) * ph])
    return out


def _cyl_basis(r):
    rxy = np.array([r[0], r[1], 0.0]); n = np.linalg.norm(rxy)
    er = rxy / n if n > 0 else np.array([1.0, 0.0, 0.0])
    return er, np.cross([0.0, 0.0, 1.0], er), np.array([0.0, 0.0, 1.0])


def _pro_state(p, vs):
    """p = (x, y, z, a, w, c): v = vs * (a e_r + softplus(w) e_phi + c e_z), so h_z = |r_xy| v_phi >= 0 always."""
    r = p[:3]; er, ep, ez = _cyl_basis(r)
    sp = np.logaddexp(0.0, p[4])
    return np.r_[r, vs * (p[3] * er + sp * ep + p[5] * ez)]


def _pro_params(st, vs):
    r, v = st[:3], st[3:] / vs; er, ep, ez = _cyl_basis(r)
    vp = max(v @ ep, 1e-6)
    return np.r_[r, v @ er, vp + np.log(-np.expm1(-vp)), v @ ez]          # inverse softplus


def _bound_state(p):
    """p = (x, y, z, theta, phi, w): position (au) + velocity direction angles + speed = 0.999 v_esc sigmoid(w)."""
    r = p[:3]; rn = np.linalg.norm(r)
    sp = 0.999 * np.sqrt(2 * GM / rn) / (1 + np.exp(-p[5]))
    d = np.array([np.cos(p[4]) * np.cos(p[3]), np.cos(p[4]) * np.sin(p[3]), np.sin(p[4])])
    return np.r_[r, sp * d]


def _bound_params(st):
    r, v = st[:3], st[3:]; vn = np.linalg.norm(v)
    frac = np.clip(vn / (0.999 * np.sqrt(2 * GM / np.linalg.norm(r))), 1e-3, 1 - 1e-3)
    return np.r_[r, np.arctan2(v[1], v[0]), np.arcsin(np.clip(v[2] / vn, -1, 1)), np.log(frac / (1 - frac))]


def _refine(st, tref, t, O, u, kind, stages=3):
    """Least-squares refinement from a seed; 'bound' uses the bound-by-construction parametrisation, 'prograde'
    a penalty (rarely active), None is free. Light-time is re-derived at each stage."""
    for _ in range(stages):
        te = F.emission_times(st, tref, t, O)
        try:
            if kind == 'prograde':
                vs = np.linalg.norm(st[3:]) or 1e-3
                p0 = _pro_params(st, vs)
                sc = np.r_[np.full(3, max(np.linalg.norm(st[:3]), 1) * 1e-3), 1e-2, 1e-2, 1e-2]
                res = least_squares(lambda x: _res(_pro_state(p0 + x * sc, vs), tref, te, O, u),
                                    np.zeros(6), method='trf', max_nfev=600)
                st = _pro_state(p0 + res.x * sc, vs)
            elif kind == 'bound':
                p0 = _bound_params(st)
                sc = np.r_[np.full(3, max(np.linalg.norm(st[:3]), 1) * 1e-3), 1e-2, 1e-2, 0.1]
                res = least_squares(lambda x: _res(_bound_state(p0 + x * sc), tref, te, O, u),
                                    np.zeros(6), method='trf', max_nfev=600)
                st = _bound_state(p0 + res.x * sc)
            else:
                base = st.copy()
                sc = np.r_[np.full(3, max(np.linalg.norm(st[:3]), 1) * 1e-3), np.full(3, 1e-4)]
                fun = (lambda x: np.r_[_res(base + x * sc, tref, te, O, u), _penalty(base + x * sc, kind)]) \
                    if kind else (lambda x: _res(base + x * sc, tref, te, O, u))
                res = least_squares(fun, np.zeros(6), method='lm', max_nfev=400)
                st = base + res.x * sc
        except Exception:
            return None
    return st


def best_fit(seeds, tref, t, O, u, kind, n_refine=N_REFINE):
    """Penalised 6-parameter LM fits from the n_refine lowest-chi2 seeds on the requested side."""
    cand = []
    for st in seeds:
        if not _side_ok(st, kind):
            continue
        try:
            c2 = chi2_of(st, tref, t, O, u)
        except Exception:
            continue
        if np.isfinite(c2):
            cand.append((c2, st))
    cand.sort(key=lambda x: x[0])
    best = (np.inf, None)
    for _, st0 in cand[:n_refine]:
        st = _refine(np.asarray(st0, float), tref, t, O, u, kind)
        if st is None or not _side_ok(st, kind):
            continue
        c2 = chi2_of(st, tref, t, O, u)
        if c2 < best[0]:
            best = (c2, st)
    return best


def significance(state, tref, t, O, u, kind, Ksub, sig=None):
    """dchi2 = best ordinary-side chi2 - best free chi2 (both from tracklet-derived seeds + the link's own fit).
    sig: per-detection astrometric sigma (arcsec); chi2 = sum(res^2 / sig^2). Default: uniform SIGMA."""
    global _W
    _W = None if sig is None else np.tile(SIGMA / np.asarray(sig, float), 2)
    seeds = seeds_from_tracklets(Ksub, tref)
    c2f, stf = best_fit(seeds + [np.asarray(state)], tref, t, O, u, None)
    c2f = min(c2f, chi2_of(state, tref, t, O, u))
    cseeds = seeds
    if kind == 'prograde':
        cseeds = seeds + [m for s0 in seeds + [np.asarray(state), stf if stf is not None else np.asarray(state)]
                          for m in prograde_mirrors(s0)]
    c2c, stc = best_fit(cseeds, tref, t, O, u, kind)
    if not np.isfinite(c2c):
        return dict(kind=kind, chi2_free=c2f, chi2_constrained=None, dchi2=None, significant=None)
    d = c2c - c2f
    return dict(kind=kind, chi2_free=float(c2f), chi2_constrained=float(c2c), dchi2=float(d),
                significant=bool(d >= DCHI2_MIN), state_constrained=stc.tolist())
