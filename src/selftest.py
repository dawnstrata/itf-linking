"""Synthetic self-test of heliolinc + orbitfit: fake objects observed from F51 on 4 nights in a 15-day window.

Objects: main-belt (a=2.6), hyperbolic interstellar-like (q=1.8, v_inf=26 km/s), TNO at 45 au, distant at 300 au.
Each is placed near opposition; tracklets of 3 detections over ~40 min with 0.1" Gaussian noise.
Passes if each object is linked under its own (r0, rdot) hypothesis and the fit recovers it (rms < 0.3").
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import observer_helio, propagate, C_AU_D, GM, elements
import heliolinc as H, orbitfit as F

rng = np.random.default_rng(42)
tref = 58780.0
nights = tref + np.array([-9, -4, 3, 8]) + 0.45
E = observer_helio(np.array([tref]), np.array(['F51']))[0]
lam = np.arctan2(E[1], E[0])          # opposition longitude (heliocentric)


def obj(r, speed_frac, radial_kms=0.0, incl=10.0):
    x = r * np.array([np.cos(lam), np.sin(lam), 0.0])
    vc = np.sqrt(GM / r) * speed_frac
    t = np.array([-np.sin(lam), np.cos(lam), 0.0]) * np.cos(np.deg2rad(incl)) + np.array([0, 0, 1.0]) * np.sin(np.deg2rad(incl))
    v = vc * t + radial_kms / 1731.456836805 * x / r
    return x, v


cases = dict(mainbelt=obj(2.6, 1.0), interstellar=obj(1.8, 1.0, radial_kms=-30, incl=40),
             tno=obj(45.0, 1.0), distant=obj(300.0, 1.0), retro=obj(3.0, -1.0))


def observe(x0, v0):
    t = np.concatenate([n + np.array([0, 0.014, 0.028]) for n in nights])
    O = observer_helio(t, np.array(['F51'] * len(t)))
    te = t.copy()
    for _ in range(3):
        X, _ = propagate(np.repeat(x0[None], len(t), 0), np.repeat(v0[None], len(t), 0), te - tref)
        te = t - np.linalg.norm(X - O, axis=1) / C_AU_D
    u = X - O; u /= np.linalg.norm(u, axis=1, keepdims=True)
    u += rng.normal(0, 0.1 / 206265, u.shape); u /= np.linalg.norm(u, axis=1, keepdims=True)
    return t, O, u


ok_all = True
for name, (x0, v0) in cases.items():
    t, O, u = observe(x0, v0)
    trk = np.repeat(np.arange(4), 3)
    K = {'obs': np.array(['F51'] * 4), 't1': t[::3], 't2': t[2::3], 'u1': u[::3], 'u2': u[2::3], 'o1': O[::3], 'o2': O[2::3]}
    r0 = np.linalg.norm(x0); rdot = np.dot(x0, v0) / r0
    X, V, ok = H.states_at(K, r0, rdot, tref)
    P6 = np.hstack([X, H.DT_V * V])
    spread = np.linalg.norm(P6 - P6.mean(0), axis=1).max()           # same metric as the clustering
    links = H.link(K, r0, rdot, tref, eps=max(2 * spread, 1e-4))
    st0 = np.r_[X[ok].mean(0), V[ok].mean(0)]
    f, keep = F.prune_fit(st0, tref, t, O, u, trk, H.night_of(t, np.array(['F51'] * len(t))))
    el = elements(f['state'][None, :3], f['state'][None, 3:]) if f else {}
    eltrue = elements(x0[None], v0[None])
    good = bool(links) and f is not None and f.get('accepted') and f['rms'] < 0.3 and keep.all()
    ok_all &= good
    print(f"{name:13s} r={r0:7.1f} spread@tref={spread:.2e} au links={len(links)} rms={f['rms'] if f else None:.3f}\" "
          f"e_fit={el.get('e', [np.nan])[0]:.3f} e_true={eltrue['e'][0]:.3f} i_fit={el.get('i', [np.nan])[0]:.1f} "
          f"-> {'PASS' if good else 'FAIL'}")
print('SELFTEST', 'PASS' if ok_all else 'FAIL')
