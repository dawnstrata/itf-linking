"""Track definitions: hypothesis grids, clustering hyperparameters, and state-space filters.

MB  main-belt calibration track (validation, linking efficiency, cost per window); no filter.
A   unbound / interstellar: only tracklet states with speed >= UNBOUND_FRAC x local escape speed enter.
B   retrograde / captured-looking: only states whose heliocentric angular momentum is inclined > RETRO_MIN_I.
(Track C, distant 30-1000 au, uses a separate season-window pipeline; not defined here.)

Hyperparameters (eps in au, dt_v in days) come from tune.py on the 2019-10/11 lunation; see LOG.md 2026-12-19.
The rdot spacing is ~eps/dt_v so that a wrong rdot does not push true members out of the eps ball.
"""
import numpy as np
from geometry import GM

UNBOUND_FRAC = 0.85
RETRO_MIN_I = 80.0          # deg (lenient: short-arc inclinations are uncertain)


def _grid(lo, hi, step):
    n = int(round((hi - lo) / step)) + 1
    return [round(float(x), 6) for x in np.linspace(lo, hi, n)]


TRACKS = {
    'MB': dict(half=15.0, eps=2e-3, dt_v=2.0, r=[2.0, 2.4, 2.8, 3.2], rdot=_grid(-0.003, 0.003, 0.001),
               filter=None, fit_budget_s=3600),
    'A': dict(half=15.0, eps=2e-3, dt_v=2.0,
              r=[round(float(x), 4) for x in np.geomspace(0.6, 12.0, 24)], rdot=_grid(-0.035, 0.035, 0.001),
              filter='unbound', exclude_mba_box=True, fit_budget_s=3600),
    'B': dict(half=15.0, eps=2e-3, dt_v=2.0,
              r=[0.8, 0.9, 1.0, 1.1, 1.2, 1.3] + [round(float(x), 4) for x in np.geomspace(1.5, 6.0, 10)],
              rdot=_grid(-0.012, 0.012, 0.001), filter='retro', fit_budget_s=3600),
}


def state_filter(name):
    if name is None:
        return None
    if name == 'unbound':
        def f(X, V):
            r = np.linalg.norm(X, axis=1)
            return np.einsum('ij,ij->i', V, V) >= UNBOUND_FRAC ** 2 * 2 * GM / np.maximum(r, 1e-6)
        return f
    if name == 'retro':
        cmin = np.cos(np.deg2rad(RETRO_MIN_I))
        def f(X, V):
            h = np.cross(X, V); hn = np.linalg.norm(h, axis=1)
            return h[:, 2] / np.maximum(hn, 1e-30) < cmin
        return f
    raise ValueError(name)
