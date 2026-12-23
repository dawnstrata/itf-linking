"""Load one linking window: tracklet summaries (K) and detections with observer positions (D).

Selection (per tracklet): fully inside [center-half, center+half], n >= 2, span >= MIN_SPAN_H, linear-fit rms <= 1"
(or undefined for n = 2), not space-based (WISE etc. handled separately later).
"""
import os, sys, glob, numpy as np, pyarrow as pa, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import observer_helio, radec_to_unit_ecl
import heliolinc as H

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAG = os.environ.get('ITF_TAG', '2026-12-19')
MIN_SPAN_H, MAX_RMS = 0.25, 1.0
INJ = os.environ.get('ITF_INJECT')      # injection-recovery: directory with trk.parquet + det.parquet (src/inject.py)
_K = None


def load_trk(tag=TAG):
    global _K
    if _K is None:
        parts = sorted(glob.glob(f'{ROOT}/data/derived/trk_{tag}/part_*.parquet'))
        T = pa.concat_tables([pq.read_table(p) for p in parts])
        if INJ:
            I = pq.read_table(f'{ROOT}/{INJ}/trk.parquet' if not os.path.isabs(INJ) else f'{INJ}/trk.parquet')
            T = pa.concat_tables([T, I.select(T.column_names).cast(T.schema)])
        K = {k: T.column(k).to_numpy(zero_copy_only=False) for k in T.column_names}
        for p in ('u1', 'u2', 'o1', 'o2'):
            K[p] = np.stack([K.pop(p + c) for c in 'xyz'], 1)
        _K = K
    return _K


def window_mask(K, center, half):
    return ((K['t1'] > center - half) & (K['t2'] < center + half) & (K['n'] >= 2) & (K['note2'] != 'S') &
            (np.nan_to_num(K['rms'], nan=0) <= MAX_RMS) & ((K['t2'] - K['t1']) * 24 >= MIN_SPAN_H))


def load_window(center, half, tag=TAG):
    K = load_trk(tag)
    idx = np.nonzero(window_mask(K, center, half))[0]
    Kw = {k: v[idx] for k, v in K.items()}
    D = read_dets(center - half - 1, center + half + 1, tag)
    m = np.isin(D['trk'], Kw['trk']); D = {k: v[m] for k, v in D.items()}
    o = np.argsort(D['trk'], kind='stable'); D = {k: v[o] for k, v in D.items()}
    if len(D['mjd']):
        D['O'] = observer_helio(D['mjd'], D['obs'], D['sx'], D['sy'], D['sz'])
    else:
        D['O'] = np.zeros((0, 3))
    D['u'] = radec_to_unit_ecl(D['ra'], D['dec'])
    D['night'] = H.night_of(D['mjd'], D['obs'])
    D['sig'] = sigma_of(D['obs'], tag)
    return Kw, D


def read_dets(lo, hi, tag=TAG, cols=('trk', 'mjd', 'ra', 'dec', 'mag', 'obs', 'note2', 'sx', 'sy', 'sz')):
    """Detections with lo < mjd < hi from the ITF parquet (plus injected detections when ITF_INJECT is set)."""
    cols = list(cols); flt = [('mjd', '>', lo), ('mjd', '<', hi)]
    tbs = [pq.read_table(f'{ROOT}/data/derived/itf_{tag}.parquet', columns=cols, filters=flt)]
    if INJ:
        d = INJ if os.path.isabs(INJ) else f'{ROOT}/{INJ}'
        tbs.append(pq.read_table(f'{d}/det.parquet', columns=cols, filters=flt).cast(tbs[0].schema))
    tb = pa.concat_tables(tbs)
    return {c: tb.column(c).to_numpy(zero_copy_only=False) for c in cols}


_SIG = {}


def sigma_of(obs, tag=TAG):
    """Per-detection astrometric sigma (arcsec per coordinate) from results/sigma_obs_<tag>.json."""
    import json
    if tag not in _SIG:
        _SIG[tag] = json.load(open(f'{ROOT}/results/sigma_obs_{tag}.json'))
    S = _SIG[tag]; un, inv = np.unique(np.asarray(obs), return_inverse=True)
    return np.array([S['by_obs'].get(o, {}).get('sigma', S['default']) for o in un])[inv]


def det_index(D, trks):
    """Indices into D of all detections of the given tracklet ids (D sorted by trk)."""
    lo = np.searchsorted(D['trk'], trks); hi = np.searchsorted(D['trk'], trks, 'right')
    return np.concatenate([np.arange(a, b) for a, b in zip(lo, hi)]) if len(trks) else np.zeros(0, int)


def control_detections(Kw, Kc, D):
    """Detection unit vectors rotated the same way as their tracklets in a night-rotated control."""
    loc = np.searchsorted(Kw['trk'], D['trk'])
    ang = (np.arctan2(Kc['u1'][loc, 1], Kc['u1'][loc, 0]) - np.arctan2(Kw['u1'][loc, 1], Kw['u1'][loc, 0]))
    D2 = dict(D); D2['u'] = H.rot_z(D['u'], ang)
    return D2
