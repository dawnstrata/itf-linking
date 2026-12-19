"""Per-tracklet summary of an ingested ITF -> data/derived/trk_<tag>.parquet (resumable in chunks).

For each tracklet: a straight-line (great-circle, constant-rate) fit in unit-vector space to its detections gives
  t1, t2      first / last detection times (UTC MJD)
  u1x..u2z    fitted unit vectors (heliocentric ecliptic frame directions) at t1 and t2
  rate        arcsec/hour, pa (deg, E of N in equatorial), rms (arcsec) of the linear fit
  o1x..o2z    heliocentric ecliptic observer positions (au) at t1 and t2
  n, mag (mean, nan if none), obs, note2
Chunks of CHUNK tracklets are written to data/derived/trk_<tag>/part_XXXX.parquet; a finished chunk is skipped on
rerun, so the job is safe to kill at any time.

usage: python src/tracklets.py data/derived/itf_YYYY-MM-DD.parquet
"""
import sys, os, time, numpy as np, pyarrow as pa, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geometry import radec_to_unit_ecl, observer_helio, R_EQ2EC

CHUNK = int(os.environ.get('TRK_CHUNK', 250_000))
AS = np.rad2deg(1) * 3600


def summarise(T, lo, hi):
    trk = T['trk']; sel = (trk >= lo) & (trk < hi)
    k = trk[sel] - lo; nk = hi - lo
    t = T['mjd'][sel]; u = radec_to_unit_ecl(T['ra'][sel], T['dec'][sel])
    n = np.bincount(k, minlength=nk).astype(float)
    tm = np.bincount(k, t, nk) / n
    dt = t - tm[k]
    Stt = np.bincount(k, dt * dt, nk)
    um = np.stack([np.bincount(k, u[:, j], nk) for j in range(3)], 1) / n[:, None]
    Sut = np.stack([np.bincount(k, u[:, j] * dt, nk) for j in range(3)], 1)
    b = np.where(Stt[:, None] > 0, Sut / np.where(Stt > 0, Stt, 1)[:, None], 0.0)   # d u / d t  (per day)
    t1 = np.full(nk, np.inf); np.minimum.at(t1, k, t)
    t2 = np.full(nk, -np.inf); np.maximum.at(t2, k, t)
    U1 = um + b * (t1 - tm)[:, None]; U2 = um + b * (t2 - tm)[:, None]
    U1 /= np.linalg.norm(U1, axis=1, keepdims=True); U2 /= np.linalg.norm(U2, axis=1, keepdims=True)
    res = u - (um[k] + b[k] * dt[:, None])
    rms = np.sqrt(np.bincount(k, (res ** 2).sum(1), nk) / np.maximum(n - 2, 1)) * AS
    rms[n <= 2] = np.nan
    bperp = b - um * np.einsum('ij,ij->i', b, um)[:, None]
    rate = np.linalg.norm(bperp, axis=1) * AS / 24
    # position angle in equatorial frame
    ueq = um @ R_EQ2EC; beq = bperp @ R_EQ2EC
    ueq /= np.linalg.norm(ueq, axis=1, keepdims=True)
    north = np.array([0, 0, 1.0]) - ueq * ueq[:, 2:3]; north /= np.linalg.norm(north, axis=1, keepdims=True)
    east = np.cross(np.array([0, 0, 1.0])[None, :], ueq); east /= np.linalg.norm(east, axis=1, keepdims=True)
    pa_ = np.rad2deg(np.arctan2(np.einsum('ij,ij->i', beq, east), np.einsum('ij,ij->i', beq, north))) % 360
    mag = T['mag'][sel].astype(float); good = np.isfinite(mag)
    nm = np.bincount(k[good], minlength=nk)
    mmag = np.where(nm > 0, np.bincount(k[good], mag[good], nk) / np.maximum(nm, 1), np.nan)
    # first detection's metadata per tracklet
    idx = np.nonzero(sel)[0]
    order = np.argsort(k, kind='stable'); kk = k[order]
    fi = idx[order][np.r_[True, kk[1:] != kk[:-1]]]
    obs = T['obs'][fi]; note2 = T['note2'][fi]
    sx, sy, sz = T['sx'][fi], T['sy'][fi], T['sz'][fi]
    O1 = observer_helio(t1, obs, sx, sy, sz); O2 = observer_helio(t2, obs, sx, sy, sz)
    out = dict(trk=np.arange(lo, hi, dtype=np.int32), n=n.astype(np.int16), t1=t1, t2=t2,
               rate=rate.astype(np.float32), pa=pa_.astype(np.float32), rms=rms.astype(np.float32),
               mag=mmag.astype(np.float32), obs=obs, note2=note2)
    for nm_, A in (('u1', U1), ('u2', U2), ('o1', O1), ('o2', O2)):
        for j, c in enumerate('xyz'):
            out[nm_ + c] = A[:, j]
    return out


def main(path):
    tag = os.path.basename(path).split('.')[0].replace('itf_', '')
    outdir = f'data/derived/trk_{tag}'; os.makedirs(outdir, exist_ok=True)
    cols = ['trk', 'mjd', 'ra', 'dec', 'mag', 'obs', 'note2', 'sx', 'sy', 'sz']
    T = {c: pq.read_table(path, columns=[c]).column(0).to_numpy(zero_copy_only=False) for c in cols}
    ntrk = int(T['trk'].max()) + 1
    for lo in range(0, ntrk, CHUNK):
        fn = f'{outdir}/part_{lo // CHUNK:04d}.parquet'
        if os.path.exists(fn):
            continue
        t0 = time.time()
        out = summarise(T, lo, min(lo + CHUNK, ntrk))
        pq.write_table(pa.table(out), fn + '.tmp', compression='zstd'); os.replace(fn + '.tmp', fn)
        print(time.strftime('%H:%M:%S'), f'chunk {lo // CHUNK} done ({time.time() - t0:.0f} s)', flush=True)
    print('all chunks done', flush=True)


if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    main(sys.argv[1])
