"""Parse an MPC Isolated Tracklet File (80-column MPC1992 format) into a compact parquet table.

Output (data/derived/itf_<date>.parquet), one row per detection:
  trk      int32   tracklet index (same trksub+obscode, detections < MAX_GAP_D apart)
  trksub   str     MPC trksub / packed provisional field (cols 6-12)
  mjd      float64 UTC MJD of the observation
  ra, dec  float64 degrees (J2000 as reported)
  mag      float32 (nan if blank); band  str
  obs      str     3-char MPC observatory code
  note2    str     column-15 program code (C = CCD, B = CMOS, S = satellite, V = roving, ...)
  sig_ra   float32 nominal astrometric quantization from the number of RA decimals (arcsec); not a real error
  sx,sy,sz float64 geocentric position of a space-based observer (au), nan otherwise

usage: python src/ingest.py data/raw/itf_YYYY-MM-DD.txt.gz [--max-lines N]
"""
import sys, os, gzip, argparse
import numpy as np

MAX_GAP_D = 0.3     # split a trksub+obscode group into tracklets at gaps larger than this (Chilean nights can be <0.5 d apart)
AU_KM = 149597870.7


def date_to_mjd(y, m, d):
    # vectorised Gregorian calendar -> MJD (Fliegel & van Flandern style)
    a = (14 - m) // 12
    yy = y + 4800 - a
    mm = m + 12 * a - 3
    jdn = np.floor(d).astype(np.int64) + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
    return jdn - 2400001 + (d - np.floor(d))


def parse(path, max_lines=None):
    opener = gzip.open if path.endswith('.gz') else open
    rows, sat, bad = [], {}, []
    with opener(path, 'rt', encoding='latin-1') as f:
        for i, line in enumerate(f):
            if max_lines and i >= max_lines:
                break
            line = line.rstrip('\n')
            if len(line) < 80:
                continue
            n2 = line[14]
            if n2 in 'sv':          # second line of a satellite / roving-observer pair
                key = (line[5:12], line[15:32], line[77:80])
                if n2 == 's':
                    try:
                        unit = line[32]
                        xyz = [float(line[34:45].replace(' ', '')), float(line[46:57].replace(' ', '')),
                               float(line[58:69].replace(' ', ''))]
                        if unit == '1':
                            xyz = [v / AU_KM for v in xyz]
                        sat[key] = xyz
                    except ValueError:
                        pass
                continue
            try:        # drop malformed rows (e.g. one 2004 line with '39 8' as Dec seconds); counted below
                int(line[15:19]); int(line[20:22]); float(line[23:32]); int(line[32:34]); int(line[35:37])
                float(line[38:44]); int(line[45:47]); int(line[48:50]); float(line[51:56])
                if line[65:70].strip():
                    float(line[65:70])
            except ValueError:
                bad.append(line); continue
            rows.append(line)
    n = len(rows)
    print(f'{len(bad)} malformed rows dropped', *bad[:5], sep='\n  ')
    cols = lambda s, e: np.char.strip(np.array([r[s:e] for r in rows]))
    trksub = cols(5, 12)
    obs = np.array([r[77:80] for r in rows])
    note2 = np.array([r[14] for r in rows])
    y = np.array([int(r[15:19]) for r in rows]); m = np.array([int(r[20:22]) for r in rows])
    d = np.array([float(r[23:32]) for r in rows])
    mjd = date_to_mjd(y, m, d)
    rah = np.array([int(r[32:34]) for r in rows]); ram = np.array([int(r[35:37]) for r in rows])
    ras_s = [r[38:44].strip() for r in rows]
    ras = np.array([float(s) for s in ras_s])
    ra = 15.0 * (rah + ram / 60 + ras / 3600)
    sgn = np.array([-1.0 if r[44] == '-' else 1.0 for r in rows])
    dd = np.array([int(r[45:47]) for r in rows]); dm = np.array([int(r[48:50]) for r in rows])
    ds = np.array([float(r[51:56]) for r in rows])
    dec = sgn * (dd + dm / 60 + ds / 3600)
    ndec = np.array([len(s.split('.')[1]) if '.' in s else 0 for s in ras_s])
    sig_ra = (15.0 * 10.0 ** (-ndec.astype(float)) / np.sqrt(12)).astype(np.float32)   # quantization only
    mag = np.array([float(r[65:70]) if r[65:70].strip() else np.nan for r in rows], dtype=np.float32)
    band = np.array([r[70] for r in rows])
    sx = np.full(n, np.nan); sy = np.full(n, np.nan); sz = np.full(n, np.nan)
    for i, r in enumerate(rows):
        if r[14] == 'S':
            v = sat.get((r[5:12], r[15:32], r[77:80]))
            if v:
                sx[i], sy[i], sz[i] = v
    # tracklets: sort by (trksub, obs, mjd), split at gaps
    order = np.lexsort((mjd, obs, trksub))
    key = np.char.add(trksub[order], obs[order])
    new = np.ones(n, bool)
    new[1:] = (key[1:] != key[:-1]) | (np.diff(mjd[order]) > MAX_GAP_D)
    trk = np.empty(n, np.int32); trk[order] = np.cumsum(new) - 1
    return dict(trk=trk, trksub=trksub, mjd=mjd, ra=ra, dec=dec, mag=mag, band=band, obs=obs, note2=note2,
                sig_ra=sig_ra, sx=sx, sy=sy, sz=sz)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('path'); ap.add_argument('--max-lines', type=int)
    ap.add_argument('--out')
    a = ap.parse_args()
    import pyarrow as pa, pyarrow.parquet as pq
    T = parse(a.path, a.max_lines)
    tag = os.path.basename(a.path).split('.')[0]
    out = a.out or f'data/derived/{tag}.parquet'
    os.makedirs(os.path.dirname(out), exist_ok=True)
    pq.write_table(pa.table(T), out, compression='zstd')
    print(f'{len(T["mjd"])} detections, {T["trk"].max() + 1} tracklets -> {out} '
          f'({os.path.getsize(out) / 1e6:.1f} MB)')


if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    main()
