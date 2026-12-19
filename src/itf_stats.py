"""Summary statistics of an ingested ITF parquet -> results/itf_stats_<tag>.json (+ printed)."""
import sys, os, json, numpy as np, pyarrow.parquet as pq
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
path = sys.argv[1]; tag = os.path.basename(path).split('.')[0]
T = pq.read_table(path).to_pydict()
mjd = np.array(T['mjd']); trk = np.array(T['trk']); obs = np.array(T['obs']); n2 = np.array(T['note2'])
sig = np.array(T['sig_ra']); mag = np.array(T['mag'])
ntrk = trk.max() + 1; nper = np.bincount(trk)
yr = 1858.87 + mjd / 365.25
ocode, ocount = np.unique(obs, return_counts=True); o = np.argsort(-ocount)
# tracklet-level
first = np.zeros(ntrk); np.minimum.at(first, trk, 0); tmin = np.full(ntrk, np.inf); np.minimum.at(tmin, trk, mjd)
tmax = np.full(ntrk, -np.inf); np.maximum.at(tmax, trk, mjd)
span_h = (tmax - tmin) * 24
S = dict(n_det=int(len(mjd)), n_trk=int(ntrk), mjd_min=float(mjd.min()), mjd_max=float(mjd.max()),
         det_per_trk={str(k): int((nper == k).sum()) for k in range(1, 8)} | {'>=8': int((nper >= 8).sum())},
         trk_span_hours_pct={p: float(np.percentile(span_h, p)) for p in (5, 25, 50, 75, 95)},
         det_by_year={str(int(y)): int(c) for y, c in zip(*np.unique(np.floor(yr), return_counts=True))},
         top_obs=[(str(ocode[i]), int(ocount[i])) for i in o[:30]], n_obscodes=int(len(ocode)),
         note2={str(k): int(c) for k, c in zip(*np.unique(n2, return_counts=True))},
         sig_ra_quant_arcsec={f'{k:.4f}': int(c) for k, c in zip(*np.unique(sig, return_counts=True))},
         mag_pct={p: float(np.nanpercentile(mag, p)) for p in (5, 50, 95)}, mag_blank=int(np.isnan(mag).sum()),
         n_trk_ge2=int((nper >= 2).sum()))
os.makedirs('results', exist_ok=True)
json.dump(S, open(f'results/itf_stats_{tag}.json', 'w'), indent=1)
print(json.dumps(S, indent=1))
