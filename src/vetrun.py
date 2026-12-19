"""Vet the accepted links of a run: unusual-orbit significance, plausibility, provenance -> runs/<run>/vetted.json.

For every accepted link (real and control) with e > 1 (test 'bound') or i > 90 deg (test 'prograde'):
  dchi2 from vet.significance (constrained minus free), implied v_inf (km/s), geocentric distance, surveys, arc.
A link is an "unusual-orbit candidate" only if: dchi2 >= vet.DCHI2_MIN, v_inf <= VINF_MAX, >= MIN_NIGHTS nights.
The same flags are computed for control links, whose candidate count is the chance rate for the class.

usage: python src/vetrun.py <run>
"""
import os, sys, json, glob, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import heliolinc as H, vet
from window import load_window, det_index, control_detections
from geometry import sun_earth_helio, elements

VINF_MAX = 100.0      # km/s: far above known ISOs (26, 32, 58 km/s); faster is treated as implausible


def main(run):
    out = {}
    fn = f'runs/{run}/vetted.json'
    if os.path.exists(fn):
        out = json.load(open(fn))
    for wf in sorted(glob.glob(f'runs/{run}/win_*.json')):
        key = wf.split('win_')[1][:-5]
        W = json.load(open(wf))
        todo = {lab: [a for a in W[lab]['links'] if a['e'] > 1 or a['i'] > 90] for lab in ('real', 'control')}
        if key in out or not (todo['real'] or todo['control']):
            out.setdefault(key, dict(n_real=len(W['real']['links']), n_ctrl=len(W['control']['links']), rows=[]))
            continue
        c = W['center']; K, D = load_window(c, 15.0)
        rows = []
        for lab in ('real', 'control'):
            KK, DD = K, D
            if lab == 'control':
                KK = H.control_rotate(K, seed=int(c) % 100000); DD = control_detections(K, KK, D)
            pos = {t: i for i, t in enumerate(KK['trk'])}
            E = sun_earth_helio(np.array([c]))[0]
            for a in todo[lab]:
                ii = det_index(DD, np.array(a['trks']))
                Ks = {k: v[[pos[t] for t in a['trks']]] for k, v in KK.items()}
                args = (c, DD['mjd'][ii], DD['O'][ii], DD['u'][ii])
                st = np.array(a['state'])
                tests = [k for k, cond in (('bound', a['e'] > 1), ('prograde', a['i'] > 90)) if cond]
                sig = {k: vet.significance(st, *args, k, Ks) for k in tests}
                for s in sig.values():
                    s.pop('state_constrained', None)
                vinf = elements(st[None, :3], st[None, 3:])['vinf'][0]
                cand = all(s['significant'] for s in sig.values()) and (not np.isfinite(vinf) or vinf <= VINF_MAX) \
                    and a['n_nights'] >= H.MIN_NIGHTS
                rows.append(dict(sample=lab, trks=a['trks'], e=a['e'], i=a['i'], q=a['q'], a=a['a'],
                                 vinf_kms=None if not np.isfinite(vinf) else float(vinf),
                                 geo_au=float(np.linalg.norm(st[:3] - E)), arc_d=a['arc_d'], n_nights=a['n_nights'],
                                 rms=a['rms'], p=a.get('p'), obs=a.get('obs'), tests=sig, candidate=bool(cand)))
        out[key] = dict(n_real=len(W['real']['links']), n_ctrl=len(W['control']['links']), rows=rows)
        json.dump(out, open(fn + '.tmp', 'w'), indent=0); os.replace(fn + '.tmp', fn)
        print(time.strftime('%H:%M:%S'), key, f"{len(rows)} unusual, {sum(r['candidate'] for r in rows)} pass", flush=True)
    json.dump(out, open(fn + '.tmp', 'w'), indent=0); os.replace(fn + '.tmp', fn)
    R = [r for w in out.values() for r in w['rows']]
    for lab in ('real', 'control'):
        rr = [r for r in R if r['sample'] == lab]
        print(f"{run} {lab}: unusual fits {len(rr)}, passing all vets {sum(r['candidate'] for r in rr)}")


if __name__ == '__main__':
    main(sys.argv[1])
