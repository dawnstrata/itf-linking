"""Tune the clustering hyperparameters on one window: accepted links (real), accepted links (control), fit cost.

usage: python src/tune.py <name> <center> <half> <eps> <dt_v> <r-list> <rdot-list>   -> results/tune/<name>.json
"""
import os, sys, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import heliolinc as H
from window import load_window, control_detections
from linkwin import candidates, fit_candidates

name, center, half, eps, dtv = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
rs = [float(x) for x in sys.argv[6].split(',')]; rds = [float(x) for x in sys.argv[7].split(',')]
hyps = [(r, rd) for r in rs for rd in rds]
t0 = time.time()
K, D = load_window(center, half)
out = dict(name=name, center=center, half=half, eps=eps, dt_v=dtv, hyps=hyps, n_trk=len(K['t1']))
for label in ('real', 'control'):
    if label == 'real':
        KK, DD = K, D
    else:
        KK = H.control_rotate(K, seed=7); DD = control_detections(K, KK, D)
    tl = time.time(); cands = candidates(KK, hyps, center, eps, dtv, drop_sub=os.environ.get('DROP_SUB') == '1'); link_s = time.time() - tl
    acc, st = fit_candidates(cands, KK, DD, center)
    out[label] = dict(link_s=link_s, **st, n_acc=len(acc), n_trk_linked=int(sum(a['n_trk'] for a in acc)),
                      n_e_gt_1=int(sum(a['e'] > 1 for a in acc)), n_retro=int(sum(a['i'] > 90 for a in acc)))
    if label == 'real':
        out['real_links'] = acc
    print(name, label, out[label], flush=True)
os.makedirs('results/tune', exist_ok=True)
json.dump(out, open(f'results/tune/{name}.json', 'w'))
print(name, 'done', f'{time.time() - t0:.0f} s', flush=True)
