"""Summarise runs: windows done, tracklets searched, accepted real/control links, unusual fits, vetted candidates.

usage: python src/summary.py run1 [run2 ...]   -> prints a markdown table and writes results/summary.json
"""
import os, sys, json, glob
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def one(run):
    wins = [json.load(open(f)) for f in sorted(glob.glob(f'runs/{run}/win_*.json'))]
    V = json.load(open(f'runs/{run}/vetted.json')) if os.path.exists(f'runs/{run}/vetted.json') else {}
    rows = [r for w in V.values() for r in w['rows']]
    s = dict(run=run, windows=len(wins), tracklets=sum(w['n_trk'] for w in wins),
             tracklets_used=sum(w.get('n_trk_used', w['n_trk']) for w in wins),
             real=sum(len(w['real']['links']) for w in wins), control=sum(len(w['control']['links']) for w in wins),
             real_fits=sum(w['real']['n_fit'] for w in wins), control_fits=sum(w['control']['n_fit'] for w in wins),
             fit_cpu_h=sum(w['real']['fit_s'] + w['control']['fit_s'] for w in wins) / 3600,
             unusual_real=sum(r['sample'] == 'real' for r in rows), unusual_ctrl=sum(r['sample'] == 'control' for r in rows),
             cand_real=sum(r['sample'] == 'real' and r['candidate'] for r in rows),
             cand_ctrl=sum(r['sample'] == 'control' and r['candidate'] for r in rows),
             vetted_windows=len(V),
             truncated=sum(w['real'].get('truncated', False) or w['control'].get('truncated', False) for w in wins))
    return s


if __name__ == '__main__':
    S = [one(r) for r in sys.argv[1:]]
    json.dump(S, open('results/summary.json', 'w'), indent=1)
    print('| run | windows | tracklets (used) | accepted real / control | fits real / control | unusual fits real / control | vetted candidates real / control | fit CPU h |')
    print('|---|---|---|---|---|---|---|---|')
    for s in S:
        print(f"| {s['run']} | {s['windows']} | {s['tracklets']:,} ({s['tracklets_used']:,}) | {s['real']} / {s['control']} | "
              f"{s['real_fits']} / {s['control_fits']} | {s['unusual_real']} / {s['unusual_ctrl']} | "
              f"{s['cand_real']} / {s['cand_ctrl']} | {s['fit_cpu_h']:.2f} |")
