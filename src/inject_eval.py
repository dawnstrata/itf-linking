"""Evaluate an injection run: which synthetic objects did the pipeline recover, and what completeness follows.

An object is RECOVERED in a window if an accepted real-sample link holds >= 3 of its tracklets and at least 75%
of the link's tracklets are its own. For the unusual-orbit tracks we also record whether the link's fitted
orbit shows the class property (e > 1 for iso, i > 90 for retro) and, optionally (--vet), whether vet.significance
rejects the ordinary alternative at dchi2 >= 9 (the candidate criterion used on the real data).

Outputs results/inject/<run>.json with per-object rows and binned efficiencies:
  iso:     efficiency vs H, and the effective search volume-time  sum_w(weight * w_imp * recovered)/N_per_window
           so that N_expected = n_ISO * (4/3 pi R^3) * V_eff_windows; 95% upper limit n < 3.0 / [...] (0 events)
  retro:   efficiency vs H (all objects; and among those observed on >= 3 nights)
  distant: efficiency vs V_opp and r (sky-averaged over |beta| <= 30 deg)

usage: python src/inject_eval.py <run> <inject-name> [--vet]
"""
import os, sys, json, glob, argparse, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('inj'); ap.add_argument('--vet', action='store_true')
    ap.add_argument('--vet-max', type=int, default=200)
    a = ap.parse_args()
    T = json.load(open(f'data/inject/{a.inj}/truth.json')); pop = T['pop']; objs = T['objects']
    for k, o in enumerate(objs):          # chunk-local ids in v1 truth files are not unique: renumber
        o['id'] = k
    owner = {t: o['id'] for o in objs for t in o['trks']}
    rec = {}
    for f in glob.glob(f'runs/{a.run}/win_*.json'):
        W = json.load(open(f))
        for L in W['real']['links']:
            ids = [owner.get(t) for t in L['trks']]
            if not any(i is not None for i in ids):
                continue
            vals, cnt = np.unique([i for i in ids if i is not None], return_counts=True)
            k = int(np.argmax(cnt)); oid = int(vals[k])
            if cnt[k] >= 3 and cnt[k] >= 0.75 * len(ids):
                prev = rec.get(oid)
                if prev is None or cnt[k] > prev['n_own']:
                    rec[oid] = dict(n_own=int(cnt[k]), n_link=len(ids), win=W['center'], e=L.get('e'), i=L.get('i'),
                                    r_fit=L.get('r_fit'), bound=L.get('bound'), link=L)
    rows = []
    for o in objs:
        r = rec.get(o['id'])
        row = dict(id=o['id'], cls=o['cls'], H=o['H'], n_trk=o['n_trk'], n_nights=o['n_nights'], V_min=o['V_min'],
                   recovered=r is not None)
        for k in ('weight', 'w_imp', 'vinf', 'a', 'e', 'r', 'V_opp', 'win'):
            if k in o:
                row['true_' + k] = o[k]
        if r:
            row.update(fit_e=r['e'], fit_i=r['i'], fit_r=r['r_fit'], fit_bound=r['bound'])
            row['class_property'] = (r['e'] is not None and r['e'] > 1) if pop == 'iso' else \
                (r['i'] is not None and r['i'] > 90) if pop == 'retro' else bool(r['bound'])
        rows.append(row)
    if a.vet and pop in ('iso', 'retro'):
        vet_rows(rows, rec, pop, a.vet_max)
    out = dict(run=a.run, inj=a.inj, pop=pop, n_obj=len(rows), n_observed3=sum(r['n_nights'] >= 3 for r in rows),
               n_recovered=sum(r['recovered'] for r in rows), rows=rows)
    out['bins'] = binned(rows, pop, T)
    os.makedirs('results/inject', exist_ok=True)
    json.dump(out, open(f'results/inject/{a.run}.json', 'w'), indent=0)
    print(f"{a.run}: {out['n_obj']} injected, {out['n_observed3']} observed on >= 3 nights, {out['n_recovered']} recovered")
    for b in out['bins']['table']:
        print('  ', b)
    if 'limit' in out['bins']:
        print('  limit:', out['bins']['limit'])


def vet_rows(rows, rec, pop, nmax):
    import vet
    import heliolinc as H
    from window import load_window, det_index
    from vetrun import vet_sigma, near_planet, VINF_MAX
    from geometry import elements
    kind = 'bound' if pop == 'iso' else 'prograde'
    import time
    cache = {}
    todo = [r for r in rows if r.get('recovered') and r.get('class_property')]
    rng = np.random.default_rng(0)
    if len(todo) > nmax:                    # random subsample: the vet pass fraction is then applied to the rest
        todo = [todo[i] for i in sorted(rng.choice(len(todo), nmax, replace=False))]
    todo.sort(key=lambda r: rec[r['id']]['win'])
    t0 = time.time()
    for k, r in enumerate(todo):
        if k % 10 == 0:
            print(f'  vet {k}/{len(todo)} ({time.time() - t0:.0f}s)', flush=True)
        L = rec[r['id']]['link']; c = rec[r['id']]['win']
        if c not in cache:
            cache = {c: load_window(c, 15.0)}
        K, D = cache[c]
        pos = {t: i for i, t in enumerate(K['trk'])}
        trks = [t for t in L['trks'] if t in pos]
        ii = det_index(D, np.array(trks)); Ks = {k: v[[pos[t] for t in trks]] for k, v in K.items()}
        s = vet.significance(np.array(L['state']), c, D['mjd'][ii], D['O'][ii], D['u'][ii], kind, Ks,
                             sig=vet_sigma(D['obs'][ii]))
        st = np.array(L['state']); vinf = elements(st[None, :3], st[None, 3:])['vinf'][0]
        planet = near_planet(D['mjd'][ii], D['u'][ii])
        r['dchi2'] = s['dchi2']
        # the real-data candidate criterion, minus SkyBoT (synthetic objects are never catalogued)
        r['significant'] = bool(s['significant'] and (not np.isfinite(vinf) or vinf <= VINF_MAX)
                                and L['n_nights'] >= H.MIN_NIGHTS and planet is None)


def binned(rows, pop, T):
    out = {}
    tab = []
    if pop in ('iso', 'retro'):
        edges = np.arange(14, 24.1, 1.0)
        for lo, hi in zip(edges[:-1], edges[1:]):
            b = [r for r in rows if lo <= r['H'] < hi]
            if not b:
                continue
            obs3 = [r for r in b if r['n_nights'] >= 3]
            recd = [r for r in b if r['recovered']]
            cp = [r for r in recd if r.get('class_property')]
            vt = [r for r in cp if 'significant' in r]
            sg = [r for r in vt if r['significant']]
            ent = dict(H=f'{lo:.0f}-{hi:.0f}', n=len(b), observed3=len(obs3), recovered=len(recd),
                       eff_given_observed=round(len(recd) / len(obs3), 3) if obs3 else None,
                       class_property=len(cp), vetted=len(vt), vet_pass=len(sg))
            if pop == 'iso':
                wsum = sum(r['true_weight'] * r['true_w_imp'] for r in b)
                ent['V_eff_frac'] = float(sum(r['true_weight'] * r['true_w_imp'] for r in recd) / max(len(b), 1))
                ent['V_eff_frac_class'] = float(sum(r['true_weight'] * r['true_w_imp'] for r in cp) / max(len(b), 1))
            tab.append(ent)
        # vet pass fraction (pooled over H: the subsample is small), applied to every bin
        VT = [r for r in rows if 'significant' in r]
        fpass = (sum(r['significant'] for r in VT) / len(VT)) if VT else None
        out['vet_pass_fraction'] = fpass; out['n_vetted'] = len(VT)
        if pop == 'iso':
            # n_win snapshots per window, objects per window per H bin = len(b)/n_windows; volume per snapshot
            R, R0 = T['r_iso'], 0.3
            vol = 4 / 3 * np.pi * (R ** 3 - R0 ** 3)
            nwin = len({r['true_win'] for r in rows})
            per_win = len(rows) / nwin
            lim = {}
            for ent in tab:
                nb = ent['n'] / nwin                  # snapshots per window in this H bin
                # expected window-detections per unit density: vol * nwin * (sum of weights of recovered / n in bin)
                ex = vol * nwin * ent['V_eff_frac_class'] * (fpass if fpass is not None else 1.0)
                lim[ent['H']] = dict(window_detections_per_unit_density_au3=ex,
                                     n95_upper_au3=(3.0 / ex) if ex > 0 else None)
            out['limit'] = dict(note='0 candidates observed; Poisson 95% upper limit 3.0 events. Expected counts are '
                                     'window-detections (an object seen in several windows counts several times), so '
                                     'divide n95 by the multiplicity (see the multiplicity estimate) for a conservative limit.',
                                per_H=lim, snapshots_per_window=per_win, n_windows=nwin)
    else:
        for lo, hi in zip(np.arange(18, 26.1, 1.0)[:-1], np.arange(18, 26.1, 1.0)[1:]):
            for rlo, rhi in ((30, 100), (100, 300), (300, 1000)):
                b = [r for r in rows if lo <= r['true_V_opp'] < hi and rlo <= r['true_r'] < rhi]
                if not b:
                    continue
                recd = [r for r in b if r['recovered']]
                tab.append(dict(V=f'{lo:.0f}-{hi:.0f}', r=f'{rlo}-{rhi}', n=len(b),
                                observed3=sum(r['n_nights'] >= 3 for r in b), recovered=len(recd),
                                eff=round(len(recd) / len(b), 4)))
    out['table'] = tab
    return out


if __name__ == '__main__':
    main()
