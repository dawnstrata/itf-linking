# LOG (append-only; dated decisions and results)

## 2026-12-19: Phase 0 and Phase 1

- **Project created** at `~/Desktop/Science/itf_linking/`, with git initialised (author dawnstrata, no-reply email).
  `.venv` uses Python 3.11 from the anaconda env `ool`. The system python3 is 3.7, which is too old. numba failed
  to build and is not used: plain numpy.
- **Disk:** 21 GB free at the start, not the 29 GB in the brief. Noted in CLAUDE.md.
- **ITF downloaded:** itf.txt.gz is 129,209,646 bytes, Last-Modified 2026-12-19 06:32:28 GMT. It is far under the
  2 GB ask threshold, so it was fetched directly to `data/raw/itf_2026-12-19.txt.gz`.
- **Ingest:** 8,929,947 lines in 80-column MPC1992 format, with satellite pairs S/s; the s-lines are attached
  as geocentric offsets. **1 malformed line dropped** (BCH0108, 947, 2004-03-28: Dec seconds "39 8").
  The result is 8,892,036 detections.
- **Decision: tracklet split gap 0.3 d, not 0.5 d.** With 0.5 d, some X05 (Rubin) trksubs chained detections over
  several nights, up to 218 detections in one "tracklet". This gives 2,516,692 tracklets; median span 0.64 h.
- **Wayback Machine** (for older ITF snapshots) refused TLS from this machine. **Decision:** build the "linked-out"
  validation set prospectively, from daily ITF diffs, from Phase 2a on.
- **Self-test** (`src/selftest.py`, synthetic F51 tracklets, 4 nights over 17 d, 0.1" noise) passes for
  main-belt, interstellar (e = 1.35), TNO 45 au, 300 au and retrograde orbits. All link and fit at 0.09–0.12" rms.
  **Important:** on a 17-day arc, the free 6-parameter fit puts the 300 au circular body at e = 43 and the 45 au
  body at e = 0.72. Short-arc eccentricities of distant objects are meaningless, so hyperbolic claims need the
  bound-vs-free Δχ² test and long arcs, and Track C uses Bernstein–Khushalani fits with a bound prior.
- **Feasibility A (distant pool):** of 1.82 M "clean" tracklets (n ≥ 3, span ≥ 20 min, rms ≤ 1"), **5,683 are
  kinematically consistent with r = 100–1000 au**. 4,481 of those are T09 (Subaru HSC), concentrated on nights
  around MJD 57963–5 (2017-07) and 58572–8 (2019-03). The median rate is 0.27"/hr and the 10th percentile
  0.04"/hr, so near-stationary artefacts are likely. 3,953 of the pool have another pool tracklet within 1° on a
  different night (0.7–120 d), so the cross-night pairs (352 k) are dense in HSC fields and need the control.
- **Feasibility B (lunation 2019-10-13 to 11-12, 31,687 tracklets):** at r = 2.4 au, ṙ = 0:

  | ε (au) | real candidates | control candidates |
  |---|---|---|
  | 5e-4 | 75 | 0 |
  | 1e-3 | 347 | 12 |
  | 1.5e-3 | 810 | 68 |

  Linking takes 0.1–0.2 s per hypothesis. Fits take 0.19 s median and 0.5 s mean; 18 of 40 real candidates
  passed. The full B run (4 hypotheses, ε = 1e-3, SkyBoT spot-check) is in `results/feasibility_2026-12-19.json`;
  see the next entry.
- **Literature** check written to `docs/LITERATURE.md` with [C]/[R] tags. Key finding: no published ITF search
  targets hyperbolic, retrograde or >100 au orbits, and none has injection-calibrated completeness.
  OrbitSift (Dec 2026) is the nearest, but it is built on NSC DR2, not the ITF.
- **Bug fixes during the feasibility runs:**
  - Nights were cut at 12h UTC, which splits Hawaiian (F51/F52/T09) nights. They now use local-noon boundaries
    from the observatory longitude (`heliolinc.night_of`). The self-test still passes.
  - SkyBoT returns a column-less table for an empty cone; this now counts as "no known object".
  - pyarrow has no `pq.concat_tables`; we use `pa.concat_tables`.
- **Feasibility B final** (lunation centred MJD 58784.15, r₀ = 2.0/2.4/2.8/3.2 au, ṙ = 0, ε = 1e-3):

  | | candidates | accepted orbits | tracklets linked |
  |---|---|---|---|
  | real | 1,168 | **137** | 417 |
  | control | 31 | **0** | 0 |

  Median rms 0.18". SkyBoT found **0 of 25** sampled real links to be known objects (60" cone): they are
  linkages of unknown objects. **7 have short-arc e > 1** (q 1.1–1.8 au). We read these as degenerate fits of
  ordinary objects, **not** ISO candidates. The fit cost is 591 s for this window: the bottleneck.
- **Decision:** stop at Phase 1 and send the plan to the user for review. No multi-week run has been started.
- **Paused** at the user's request after Phase 1. No jobs are running.

## 2026-12-19 (afternoon): resumed, Phase 2a

- **The user resumed and supplied PDFs** of Holman et al. 2018 (AJ 156, 135) and Heinze et al. 2022 (BAAS).
  - **Count discrepancy resolved:** ~41,000 validated clusters of ≥3 arrows plus 227,477 two-arrow clusters;
    the abstract's ">200,000" counts both.
  - HelioLinC's ITF run used d = 6×10⁻⁴ rad, dt = 5 d, γ = 0.4 and γ̇ within ±4×10⁻⁴: hyperbolic speeds were
    not searched.
  - Both papers cluster in position **and** velocity.
  - `docs/LITERATURE.md` and `PLAN.md` are updated.
- **Disk:** 17 GB free at resume, 15 GB at 15:30, falling because of other projects.
- **Fit speed:** propagation took 91% of the time, at ~17 Newton iterations per call. With a short-arc initial
  guess, a Stumpff series for |z| < 0.1, and light-time held fixed during each solve (re-derived at the end), the
  fit is **3.8× faster**. Propagator accuracy is unchanged: 1e-11 au or better against solve_ivp on 7 orbits,
  including e = 14.9 and close-range cases. The self-test passes.
- **Clustering:** 6-D, d² = |Δx|² + dt_v²|Δv|².
  - Global proper-subset removal **lost completeness** (138 → 88 accepted in the position-only baseline), because
    a failing superset hides its pure subsets. It is now off: candidates are fitted largest first, and tracklets
    are claimed by accepted links.
  - Tuning on the 2019-10/11 lunation (`results/tune/`):

    | setting | accepted (real) | accepted (control) | fits |
    |---|---|---|---|
    | position-only, ε = 1e-3 | 138 | 0 | 526 |
    | 6-D, dt_v = 2 d, ε = 2e-3, ṙ step 0.001 (V1n) | **173** | 0 | 498 |
    | same, ṙ step 0.0005 | 173 | — | — |

    The finer ṙ step gives an identical result. Larger ε (3–4e-3) does worse: big clusters fail.
- **Unusual short-arc fits** (12 with e > 1 and 6 with i > 90 in V1n): 10 of 12 are **T09 (HSC)-only links at
  mag 23–26 with implied speeds of 30–537 km/s and rms 0.35–0.56"**. Ordinary T09 links have median rms 0.18"
  (90th percentile 0.25"). These are most likely **mis-links of faint HSC tracklets** that only an extreme
  trajectory can join.
  - **Decision:** accept links by a per-observatory noise model. σ per site is the median linear-fit rms of
    n ≥ 3 tracklets (`results/sigma_obs_2026-12-19.json`): F51 0.17", W84 0.11", T09 0.17", G96 0.49",
    X05 0.10". The test is χ² p ≥ 1e-3 and max |res|/σ ≤ 5.
  - Result (V1s): 163 real / 0 control; unusual short-arc fits fall to 1 with e > 1 and 0 retrograde.
- **Significance test for unusual orbits (`src/vet.py`).** Two failed designs:
  - a penalty-constrained refit did not converge;
  - a fixed-r profile had poor seeds.

  The working design: seeds are HelioLinC states of the link's own tracklets over a (r, ṙ) grid; the
  lowest-χ² seeds on the ordinary side are refined, with the bound case parametrised so the orbit is bound by
  construction (speed = 0.999 v_esc σ(w)), and light-time re-derived each stage. On ordinary links it returns
  Δχ² = 0.0 as it should. On the V1n unusual links the best bound fits sit at the parabolic limit with large Δχ²,
  i.e. no bound orbit fits: consistent with mis-links, **not** evidence for ISOs. Hence Track A needs the
  per-survey χ² acceptance, a speed-plausibility cap and a hold-out test before anything is called a candidate.
- **Runner:** `src/run.py` (fcntl-locked JSON ledger, multi-process workers, stale-pid reclaim, disk guard) and
  `src/tracks.py` (MB/A/B grids and filters). The MB ledger has 268 windows with ≥500 tracklets (2003–2026),
  in a fixed shuffled order. First run: 10 windows, 5 workers.

## 2026-12-19 (late afternoon): first windows of MB, A and B

- **Self-test fixed:** after the 6-D change the test measured the cluster spread in position only, so ε was too
  small for the 6-D metric. It now uses the same metric as the clustering. PASS (5/5).
- **V1s (χ² acceptance) vs V1n:** 163 vs 173 real links, 0 control in both. Unusual short-arc fits drop from
  12 e>1 / 6 i>90 to 1 / 0. The T09 faint mis-links are gone.
- **MB ledger order** is a fixed shuffle (seed 0), so early windows sample all survey eras.
- **Track A pre-filters:**
  - The unbound/retrograde state filter is now applied *before* propagation (energy and angular momentum are
    conserved).
  - Tracklets in the Holman 2018 main-belt rate box (at r = 2.5 au) are removed first: 31,687 → 3,146 in the
    test window, and candidates per 60 hypotheses fall from 26,794 to 1,218. Without the cut, Track A would
    take ~10 min of linking per window plus hours of fitting.
- **Bug found and fixed:** the first Track A attempt crashed (detections not subset with the tracklets), and
  killing the parent with `pkill -f "run.py work"` left 6 spawned workers **orphaned** and still writing old-code
  window files. They were stopped by PID; the 3 stale window files were moved to `runs/trkA_v1/_stale/` and the
  windows re-run. `run.py` now has a parent-death watchdog, a `stop` command, and records the code version per
  window.
- **Results (10–17 windows per track):** see the table in STATUS.md. Real/control links: MB 160/0, A 12/0,
  B 24/0. The 7 unusual fits all have bound/prograde alternatives within Δχ² ≤ 2.7, so there are **no
  candidates**. As expected from the method, most A/B links are ordinary main-belt orbits that pass the loose
  state filters at a wrong (r, ṙ) hypothesis.
- **Cost:** Track A dense windows take ~400–1000 s; one Track B window (57574, 9.7k tracklets) took over 1 h.
  These need caps before Phase 2b.
- CLAUDE.md was not updated (the edit was blocked by the permission classifier); it is flagged in STATUS.md.

## 2026-12-23: Phase 2b launched (the user approved the full run)

- The straggler Track B window 57574.4998 finished on 2026-12-19: the real sample used the full 3600 s budget,
  fitting 4,788 of 14,250 candidates, and that truncation went **unrecorded**. Now `fit_candidates` records
  `truncated`, `n_unfitted_max` and `fit_budget_s` per sample, and `summary.py` counts truncated windows.
- The A and B budgets fall to 1200 s per sample (configs updated mid-run; each window records its own budget);
  MB stays at 3600 s.
- CLAUDE.md updated to Phase 2b (the user asked).
- Launched 1 MB + 2 A + 3 B workers under caffeinate (10 cores, other projects share the load). Disk: 22 GB free;
  the project uses 1.0 GB.

## 2026-12-23 (13:00): Track B complete; first "candidate" was Himalia

- **Track B (retrograde) finished all 268 windows in ~1 h:** 2,512 real / 0 control links; fit CPU 3.4 h.
- **The first vetted candidate was Jupiter's moon Himalia.** The link joined 3 tracklets of 4 detections each:
  T08 on 2026-11-08, G96 on 11-12 and R17 on 11-17, RA ~148°, Dec +14°, mag ~16. The short-arc fit gave e = 1.40,
  i = 178°, v∞ = 23 km/s, with Δχ² of 618 (bound) and 494 (prograde). SkyBoT puts Himalia 1.0″ from the T08 and
  R17 positions (V = 15.4). Planetary satellites are not identified by the MPC's minor-planet pipeline and stay in
  the ITF; motion around Jupiter mimics a strange heliocentric orbit over a few days.
- **Vetting fixes this exposed:**
  1. The Δχ² test used a uniform 0.25″ σ, while ATLAS sites have σ ≈ 2.3″ (T08) or no estimate (R17). It now
     uses per-site σ, with 1.0″ for sites without an estimate. Himalia's Δχ² falls to 28 (bound) and 22 (prograde).
  2. New flag: any detection within 3° of Jupiter, 2° of Saturn, 0.5° of Uranus or Neptune, or 0.2° of Mars.
  3. Every link that passes is checked with SkyBoT (satellites included); a match within 10″ rejects it.
- Re-vetted Track B: 13 unusual real fits, **0 candidates** (Himalia is flagged near Jupiter; the e = 306 W84
  link fails v∞ = 337 km/s). The old vetting is kept as `runs/trkB_v1/vetted_v0_uniform_sigma.json`.
- Lesson for Tracks A and C: satellites of the giant planets (and Mars's moons) are a known false-positive class
  in the ITF and need their own filter.

## 2026-12-23 (16:30): Phase 2b done for MB/A/B; all passing links followed up

- All 268 windows done for every track, no crashes; disk still 22 GB free. Totals in STATUS.md.
- **Controls:** 1 accepted control link in 25,657 control fits (MB track: an ordinary e = 0.15 orbit); 0
  unusual-orbit control links in any track.
- **Two MB links passed every vet; both are false** (`results/candidates_review_2026-12-23.json`):
  1. **58785.2540 (T09 only, mag 25–26, e = 1.33, Δχ² = 66).** The new `src/extend.py` found one extension
     tracklet, 60″ from both the free and the bound prediction, and the 4-tracklet refit prunes it. The sky
     rate falls 14.5 → 9.0″/h in 7 days: most likely two faint objects joined by a hyperbola.
  2. **60261.7834 (G96/F52/O18, mag ~22, e = 1.73, Δχ² = 12,372).** Motion is typical of a main-belt asteroid,
     yet no bound orbit fits, so the tracklets are not one object. The first tracklet is poor (rms 0.91″), and
     there is no extension within 7′ over ±45 d.
- **Rule adopted:** a 3-tracklet unusual-orbit link stays "unconfirmed" until an extension tracklet, fitted with
  the others, still rejects the ordinary orbit at Δχ² ≥ 9. The minimal 3-tracklet link has too little spare
  constraint for the Δχ² test alone.
- **Result: no ISO or retrograde candidate in the ITF residue for these tracks.** This is not yet a rate limit:
  completeness from injection comes next.

## 2026-12-23 (evening): Track C built and run

- **Design (`src/distant.py`).** At r ≳ 50 au, HelioLinC's straight-line heliocentric extrapolation at a wrong r
  fails over a season: Earth's path bends ~0.5 au in 120 d, so r would need gridding to ~0.1%. Instead the
  Bernstein–Khushalani tangent-plane equations are rearranged to be exactly linear in (α, β, α̇, β̇, γ = 1/r):
  θ = A + Ȧ t + γ g, with g = θ (O·n) − (O·e1, O·e2). The neglected terms (γ̇, gravity, light-time) are ≲ 3″ in a
  ±60 d window for r ≥ 30 au.
  - Each cross-night pair fixes the track as a linear function of γ; every other tracklet then gives a
    closed-form best γ and residual.
  - The largest γ-consistent group with a bound tangential speed, ≥ 3 nights and an arc ≥ 7 d is pre-screened
    by the linear 5-parameter BK fit, then fitted with the full topocentric fit.
  - Short arcs fix distance but not velocity, so free fits often give e > 1. If the bound-by-construction refit
    is acceptable (χ² p ≥ 1e-3), the bound orbit is adopted.
- **Pool:** 14,234 tracklets consistent with 30–1000 au (5,683 for ≥ 100 au); 9,202 are T09.
- **Self-test** (24 synthetic objects at 35–800 au injected into the densest HSC window, 58585): 22 recovered with
  distances good to ~1–3%. The two misses have a 7.0 d arc (at the limit) and 3 nights. No mixed links.
- **Full run:** 371 windows in ~5 min (4 workers): **97 real / 0 control links → 36 unique objects, all at
  30–70 au**, bound fits, 35 of 36 from Subaru HSC (T09, mag 23–26, in HSC-SSP fields: RA ≈ 150, 186, 340, 35).
  - SkyBoT finds no catalogued object at any of them; the nearest are unrelated main-belt asteroids ≥ 25″ away
    and ≥ 3 mag brighter.
  - The farthest is r = 70.1 ± 0.2 au (3 nights, 36 d arc, mag 25.2).
  - These look like real, faint TNOs that HSC observed and the MPC never linked. As always: candidates until
    recovered over another season.
- **Nothing at 100–1000 au.** This is not a limit until completeness is measured over the real cadence and
  footprint.

## 2026-12-24 (00:30): cross-season linking of the Track C objects

- **`src/xseason.py`.** A single-season arc fixes position, distance and angular rate, but not the radial
  velocity. So each object gets an orbit family: 25 fixed-ṙ refits over [−v_esc, v_esc], keeping those with
  χ² p ≥ 1e-3 (0–23 members).
  - Each family is predicted (topocentric, light-time corrected) onto all 48,289 ITF tracklets slower than
    8″/h, outside the object's own season.
  - Tracklets within 300″ of any member are refitted with the original detections, per season group and singly.
  - **Control:** the same search with the tracklets night-rotated, refitting rotated detections.
- **Search regions:** 72 chance-level tracklets in real vs 71 in control, so the region count alone means nothing.
- **Confirmed** (extension kept on ≥ 2 new nights): **2 real vs 0 control.**
  - **Object 7:** Rubin (X05) 2025-04-28 → 05-04 (mag 23.4–23.9) plus HSC (T09) 2026-02-19 → 04-20 (mag 24);
    357 d arc; a = 44.6, e = 0.10, i = 6.4°, q = 40.2 au; rms 0.14″, p = 0.67. Two telescopes, two seasons.
  - **Object 35:** HSC 2014-09-22 → 11-18 plus 2015-10-14 → 11-06 (mag 24.2–25.3); 410 d arc; a = 36.5,
    e = 0.19, i = 19.4°, q = 29.4 au; rms 0.21″, p = 0.62.
  - SkyBoT has no catalogued object at either.
- **Tentative** (one new tracklet): 8 real vs 2 control (object 16: 9 vs 7). These are not significant, and the
  ≥ 2-night rule stands.

## 2026-12-24 (01:30): known-object check of the two two-season TNOs

- **`src/known_check.py`.** JPL sb_ident (all catalogued objects, current orbits) in 2×2° fields at every tracklet
  epoch. Slow movers (< 8″/h) are listed with offsets and ephemeris errors. The automatic "consistent" test is
  useless: lost objects with errors of tens of degrees pass it. The real check is below.
- The fields are full of TNOs designated from the **same HSC/Rubin nights** (2026 DB93/DB88/DK92/DH88 with arcs
  2026-02-19 → 04-20; 2025 HK110, Rubin 2025-04-25 → 05-04; 2014 TU85, HSC 2014-09-18 → 2015-11-06).
  Their date ranges coincide with ours, which first suggested identity.
- **Compared at observation level** (MPC get-obs vs our ITF detections on the same nights), all are different
  objects:
  - object 7 vs 2026 DB93: 214–495″;
  - object 7 vs 2025 HK110: 1,076–1,109″;
  - object 35 vs 2014 TU85: 988–1,038″.
  - Orbits differ too (e.g. 2025 HK110 has i = 29.9° vs 6.4°).
- **Verdict:** neither object matches a catalogued object. Any object observed on these nights would have an
  accurate ephemeris there. The remaining loophole is a poorly determined object designated only from other
  nights and lying outside the 1° half-width fields.
- **Credit:** under MPC rules, discovery credit for a new designation would go to the HSC/Rubin observers; our part
  is the identification (linkage). Reporting is the user's decision.

## 2026-12-24 (02:30): Skydex novelty check: both two-season TNOs are already posted by others

- The user asked whether the finding is on Skydex. **Skydex (skydex.org) has many ITF-linking entries by others.** I
  searched the ITF trksub IDs of all 36 Track C objects in 350 solar-system finding pages:
  - **object 35** = J. Luo's `subaru-decam-43-h476281` (2026-12-14; same 4 Subaru nights; a ≈ 36.4 au, possible
    4:3 resonance);
  - **object 7** = `tnoa016+3199020` in J. West-Roberts's `mpc-itf-hsc-decam-kbo-links` (withheld there as a
    probable duplicate of GCT0465, G. Cerati);
  - objects 3, 4, 8, 10, 20 and 30 appear in other ITF-link entries (B. Schlichter, others).
- **The "match no catalogued object" verdict was right but incomplete. Calling them possibly new was wrong:**
  Skydex entries are not MPC designations, so MPC/JPL checks cannot see them.
- **Rule from now on:** before calling anything new, cross-match against `skydex.org/llms.txt` and its finding
  pages, by trksub ID and by position, in addition to MPC/JPL.
- **Upside:** 8 of our 36 blind Track C links reproduce independently posted objects. This is the "recover a
  known benchmark blind" step that Skydex asks for, and it validates the pipeline.
- **Data-quality issues reported on Skydex** for ITF codes 705, 309, T08 and G96 are listed in STATUS.md; to
  handle in the pipeline.

## 2026-12-24: injection harness built; it found a vetting bug
- `src/inject.py` injects synthetic objects only where real surveys reported ITF tracklets that night. Coverage
  comes from each wide survey's per-night dec range and minimum elongation, taken from its own ITF tracklets.
  The plain "near a real ITF tracklet" proxy turned out far too sparse: median 50 unlinked tracklets per night for
  F51 and 26 for G96. Depth is the 95th percentile of that survey's ITF magnitudes; rate limits are its
  1st–99.5th percentiles; fill factor 0.8; per-site σ. Codes 705/309 are excluded. The synthetic files are merged
  through `ITF_INJECT` (`window.load_trk`/`read_dets`, `distant.pool_index`). Injection runs skip the control.
  `src/inject_eval.py` scores recovery (≥ 3 own tracklets, ≥ 75% purity), efficiency and limits.
- **Bug found by injection (real impact):** `vet.significance(kind='prograde')` took seeds only from the link's
  own HelioLinC states. For a truly retrograde object these are all retrograde, so no prograde seed survived.
  Worse, the soft-penalty refit always ended a hair on the retrograde side and failed the strict side check.
  Result: dchi2 = None, counted as "not significant". **0 of 20 synthetic retrograde objects passed.** Fix: a hard
  prograde parametrisation (v_φ = softplus(w) ≥ 0) plus azimuthally mirrored seeds. Now 19 of 20 pass (the one
  failure has dchi2 = 1). Real runs were re-vetted; the old files are kept as `runs/*/vetted_v1_prograde_seedbug.json`.
  Four real links had dchi2 = None (3 MB, 1 B); the Track B one now fits with e = 306 (v∞ ≫ 100 km/s, a mis-link).
- An object-id collision across generator chunks (ids were chunk-local) was fixed before any results were used.
- Memory: 11 concurrent Python processes pushed macOS swap to 13 GB, and disk free fell from 21 to 13 GB. Since
  then ≤ ~7 processes are kept running.

## 2026-12-24 03:20: injection-recovery results
- Track B (retro_v1, 16,080 objects): recovery given ≥ 3 observed nights is 72–86 % at H 14–18; 97 % of a 300-object
  sample pass the fixed vets. Coverage is the binding term: only 3.9 % of objects are observed on ≥ 3 nights within ±15 d.
- Track A (iso_v1, 53,600 snapshots): recovery given observed is 43–56 %; vet pass 96 %. ISO 95 % limits, inactive
  nuclei, multiplicity 2: N(H<16) < 7e-4, N(H<17) < 1.3e-3, N(H<18) < 3e-3 au⁻³. These are 3–6× above an
  'Oumuamua-scaled expectation: consistent with the null, not constraining.
- Track C (distant_v1, 4,000 objects): the first run (injC_v1) gave 5–20 % beyond 100 au. Diagnosis: synthetic
  tracklets had raw endpoints and rms = 0, so the pool speed test assumed 0.1″ errors and rejected them. A harness
  bug, not a pipeline bug. After re-summarising with `tracklets.summarise` (injC_v2), V < 22 recovery is
  70 / 56 / 42 % at 30–100 / 100–300 / 300–1000 au under optimistic coverage, and 9 / 4 / 4 % under the pessimistic
  proxy coverage. The coverage model dominates the uncertainty. The null is not a Planet Nine constraint.
- MB re-vet after the prograde fix: one new pass, T09 window 57220 (trk 780079/787661/846850; e = 2.1, i = 162°, q = 0.22,
  v∞ = 68 km/s, 3 tracklets, 8 d arc, mag 24). Rates agree with the fit, but the extension test finds nothing within
  ~200″. Unconfirmed; most likely a chance alignment in a dense deep field.
