# PLAN: linking the MPC Isolated Tracklet File for interstellar, retrograde/captured and very distant objects

Status: **draft for discussion (2026-12-19). No multi-week run is launched until the user approves.**
Numbers marked (measured) come from `results/itf_stats_itf_2026-12-19.json` and
`results/feasibility_2026-12-19.json`; the literature behind each choice is in `docs/LITERATURE.md`.

## 1. What the ITF contains (measured on the 2026-12-19 snapshot)

- **File:** `https://minorplanetcenter.net/iau/ITF/itf.txt.gz` is **129 MB** gzipped (1.2 GB of text) and is
  re-written daily (last modified 2026-12-19 06:32 UTC). It uses the 80-column MPC1992 format; there is no ADES
  version. We keep the gz plus a 178 MB parquet. The download was well under the 2 GB threshold.
- **Size:** 8,929,947 lines → **8,892,036 detections** in **2,516,692 tracklets**. Tracklets are grouped by
  trksub plus observatory code and split at gaps > 0.3 d; 0.3 d rather than 0.5 d, because Chilean nights can be
  less than 0.5 d apart. **One malformed line was dropped.** For comparison, HelioLinC's 2018 ITF had ~14 M
  observations [C-sum]: the MPC has since linked or removed much of it.
- **Detections per tracklet:** 3 (1.11 M), 4 (0.90 M), 2 (0.35 M), ≥5 (0.15 M), 1 (7.7 k). Median tracklet span
  **0.64 h**; 95th percentile 2.5 h.
- **Date span:** a handful of 1950s–1980s plates; real coverage from 1998; most data 2005–2026, at
  0.3–0.8 M detections per year (peaks 2015 and 2019).
- **Surveys:** 887 observatory codes. The top ten are F51 Pan-STARRS1 (2.57 M), W84 DECam (1.07 M), F52 PS2 (1.01 M),
  G96 Mt Lemmon (0.98 M), T09 Subaru HSC (0.88 M), V00 Bok (0.53 M), 705 SDSS (0.45 M), 691 Spacewatch (0.25 M),
  309 Paranal (0.15 M) and 703 Catalina (0.11 M). **X05, Rubin's Simonyi Survey Telescope, already has 70,835
  detections**, and C51 WISE/NEOWISE is present as space-based observations with geocentric offsets.
- **Astrometric quality:** the format reports RA to 0.01 s (0.15") or 0.001 s (0.015"): about 50/50 here.
  The true errors are survey-dependent, ~0.1–0.3" for modern CCD/CMOS. The linear-fit rms per tracklet is a
  usable error proxy (`trk_*/rms`). The magnitudes are faint: median V ≈ 22.0, 95th percentile 24.3. **The ITF is
  mostly faint, short tracklets that the surveys and the MPC could not link: the hard residue, rich in false
  tracklets.** HelioLinC 2018 reported spikes of same-night, same-observatory artefacts.
- **Caveat:** the ITF is a moving target. The MPC removes tracklets once it links them, and the file is
  re-written daily. We pin a dated snapshot for each run and record its sha256.

## 2. Linking method

The core is HelioLinC: Holman et al. 2018, and HelioLinC3D in Rubin's pipeline. It is extended in three
directions, one per science case, each with its own hypothesis grid and state-space filter. The **filter is the
key efficiency trick**: most of the ITF is main-belt, and we do not need to link the main belt. We only keep
tracklets whose heliocentric state, under the hypothesis, is in the target region.

**Per-window step** (`src/heliolinc.py`, built and tested):
1. Fit a constant-rate line to each tracklet: two endpoint directions, rate, and fit rms.
2. Under a hypothesis (r₀, ṙ) at tref, place both endpoints at r(t). That gives a heliocentric position and
   velocity, which is light-time corrected and propagated two-body (universal variables, so it handles
   hyperbolic orbits) to tref.
3. KD-tree neighbourhoods are candidate links when they cover ≥3 distinct nights. **Changed after reading Holman
   2018 and Heinze 2022:** the clustering metric includes velocity, d² = |Δx|² + dt²|Δv|² with dt ≈ 5 d, rather than
   position alone. Proper subsets and duplicate-exposure tracklets are dropped before fitting.
4. A topocentric, light-time-corrected least-squares orbit fit (`src/orbitfit.py`) is made to all detections.
   It drops the worst tracklet up to 3 times, and accepts the link if rms ≤ 0.6" and the maximum residual is
   ≤ 2".

**Track A: hyperbolic / interstellar.** Windows are lunations (±15 d around new moon), ~280 windows in 2003–2026.
The grid is r₀ ∈ 0.6–12 au (~40 log steps) × ṙ ∈ ±0.035 au/d (up to ~60 km/s; ~35 steps). **Filter:** keep a
tracklet state only if its speed is ≥ 0.85 × the local escape speed, a lenient cut chosen because tracklet
velocities are noisy. Also, first exclude tracklets inside the Holman et al. 2018 main-belt rate box at r = 2.5 au.
HelioLinC's own ITF run used radial rates within ±4×10⁻⁴ only (Holman 2018 §6.2), so hyperbolic speeds in the ITF
are, as far as we know, unsearched. Fitted links go through an **unbound test**: Δχ² between the best fit constrained to
e < 1 and the free fit, with the arc length recorded. A short-arc "e > 1" alone is never a claim; our self-test
fitted a 300 au circular orbit as e = 43 on a 17-day arc.

**Track B: retrograde / captured-looking.** Same windows, with the main-belt to Jupiter grid r₀ ∈ 1.2–6 au plus
a near-Earth grid 0.8–1.3 au. **Filter:** the heliocentric angular momentum under the hypothesis points
retrograde (i > 90°, with a 3σ margin from the tracklet velocity), *or* the geocentric energy under a
geocentric hypothesis is bound to Earth. The latter catches temporarily captured objects and is a small separate
geocentric-HelioLinC variant: r is measured from the geocentre, and distances are 0.002–0.05 au. Follow-up then
tests for retrograde Centaurs, Trojans and co-orbitals, and for Earth or Jupiter quasi-satellites.

**Track C: distant, 30–1000 au.** At r ≳ 50 au, the velocity from a 40-minute tracklet is useless: its error is
comparable to the escape speed (measured). So for Track C:
- the windows are **seasons** (±75 d around each opposition per survey, overlapping);
- the grid is r₀ ∈ 30–1000 au, ~30 log steps, with ṙ = 0 ± v_esc;
- clustering uses the **positions only**, scanning a grid of tangential velocities |v_t| ≤ v_esc(r)
  (shift-and-stack in heliocentric space). Alternatively, every cross-night pair within the allowed motion
  defines a velocity, and the pairs are clustered in (position, velocity), the same Lambert-pair habit as
  `tess_tno_search`.

The **input pool** for r ≥ 100 au is tracklets that are kinematically consistent with such a body (feasibility
test A): **5,683 tracklets (measured)**. 79% are T09 Subaru HSC, concentrated on a few nights (2017-07 and
2019-03). Many have near-stationary rates, around 0.04"/hr, which are likely artefacts. For 30–100 au the pool
is larger and will be measured in Phase 2a. The fits use the Bernstein–Khushalani parametrisation with a bound
prior; a link needs ≥3 nights over ≥2 weeks to count, and ≥2 seasons to count as an orbit. **A P9/P-Y
hypothesis enters as a prior box** (a 300–800 au, r 300–700 au, V 20–25; P-Y: r 100–200 au, tilted plane) used
only to rank candidates. The test is the same.

**Cross-window stage, all tracks.** Single-window links get an orbit with covariance. Each orbit is projected
into neighbouring windows and earlier seasons to pick up more tracklets (precovery inside the ITF), like the
third-sector extension in `tess_tno_search`. A link that grows to multi-opposition is the strongest internal
evidence.

## 3. Compute and disk

**Measured on one lunation (2019-10/11, 31,687 tracklets):**
- linking a hypothesis takes 0.1–0.2 s;
- at ε = 1e-3 au, about 350–420 candidates per main-belt hypothesis;
- a fit takes 0.19 s median and 0.5 s mean (max 5.6 s), and **137 of 1,168** real candidates became accepted
  orbits, against 0 of 31 in the control (§8).

**Estimates:**
- Linking is negligible: 1,400 hypotheses × 0.2 s ≈ 5 min per window.
- Fits dominate. The state-space filters cut the candidates; a guess, to be measured in Phase 2a, is ~1–3 k fits
  per window for Track A. That is 30 min per window per core and ~280 windows → **~140 core-hours**, or
  ~2–4 days on 4 performance cores plus 6 efficiency cores.
- Track B: similar. Track C: small pool, but long windows and pair clustering, so hours rather than days.
- Completeness injections run the same pipeline at least 3 times (see §5).
- **Total: about 2–3 weeks of wall time** including injections, with pauses. Making the fit faster is a Phase 2a
  task: analytic Jacobian, a cache keyed on tracklet sets, and cheap Gauss/Lambert pre-screening.
- **Parallel split:** by **window (epoch)**, since windows are independent. Track C splits by **season ×
  ecliptic-longitude band** (overlapping by the maximum motion per season). There are N workers =
  `os.cpu_count() - 2`, each owning windows from a shared ledger. Ledger entries move pending → running(pid) →
  done/failed, with atomic JSON writes; a run restarts at the first pending window and a stale running(pid)
  is reclaimed.
- **Disk:** the input is 129 MB raw + 178 MB parquet + 245 MB tracklet table (could shrink to float32, ~120 MB).
  Per window we keep only the accepted links (IDs and orbit, ~10–100 kB). The expected total is < 1 GB. Runs
  stop if free disk drops below 5 GB. No large downloads are needed: the optional JPL DE440s kernel is 32 MB,
  and MPCORB, for the known-object match, is ~250 MB gz, which we stream and do not keep.

## 4. Controls (chance links)

1. **Night-rotated ITF (built):** every night's tracklets are rotated about the ecliptic pole by a random
   ±1–3°. This keeps the per-night geometry and the density, and breaks real links. The same pipeline runs on it,
   and the surviving links are the chance-link background for each track and window.
2. **Time-shuffled ITF:** tracklets are reassigned among nights of the same survey within a window, keeping
   their sky position. This breaks physical continuity while keeping the survey footprints.
3. **Time-reversed** (Track C, as in `tess_tno_search`): t → −t about tref, with the observer positions
   mirrored.

A candidate class (say "hyperbolic links") is only interesting if the real count significantly exceeds the
control count, and each individual candidate must survive §6 on its own.

## 5. Completeness (injection–recovery into the real ITF)

Synthetic tracklets are injected with the real survey cadence and footprints. Each injected tracklet borrows a
real tracklet's time, observatory, detection count, spacing and rms. It is placed on a synthetic orbit wherever
that orbit is in the real tracklet's field (within ~1° of the borrowed tracklet) and brighter than that
survey's limiting magnitude (from the tracklet magnitude distribution per observatory).

The populations:
- **ISOs:** an isotropic, Galactic-velocity-weighted population (v∞ 10–60 km/s, q 0.5–10 au, H grid), following
  the Engelhardt et al. 2017 recipe.
- **Retrograde Centaurs and TCOs:** temporarily captured objects, Earth-bound for weeks to months.
- **Distant objects:** TNOs, detached objects and P9/P-Y-like bodies at 30–1000 au, H grid.

Efficiency ε(H, q, v∞, …) is measured as the fraction recovered as a vetted link. Injections are done in batches
of ≤1% of the tracklets, so the density is not perturbed. This gives a rate limit: an expected number of
detected ISOs N = n₀ × ∫ ε dV dt, giving a 90% upper limit on n₀ if zero are found.

## 6. Validation and vetting

**Validation target: known objects in, and linked out of, the ITF.**
- (i) **Known objects still in the ITF:** propagate MPCORB, streamed, to the window epochs and match. Every main-
  belt link we make should mostly match MPCORB objects, and the main-belt hypotheses give a real recovery
  fraction. The SkyBoT spot-check is in §8.
- (ii) **Linked out:** start **daily ITF snapshots now**: 129 MB per day, keeping only a small ID diff. Tracklets
  that disappear were linked by the MPC, and we look up their designations through MPC services. After 2–4
  weeks this is a blind test set that we did not see linked. Wayback Machine snapshots of older ITFs are
  unreachable from this machine (TLS refused).
- (iii) The synthetic self-test (`src/selftest.py`) passes for main-belt, hyperbolic (e = 1.35), TNO, 300 au and
  retrograde orbits.

**Vetting chain for a candidate** (order: cheap first):
1. The orbit-fit quality, plus a **hold-out**: refit without one night and predict it; the held-out residual
   must be < 1".
2. Per-tracklet sanity: the rate and position angle agree with the orbit, magnitudes are consistent, and the
   tracklet is not stationary, not on a bright star or satellite trail, and not a known artefact night or site.
3. **Known-object cross-match:** MPC (the MPChecker API or MPCORB), JPL SBDB/Horizons, IMCCE SkyBoT. This
   rejects known objects, which are then validation successes.
4. **Real-vs-control significance** for that class.
5. **Precovery:** project the orbit with covariance onto other ITF windows, then onto public archives:
   - the SSOIS/CADC footprint search covers MegaCam, DECam, HSC and others;
   - the PS1 DR2 detection catalog;
   - the NOIRLab Source Catalog;
   - ZTF;
   - the Rubin DP2 catalogs where public.
   The `tess_tno_search` PS1 tools are the model.
6. Only after an **independent recovery** (precovery in a different survey, or new observations) is anything
   reported to the MPC or called more than a "candidate".

## 7. Success criteria and publishable nulls

- **Engineering success:**
  - main-belt hypotheses recover known ITF objects with high efficiency (≥ 80% of linkable injected objects);
  - control links are less than 5% of accepted real links per track;
  - the efficiency maps are complete.
- **Science success:** any candidate that passes the full vetting chain (§6.1–6.6). New unusual orbits are
  reported to the MPC as candidates with full provenance.
- **Publishable null products:**
  - **an ISO number-density upper limit** from the ITF, as a function of H and v∞, in the style of Engelhardt
    et al. 2017 but from the unlinked-tracklet archive. As far as we found, this has not been done.
  - an efficiency-calibrated limit on retrograde Centaurs and TCOs in the ITF;
  - **an efficiency map for distant slow movers (30–1000 au) in the ITF**, including a statement on P9/P-Y-like
    bodies over the sky the ITF covers to its depth (mostly HSC and DECam, V ≲ 24–25). This complements the
    Brown et al. 2024 PS1 search.
  - Plus a public catalogue of all accepted links (most of them ordinary asteroids), which feeds back to the MPC.
- **Later phase:** newly linked distant objects with multi-opposition orbits feed a bias-modelled P9/P-Y
  clustering test.

## 8. Feasibility results (2026-12-19)

**A. Distant pool (all 2.52 M tracklets, 2 s).**
- Of 1,822,949 clean tracklets (n ≥ 3, span ≥ 20 min, rms ≤ 1", not space-based), **5,683** are kinematically
  consistent with some r in 100–1000 au.
- By survey: T09 HSC 4,481 (of 214 k clean), G96 385, F51 61 and F52 55 (of 1.04 M). The PS1 and Mt Lemmon
  tracklets are mostly too short or too noisy to separate slow movers; HSC is deep and slow enough.
- 3,953 have a partner within 1° on another night 0.7–120 d away (352 k pairs). That is dense, so Track C needs
  pair clustering plus the control.
- The 30–100 au pool is to be measured in Phase 2a.

**B. One lunation, main-belt grid (2019-10-13 to 11-12; 31,687 tracklets, 114,323 detections; r₀ = 2.0, 2.4,
2.8, 3.2 au; ṙ = 0; ε = 1e-3 au):**

| | candidates | accepted orbits (≥3 nights, rms ≤ 0.6", max ≤ 2") | tracklets linked | fit time |
|---|---|---|---|---|
| real | 1,168 | **137** | 417 | 591 s |
| night-rotated control | 31 | **0** | 0 | 28 s |

- Median fit rms is 0.18". The accepted links have 3–4 tracklets on 3–4 nights, over up to ~30 d.
- **SkyBoT:** 0 of 25 randomly chosen accepted links has a known object within 60" of its first detection. The
  links are not known objects, as expected for the ITF. They are linkages of unknown objects, and the zero
  control count says they are very unlikely to be chance.
- **7 of 137 accepted links fit with e > 1** (q 1.1–1.8 au). On 2–4-week arcs these are the expected degenerate
  short-arc fits of ordinary objects, **not** interstellar candidates. This confirms that Track A needs the
  bound-vs-free Δχ² test and arc extension before anything is flagged.
- No retrograde fits (i > 90°) at this grid.
- **Bugs found and fixed during the test:**
  - nights were first cut at 12h UTC, which splits Hawaiian nights; they now use local-noon boundaries per site,
    which took the count from 165 to 137 accepted;
  - SkyBoT returns a column-less table for an empty cone, which is now handled.
- **Compute implication:** 0.5 s per fit × ~300 candidates per hypothesis is the bottleneck. With the
  Track A/B state filters, a fitted-set cache and an analytic Jacobian, the target is ≤ 0.05 s per fit before
  Phase 2b.


## 9. Milestones and checkpoints

| Phase | Content | Exit check |
|---|---|---|
| 0 | Anchors (CLAUDE.md, STATUS.md, LOG.md) | done |
| 1 | Literature, plan, ingest, feasibility | done. **User review of this plan.** |
| 2a (≈3–4 d) | Speed up fits; ledgered parallel runner; Track A/B filters; MPCORB matcher; daily ITF snapshot diff job; first 10 windows real + control; injection harness | Control/real ratio and main-belt recovery measured; compute estimate firmed up. **User checkpoint.** |
| 2b (≈1–2 wk) | Tracks A and B over all windows + controls; Track C over all seasons + controls | Ledger complete; candidate lists vetted §6.1–4 |
| 3 (≈1 wk) | Injection runs (≥3 passes); efficiency maps; N-body refits of survivors; precovery | Efficiency maps; candidate dossiers |
| 4 | Write-up (RNAAS or AJ); public repo releases; MPC submission of any vetted candidates | User review |

There is a public repo `dawnstrata/itf-linking` at Phase 2a, once the first results are in, with `STATUS.md`
and `LOG.md` kept current and regular commits.

## 10. Manual / user-only items

- **None strictly required to proceed:** the ITF, MPCORB, SkyBoT, JPL, SSOIS and PS1 are all public with no
  login.
- ~~Holman 2018 AJ and Heinze HelioLinC3D~~: **received from the user 2026-12-19.** They are read and folded into
  `docs/LITERATURE.md`, and the clustering metric and pre-filters are updated.
- Optional: an **MPC account / API token** if we later want bulk identification queries beyond public rate
  limits, and for submitting candidate orbits to the MPC as Craig Walton.
- Optional: **Rubin data-rights status** (only if you hold LSST data rights, through a US/Chile institution or
  in-kind). That would allow DP2/DR1 Solar System products for precovery beyond the public MPC stream. It is not
  needed for the plan.
