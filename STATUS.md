# STATUS: overwritten at each milestone

**Updated:** 2026-12-24 03:20 GMT (injection-recovery done)
**Phase:** 2a (development plus first windows). The user said "resume" on 2026-12-19 and supplied the Holman 2018
and Heinze 2022 PDFs. Phase 2b approved and launched on 2026-12-23.

## Running jobs
None. Injection-recovery (A, B, C) finished on 2026-12-24 at 03:10.

## Injection-recovery results (2026-12-24; `results/inject/`)
Synthetic objects are observed only where real surveys reported ITF tracklets (`src/inject.py`), run through the
unchanged pipeline with `ITF_INJECT`, and scored by `src/inject_eval.py`.
| population | injected | observed ≥ 3 nights | recovered given observed | pass vets | notes |
|---|---|---|---|---|---|
| ISO (Track A, ±15 d snapshots in an 8 au sphere) | 53,600 | 689 | 43–56 % (H 14–18) | 96 % of 300 | MBA-rate pre-filter costs some |
| retrograde a 1–6 au (Track B) | 16,080 | 619 | 72–86 % (H 14–18) | 97 % of 300 | after the vet fix below |
| distant 30–1000 au, V_opp < 22 (Track C) | 2,010 | ~90 % (in 28 yr) | 70 / 56 / 42 % at 30–100 / 100–300 / 300–1000 au | — | optimistic coverage; pessimistic 9 / 4 / 4 % |
- **ISO limit** (`iso_limit_2026-12-24.json`; 0 candidates, 95 %, inactive nuclei, multiplicity 2):
  N(H<16) < 7e-4, N(H<17) < 1.3e-3, N(H<18) < 3e-3 au⁻³. An 'Oumuamua-based density (~0.1 au⁻³ for H < 22,
  slope 0.5) predicts 1e-4 / 3e-4 / 1e-3. **The limit is 3–6× weaker than expectation: consistent, not yet constraining.**
- **Distant bodies:** for V < 22 within 30° of the ecliptic, the chance Track C would have linked a body at
  100–1000 au lies between ~4 % (only near real ITF tracklets) and ~50 % (whole nightly survey footprint). Beyond
  V ≈ 22 only the deep surveys contribute, so efficiency is < 8 %. **The null is not a meaningful Planet Nine constraint.**
- **Bug found and fixed:** prograde vetting could never test a truly retrograde link (dchi2 = None, which counted
  as rejection). MB/A/B were re-vetted. Track B still has 0 candidates. MB now passes 3, all 3-tracklet links:
  the 2 known mis-links plus a new T09 link in window 57220 (e = 2.1, i = 162°, q = 0.22, v∞ = 68 km/s,
  8 d arc, mag 24). The new link fails the extension test (nearest 200″) and **stays unconfirmed, most likely a chance alignment**.
- Harness caveats: synthetic tracklets are re-summarised with `tracklets.summarise` (v1 raw endpoints and rms = 0
  broke the Track C pool). The A/B injections still use raw endpoints, so their efficiencies are slightly
  conservative. Codes 705/309 are excluded; fill factor 0.8.

## Phase 2b results (`results/summary.json`, `results/candidates_review_2026-12-23.json`)
| run | windows | tracklets (used) | accepted real / control | unusual fits real / control | passed vets | after follow-up |
|---|---|---|---|---|---|---|
| mb_v1 (main belt) | 268 | 2,014,277 | 5,461 / 1 | 56 / 0 | 2 | 0 (both mis-links) |
| trkA_v1 (unbound) | 268 | 2,014,277 (174,765 after the MB-rate cut) | 233 / 0 | 19 / 0 | 0 | 0 |
| trkB_v1 (retrograde) | 268 | 2,014,277 | 2,512 / 0 | 13 / 0 | 1 (Himalia, before the planet flag) | 0 |

Fit CPU: 3.4 + 7.0 + 3.4 h. **No interstellar or retrograde candidate survives.** This is not yet a calibrated
limit: completeness needs the injection harness.

## Data and ledger
- Pinned snapshot `itf_2026-12-19` (raw 129 MB; parquet 178 MB; tracklet table 245 MB).
- `results/sigma_obs_2026-12-19.json`: per-observatory astrometric σ (177 sites).
- `results/tune/*.json`: tuning runs on the 2019-10/11 lunation. The chosen setting is V1s (ε = 2e-3 au,
  dt_v = 2 d, ṙ step 0.001, per-survey χ² acceptance): 163 accepted real links, 0 control.
- `runs/_mb_v1_unshuffled_init/`: an unused ledger from before the shuffle change (tiny; kept, not deleted).
- `logs/failed_launch/`: 6 tiny logs from a mis-quoted launch (kept, not deleted).
- Disk: **15 GB free** (falling because of other projects); this project uses ~1.0 GB.

## Track C results (2026-12-23; `results/trackC_objects_2026-12-23.json`)
- `src/distant.py`: Bernstein–Khushalani pair-and-extend linker over a 14,234-tracklet pool (kinematically consistent
  with 30–1000 au), ±60 d windows every 30 d (371 windows), with a night-rotated control and a bound refit.
- Injection self-test (`src/distant_selftest.py`, densest HSC window): 22/24 synthetic objects at 35–800 au
  recovered, distances good to ~1–3%, no mixed links.
- Full run: 97 real / **0 control** links → **36 unique objects, all at r = 30–70 au** (Kuiper-belt distances;
  35 of 36 are Subaru HSC T09 at mag 23–26, in HSC-SSP fields). SkyBoT knows none of them (nearest catalogued
  objects are unrelated main-belt asteroids ≥ 25″ away). The farthest is at r = 70.1 ± 0.2 au (3 nights, 36 d arc).
- **Nothing at 100–1000 au.** Not yet a limit: the HSC footprint is small, and Track C completeness over the
  real cadence has not been measured.

## Cross-season linking (2026-12-23; `src/xseason.py`, `results/xseason_2026-12-23.json`)
- For each of the 36 Track C objects: an orbit family over the unconstrained radial velocity, predicted into
  every other season against 48,289 slow ITF tracklets (< 8″/h), combined refits, plus the same search with a
  night-rotated control (including control refits).
- **2 objects are confirmed over two seasons** (an extension on ≥ 2 new nights; the control gives 0):
  - **Object 7:** Rubin X05 2025-04/05 (3 nights) + Subaru HSC 2026-02/04 (3 nights); arc 357 d;
    a = 44.6 au, e = 0.10, i = 6.4°: a classical-belt orbit.
  - **Object 35:** HSC 2014-09/11 (3 nights) + HSC 2015-10/11 (2 nights); arc 410 d; a = 36.5 au, e = 0.19,
    i = 19.4°, q = 29.4 au.
- 8 "tentative" single-tracklet extensions are **not** significant: the control gives 2 (object 16: 9 real vs
  7 control).
- None of these is known to SkyBoT. **Checked further on 2026-12-24** (`results/known_object_verdicts_2026-12-24.json`):
  JPL sb_ident fields at every epoch, plus MPC observations of the suspects designated on the same nights
  (2026 DB93, 2025 HK110, 2014 TU85). These are neighbouring TNOs from the same HSC/Rubin campaigns, 214–1,100″
  away on the same nights. Neither object matches any catalogued object, **but both are already on Skydex** (object 35 = J. Luo's
  H476281; object 7 = 'tnoa016+3199020', probable GCT0465), as are 6 more of the 36 (`results/novelty/skydex_xmatch_2026-12-24.json`).
  Our results are independent blind recoveries, which makes them useful benchmarks.

## Next steps
1. Real survey footprints (MPC pointing database, or ZTF/PS1/CSS field logs) to narrow the distant-body
   completeness range (4–50 %), which is set by the coverage model rather than by the pipeline.
2. Re-run the A/B injections with re-summarised tracklets (`inject.py resum iso_v1|retro_v1`); about 3 h.
3. Known-object match of all accepted MB/A/B links (purity, census of the ITF residue).
4. Implement the 3-tracklet "unconfirmed until extended" rule in `vetrun.py`.

## Data-quality warnings from Skydex (others' findings; not yet handled here)
- MPC 705 (SDSS Stripe 82): ~71% of tracklets in itf.txt.gz are RA-reflected across 0h (skydex.org/mpc-itf-stripe82-ra-reflection).
- MPC 309 (KiDS/VST): 110,196 records with shifted RA hours, 16,840 silently -165° (skydex.org/mpc-itf-kids-309-ra-hour-overflow).
- T08 and G96 ITF bugs (skydex.org/mpc309-itf-bug-and-rescued-tnos).
- Jupiter satellites in the ITF (skydex.org/jupiter-itf-2011-2026), consistent with our Himalia false positive.

## Open questions for the user
1. A **daily ITF snapshot-diff job** for the "linked-out" validation set: OK to download 129 MB per day and keep
   only an ID diff (streamed, so the full file is never written)?
2. Do you have an MPC account or token, or LSST data rights? Neither is required.
3. **CLAUDE.md still says "Phase 1 / waiting"**: an edit to it was blocked by the permission classifier on
   2026-12-19; it needs updating to Phase 2a (with the user's OK).
3. Reporting the 36 apparently unidentified TNO-distance links (2 now with two-season orbits) to the MPC would need an MPC submission route
   (account/observatory-code rules) and the user's decision; the observations are HSC's, already in the ITF.
