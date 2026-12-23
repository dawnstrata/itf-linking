# STATUS: overwritten at each milestone

**Updated:** 2026-12-23 16:30 GMT
**Phase:** 2a (development plus first windows). The user said "resume" on 2026-12-19 and supplied the Holman 2018
and Heinze 2022 PDFs. Phase 2b approved and launched on 2026-12-23.

## Running jobs
None. **Phase 2b (MB / A / B over all 268 windows) finished on 2026-12-23 at 15:45.**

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

## Next steps
1. **Injection harness:** synthetic ISOs, retrograde objects and TNOs injected into real windows and run through
   the same pipeline, so the Phase 2b null becomes completeness and rate limits.
2. Known-object match of all accepted links (MPCORB / SkyBoT, streamed): purity, and what the ITF residue contains.
3. **Track C** (100–1000 au, season windows): design and build.
4. Implement the 3-tracklet "unconfirmed until extended" rule in `vetrun.py` (run `extend.py` automatically).

## Open questions for the user
1. A **daily ITF snapshot-diff job** for the "linked-out" validation set: OK to download 129 MB per day and keep
   only an ID diff (streamed, so the full file is never written)?
2. Do you have an MPC account or token, or LSST data rights? Neither is required.
3. **CLAUDE.md still says "Phase 1 / waiting"**: an edit to it was blocked by the permission classifier on
   2026-12-19; it needs updating to Phase 2a (with the user's OK).
