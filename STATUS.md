# STATUS: overwritten at each milestone

**Updated:** 2026-12-19 16:40 GMT
**Phase:** 2a (development plus first windows). The user said "resume" on 2026-12-19 and supplied the Holman 2018
and Heinze 2022 PDFs. Phase 2b (all windows, multi-week) is **not** started.

## Running jobs
- Track B (`trkB_v1`) worker PID 66157 (parent 66143): window 57574.4998 (9,717 tracklets), running for over an hour
  (the 1 h fit budget applies to real and control separately). Stop it with `.venv/bin/python src/run.py stop trkB_v1`;
  the window is then re-queued.
- MB and Track A are idle (10 and 17 windows done).

## First-window results (2026-12-19; `src/summary.py`, `results/summary.json`)
| run | windows | tracklets (used) | accepted real / control | unusual fits real / control | vetted candidates |
|---|---|---|---|---|---|
| mb_v1 | 10 | 66,001 | 160 / 0 | 3 / 0 | 0 |
| trkA_v1 (unbound) | 17 | 125,487 (12,491 after the MB-rate cut) | 12 / 0 | 3 / 0 | 0 |
| trkB_v1 (retrograde) | 10 | 60,600 | 24 / 0 | 1 / 0 | 0 |

Every unusual (e > 1 or i > 90°) fit is consistent with a bound or prograde orbit (Δχ² ≤ 2.7): **no candidates**. Most
Track A/B links are ordinary main-belt orbits that pass the loose filters at a wrong (r, ṙ); these are expected.

## Data and ledger
- Pinned snapshot `itf_2026-12-19` (raw 129 MB; parquet 178 MB; tracklet table 245 MB).
- `results/sigma_obs_2026-12-19.json`: per-observatory astrometric σ (177 sites).
- `results/tune/*.json`: tuning runs on the 2019-10/11 lunation. The chosen setting is V1s (ε = 2e-3 au,
  dt_v = 2 d, ṙ step 0.001, per-survey χ² acceptance): 163 accepted real links, 0 control.
- `runs/_mb_v1_unshuffled_init/`: an unused ledger from before the shuffle change (tiny; kept, not deleted).
- `logs/failed_launch/`: 6 tiny logs from a mis-quoted launch (kept, not deleted).
- Disk: **15 GB free** (falling because of other projects); this project uses ~1.0 GB.

## Next steps
1. Cost: Track A takes up to ~1000 s per dense window and Track B up to >1 h. Before Phase 2b, cap candidate
   counts per hypothesis or add an MB-rate cut to Track B; the estimate for all 268 windows × 3 tracks is ~1–3 CPU-days.
2. Known-object check of the Track A/B links (SkyBoT/MPCORB), so that "ordinary MB at the wrong hypothesis" is
   confirmed, not assumed.
3. MPCORB known-object matcher (streamed; never stored whole).
4. Injection harness (synthetic ISOs, retrograde objects and TNOs into the real windows).
5. Track C (distant, season windows) design and implementation.
6. Public repo `dawnstrata/itf-linking`, after the first-window results.

## Open questions for the user
1. A **daily ITF snapshot-diff job** for the "linked-out" validation set: OK to download 129 MB per day and keep
   only an ID diff (streamed, so the full file is never written)?
2. Do you have an MPC account or token, or LSST data rights? Neither is required.
3. **CLAUDE.md still says "Phase 1 / waiting"**: an edit to it was blocked by the permission classifier on
   2026-12-19; it needs updating to Phase 2a (with the user's OK).
