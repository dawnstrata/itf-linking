# STATUS: overwritten at each milestone

**Updated:** 2026-12-23 12:00 GMT
**Phase:** 2a (development plus first windows). The user said "resume" on 2026-12-19 and supplied the Holman 2018
and Heinze 2022 PDFs. Phase 2b approved and launched on 2026-12-23.

## Running jobs (Phase 2b, launched 2026-12-23 11:53)
| run | workers | parent PID | log |
|---|---|---|---|
| mb_v1 | 1 | 12885 | `logs/run_mb_v1_2026-12-23.log` |
| trkA_v1 | 2 | 12887 | `logs/run_trkA_v1_2026-12-23.log` |
| trkB_v1 | 3 | 12889 | `logs/run_trkB_v1_2026-12-23.log` |

- Progress: `.venv/bin/python src/run.py status <run>`. Stop: `.venv/bin/python src/run.py stop <run>` (resumable).
- Fit budget: 3600 s per sample for MB, 1200 s per sample for A and B. When a window hits it, the output records
  `truncated` and an upper bound on the unfitted candidates, so completeness can be accounted for.
- Disk guard: workers stop when free space falls below 5 GB. Output is ~20 KB per window.
- Expected: roughly 1–2 days wall time. Afterwards: `src/vetrun.py` on each run, then `src/summary.py mb_v1 trkA_v1 trkB_v1`.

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
1. Let the Phase 2b runs finish; then vet, summarise, commit and push.
2. Known-object check of the Track A/B links (SkyBoT/MPCORB, streamed).
3. Injection harness (synthetic ISOs, retrograde objects and TNOs in real windows), for completeness and rate limits.
4. Track C (distant, season windows): design and build.

## Open questions for the user
1. A **daily ITF snapshot-diff job** for the "linked-out" validation set: OK to download 129 MB per day and keep
   only an ID diff (streamed, so the full file is never written)?
2. Do you have an MPC account or token, or LSST data rights? Neither is required.
3. **CLAUDE.md still says "Phase 1 / waiting"**: an edit to it was blocked by the permission classifier on
   2026-12-19; it needs updating to Phase 2a (with the user's OK).
