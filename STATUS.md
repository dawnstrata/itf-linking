# STATUS: overwritten at each milestone

**Updated:** 2026-12-19 08:45 GMT
**Phase:** 1 complete. **Paused by the user (2026-12-19).** Wait for an explicit go-ahead before Phase 2a.

## Running jobs
None. All jobs have finished; there are no PIDs to track.

## Data and ledger
- Pinned snapshot: `data/raw/itf_2026-12-19.txt.gz` (129 MB), giving `data/derived/itf_2026-12-19.parquet`
  (178 MB) and `data/derived/trk_2026-12-19/` (11 chunks, 245 MB).
- There is no linking ledger yet; it is built in Phase 2a.
- Results: `results/itf_stats_itf_2026-12-19.json`, `results/feasibility_2026-12-19.json` and
  `results/feasB_links_2026-12-19.json`.
- Distant pool indices: `data/derived/distant_pool_2026-12-19.npy`.
- Logs: `logs/ingest_2026-12-19.log`, `logs/tracklets_2026-12-19.log`, `logs/feasibility_2026-12-19.log` (A) and
  `logs/feasibilityB_2026-12-19.log` (B).
- Disk: ~20 GB free; the project uses ~0.6 GB.

## Next step, after the user OKs the plan (Phase 2a)
1. Speed up the fit: analytic Jacobian, Gauss/Lambert pre-screen, cache.
2. Ledgered parallel runner (`src/run.py`, windows pending → running(pid) → done).
3. State-space filters for Track A (unbound) and Track B (retrograde or geocentric-bound).
4. MPCORB known-object matcher (streamed).
5. Daily ITF snapshot-diff job (the validation set of tracklets the MPC links out).
6. Injection harness.
7. First 10 windows, real plus control.
8. Create the public repo `dawnstrata/itf-linking`.

## Open questions for the user
1. Approve the plan, or change it: the three tracks, their priority, and their grids.
2. Is it OK to start a **daily ITF snapshot job** now? It downloads 129 MB per day and keeps only a small
   ID-diff, deleting each raw snapshot after diffing. **Your OK is needed for that auto-delete**, or we keep
   only the IDs and never write the full file.
3. Do you have an MPC account or token for bulk identification queries and later submissions? Do you have LSST
   data rights? Neither is required.
4. Can you get the AJ version of Holman et al. 2018 (AJ 156, 135)? It resolves the ~41 k vs >200 k count.
