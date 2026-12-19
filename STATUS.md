# STATUS: overwritten at each milestone

**Updated:** 2026-12-19 15:30 GMT
**Phase:** 2a (development plus first windows). The user said "resume" on 2026-12-19 and supplied the Holman 2018
and Heinze 2022 PDFs. Phase 2b (all windows, multi-week) is **not** started.

## Running jobs
- `run.py work mb_v1 --workers 5 --windows 10`: the main-belt calibration track, first 10 windows (shuffled
  order), real plus night-rotated control.
  - Parent and worker PIDs: see `pgrep -f "run.py work mb_v1"` (first seen as 65792 and others).
  - Log: `logs/run_mb_v1_2026-12-19.log`. Ledger: `runs/mb_v1/ledger.json` (268 windows; status with
    `.venv/bin/python src/run.py status mb_v1`).
  - Safe to kill: a killed window's `running` entry is reclaimed on the next `work` call.

## Data and ledger
- Pinned snapshot `itf_2026-12-19` (raw 129 MB; parquet 178 MB; tracklet table 245 MB).
- `results/sigma_obs_2026-12-19.json`: per-observatory astrometric σ (177 sites).
- `results/tune/*.json`: tuning runs on the 2019-10/11 lunation. The chosen setting is V1s (ε = 2e-3 au,
  dt_v = 2 d, ṙ step 0.001, per-survey χ² acceptance): 163 accepted real links, 0 control.
- `runs/_mb_v1_unshuffled_init/`: an unused ledger from before the shuffle change (tiny; kept, not deleted).
- `logs/failed_launch/`: 6 tiny logs from a mis-quoted launch (kept, not deleted).
- Disk: **15 GB free** (falling because of other projects); this project uses ~1.0 GB.

## Next steps
1. Check the 10 MB windows: real/control ratio, cost per window, fraction of unusual fits.
2. Track A (unbound) and Track B (retrograde) on the same 10 windows, plus `vet.significance` on any
   unusual link.
3. MPCORB known-object matcher (streamed; never stored whole).
4. Injection harness (synthetic ISOs, retrograde objects and TNOs into the real windows).
5. Track C (distant, season windows) design and implementation.
6. Public repo `dawnstrata/itf-linking`, after the first-window results.

## Open questions for the user
1. A **daily ITF snapshot-diff job** for the "linked-out" validation set: OK to download 129 MB per day and keep
   only an ID diff (streamed, so the full file is never written)?
2. Do you have an MPC account or token, or LSST data rights? Neither is required.
