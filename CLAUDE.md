# ITF linking: CLAUDE.md (auto-loaded; keep under ~60 lines)

**After any pause, sleep or compaction: re-read this file and `STATUS.md` before doing anything else.**

## Goal
Run a resumable, multi-week linking search of the MPC **Isolated Tracklet File** (ITF), the survey tracklets
never linked to a known orbit. Link them into orbits and look for:
- (a) hyperbolic or interstellar objects;
- (b) retrograde or captured-looking orbits;
- (c) slow, very distant bodies at ~100–1000 au, including anything consistent with Planet Nine or Planet Y.

Planet Nine enters only as a link hypothesis: a direct TESS search is not viable (see `tess_tno_search`).
Everything is a *candidate* until it is independently recovered. A well-calibrated null, such as an ISO rate
limit, is a valid result.

## Current phase
**Done by 2026-12-24 (all null, see STATUS.md):** Phase 2b (268 windows × MB/A/B tracks), Track C distant
search (`src/distant.py`), cross-season linking (`src/xseason.py`), and injection-recovery completeness
(`src/inject.py make|resum`, run the normal pipeline with `ITF_INJECT=data/inject/<name>` and `no_control`,
then `src/inject_eval.py`). Public repo: github.com/dawnstrata/itf-linking. Next steps are in STATUS.md.
Runs: `src/run.py init|work|status|stop <run>` (ledger in `runs/<run>/`), then `src/vetrun.py <run>` and
`src/summary.py <runs>`. Stop with `run.py stop <run>`, never by killing only the parent process.
**Before calling anything new: check MPC/JPL/SkyBoT and Skydex (macrogrants/skydex); posting there needs the
user's OK.** 3-tracklet unusual links stay "unconfirmed" until extended (`src/extend.py`).
Keep ≤ ~7 Python processes at once (swap eats disk).

## Hard constraints
- Disk: ~15–21 GB free on 2026-12-24 (shared with other projects). Stream and bin data and keep derived products small. **Ask before any download
  over ~2 GB. Never delete anything without asking the user first and giving sizes.**
- Credit: Craig Walton, ORCID 0000-0003-2659-644X. Git author: dawnstrata, using the GitHub no-reply email
  (44843735+dawnstrata@users.noreply.github.com).
- Never put the user's personal email in the repo, commits, queries, User-Agent headers or metadata.
- Never publish third-party copyrighted text or figures; paraphrase.
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Use the project-local `.venv` (Python 3.11): `.venv/bin/python`.
- Be sober in claims. External services (MPC, CDS, IMCCE, JPL) are flaky: retry with backoff.
- Do not touch `~/Desktop/Science/ancient_families/` (sibling project; no shared code).
- Publishing progress and nulls to github.com/dawnstrata/itf-linking is approved and live (same habits as the sibling
  repos), once there is a plan and first results.

## Running rules
- Every long job: resumable from a ledger, launched as `caffeinate -i ... > logs/<job>_<date>.log 2>&1`, safe to
  kill at any time (atomic writes via `.tmp` then `os.replace`).
- After each milestone: overwrite `STATUS.md` (running jobs and PIDs, logs, ledger position, next step, open
  questions) and append a dated entry to `LOG.md`.

## Files
- `PLAN.md`: the full plan (ITF contents, method, compute, controls, completeness, vetting, success criteria).
- `STATUS.md`: live state. `LOG.md`: append-only decisions and results.
- `docs/LITERATURE.md`: the literature check, with [C] confirmed and [R] recalled tags.
- `src/ingest.py` (ITF to parquet) → `src/tracklets.py` (per-tracklet summaries, chunked) → `src/heliolinc.py`
  (linking) → `src/orbitfit.py` (topocentric two-body fit).
- `src/geometry.py`: observer positions and the universal-variable propagator.
- Tests: `src/selftest.py` (synthetic), `src/feasibility.py` (A: distant pool; B: one-lunation real vs control).
- Data: `data/raw/itf_<date>.txt.gz` (129 MB), `data/derived/itf_<date>.parquet`, `data/derived/trk_<date>/`.
- `results/`: small JSON outputs. `logs/`: job logs.
- Style reference: `~/Desktop/Science/tess_tno_search/src/scan.py` (ledger, controls, Lambert linking, honest
  nulls).
