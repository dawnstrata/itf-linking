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
