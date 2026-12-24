# ITF linking: interstellar, retrograde and very distant objects in the MPC Isolated Tracklet File

An open, resumable search of the IAU Minor Planet Center's **Isolated Tracklet File (ITF)**: survey tracklets
that were never linked to a known orbit. The tracklets are linked into orbits to look for:

- **(a)** hyperbolic or interstellar objects;
- **(b)** retrograde or captured-looking orbits;
- **(c)** slow, very distant bodies at ~100–1000 au, including anything consistent with a Planet Nine- or
  Planet Y-like body. That enters only as a linking hypothesis.

Every link, real and control, is recorded. Everything is a *candidate* until it is independently recovered, and
a calibrated null result (for example an upper limit on the interstellar-object density) is a valid outcome.

**Status (2026-12-23): Phase 2b done for the main-belt, unbound and retrograde tracks (268 lunation windows,
2.01 M tracklets). No interstellar or retrograde candidate survives follow-up** (see
`results/candidates_review_2026-12-23.json`; the false positives were Jupiter's moon Himalia and two mis-links).
**Track C (30–1000 au):** 36 linked objects, all at 30–70 au (faint Subaru HSC TNO-distance objects not
known to SkyBoT), 0 control links, nothing at 100–1000 au (`results/trackC_objects_2026-12-23.json`).
Completeness (injection) is next. See `STATUS.md` (live state),
`LOG.md` (dated decisions and results) and `PLAN.md` (the full plan).

## Completeness (injection-recovery, 2026-12-24)
Synthetic objects were injected only where real surveys reported ITF tracklets, then passed through the unchanged
pipeline (`src/inject.py`, `src/inject_eval.py`; compact results in `results/inject/`).
- Recovery given ≥ 3 observed nights: retrograde 72–86 %, interstellar 43–56 % (H 14–18); about 96 % then pass vetting.
- ISO 95 % upper limits (0 candidates, inactive nuclei): N(H<16) < 7e-4, N(H<18) < 3e-3 au⁻³. This is 3–6× above
  an 'Oumuamua-scaled expectation, so the null is consistent but not yet constraining.
- Distant bodies with V < 22 within 30° of the ecliptic: linked with 42–56 % probability at 100–1000 au if the wide
  surveys covered their whole nightly footprint, but only ~4 % if coverage is restricted to near real ITF
  tracklets. The truth lies between, and the null is not a Planet Nine constraint.
- Injection also exposed a vetting bug (retrograde links could never be tested against a prograde orbit); it is
  fixed, and the real links have been re-vetted.

## Method in brief

- **Data:** the ITF snapshot of 2026-12-19: 8.89 M detections and 2.52 M tracklets, 1998–2026, from 887
  observatory codes. The file itself is not redistributed; `src/ingest.py` rebuilds everything from it.
- **Linking:** HelioLinC (Holman et al. 2018, AJ 156, 135), as in HelioLinC3D (Heinze et al. 2022). Under a
  hypothesis for heliocentric distance r and its rate ṙ, each tracklet becomes a heliocentric state. The state
  is propagated two-body to the window's reference epoch with universal variables, so hyperbolic orbits are
  handled. Tracklets are clustered in position plus velocity.
- **Windows:** lunations (±15 d around new moon).
- **Tracks:**
  - **MB** (main-belt calibration): no filter.
  - **A** (unbound): only states faster than 0.85 × escape speed, with main-belt-rate tracklets removed first.
  - **B** (retrograde): only states with i > 80°.
  - **C** (distant, 30–1000 au): Bernstein–Khushalani pair-and-extend linking in ±60-day windows, with a
    bound-orbit refit (`src/distant.py`).
- **Acceptance:** a topocentric, light-time-corrected two-body least-squares fit that passes a χ² test against a
  per-observatory astrometric noise model.
- **Controls:** every window is re-run with each night's tracklets rotated by a random ±1–3° about the ecliptic
  pole. Accepted control links measure the chance-link rate.
- **Unusual-orbit vetting (`src/vet.py`):** an e > 1 or i > 90° short-arc fit counts only if the best bound
  (or prograde) orbit is worse by Δχ² ≥ 9. Short arcs routinely give spurious e > 1. Implausible speeds
  (v∞ > 100 km/s) are rejected.

## Reproduce

```bash
python3.11 -m venv .venv && .venv/bin/pip install -r requirements.txt
curl -o data/raw/itf_2026-12-19.txt.gz https://minorplanetcenter.net/iau/ITF/itf.txt.gz   # the live file changes daily
curl -o refs/ObsCodes.html https://www.minorplanetcenter.net/iau/lists/ObsCodes.html
.venv/bin/python src/ingest.py data/raw/itf_2026-12-19.txt.gz
.venv/bin/python src/tracklets.py data/derived/itf_2026-12-19.parquet
.venv/bin/python src/selftest.py
.venv/bin/python src/run.py init mb_v1 MB && .venv/bin/python src/run.py work mb_v1 --workers 6
.venv/bin/python src/vetrun.py mb_v1
```

## Credit

Craig Walton (ORCID [0000-0003-2659-644X](https://orcid.org/0000-0003-2659-644X)). Code: MIT (`LICENSE`).
Results: CC BY 4.0 (`LICENSE-DATA.md`). Please cite via `CITATION.cff`.

This work uses data and services provided by the IAU Minor Planet Center, and IMCCE's SkyBoT. Methods follow
Holman et al. (2018), Heinze et al. (2022) and Bernstein & Khushalani (2000).
