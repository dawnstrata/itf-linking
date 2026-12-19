# Literature check (Phase 1, 2026-12-19)

Tags: **[C]** confirmed this session from the paper's abstract page or another primary page (arXiv, ADS, the
journal, an official Rubin or MPC page); **[C-sum]** confirmed only from a fetched page that was truncated or
summarised, so re-read it before citing a number; **[R]** recalled from memory and not checked this session. Every
number we cite in a write-up must be upgraded to [C] first. Paraphrases only: no text is copied from the papers.

## 1. Linking the ITF and similar unlinked-tracklet sets

| Work | What it did | Tag |
|---|---|---|
| Holman, Payne, Blankley, Janssen & Kuindersma 2018, AJ 156, 135 (arXiv:1805.02638), *HelioLinC* | **[C] Full AJ text read 2026-12-19 (PDF from the user).** Each tracklet becomes an "arrow" (α, α̇, β, β̇) in a heliocentric tangent frame per HEALPix region (nside 8, plus its 8 neighbours) and lunation (±15 d about new moon). Distance and radial rate are assumed via the Bernstein–Khushalani γ = 1/z and γ̇. Gravity is kept only to the radial −½σt² term. KD-tree clustering uses the metric d² = Δα² + Δβ² + dt²(Δα̇² + Δβ̇²). | [C] |
| same: hyperparameters | Labelled-data training on the MPC Unnumbered Observations file (~1.4×10⁵ objects, 1.7×10⁶ tracklets) gave d = 2×10⁻³ rad and dt = 5 d, with dt matched to the observational time span. **For the ITF, the "S-curve" of cluster count against d turned over earlier, so they used d ≈ 6×10⁻⁴ rad**, with γ = 0.4 and five γ̇ values in ±4×10⁻⁴. Finer γ/γ̇ grids helped completeness only modestly. | [C] |
| same: rate-box pre-filter | Main-belt asteroids occupy a compact box in heliocentric rates (at γ = 0.4: −3.5×10⁻³ < α̇ < 5.5×10⁻³, \|β̇\| < 2×10⁻³ rad/d). Excluding that box before other-population searches cuts the error rate and the compute. **We adopt this as our Track A/B/C state filter.** | [C] |
| same: validation | Steps: drop proper subsets, single-night clusters and duplicate-time tracklets (same exposure); a cheap 6-parameter refit (BFGS, with γ and γ̇ free); Gauss's method as a fallback; full orbit fits are left to the MPC. Inter-lunation linking is via slowly varying elements, which they call "essentially solved". | [C] |
| same: ITF results | **This resolves the count discrepancy.** At the time the ITF held ~14 M observations in ~4 M tracklets. About **41,000 clusters of 3 or more arrows** survived validation, plus **227,477 two-arrow clusters**. The abstract's ">200,000 new minor planets" counts both. All were submitted to the MPC, which validates them and then removes them from the ITF; initial samples were >99% pure. Same-night, same-exposure groups from one observatory caused cluster spikes, which they call artefacts. The whole computation ran on single-processor machines in under a day. **Not done:** false-detection modelling, quadrature bias, non-main-belt searches of the ITF (only labelled-data tests for NEO, Trojan, Centaur and TNO γ ranges), and hyperbolic searches (γ̇ up to ±4×10⁻³ in training "would allow" ISOs, but the ITF run used ±4×10⁻⁴). | [C] |
| Heinze, Eggl, Jurić, Moeyens, Jones, Sullivan & Bellm 2022, BAAS 54(8), 2022n8i504p04 (CC-BY 4.0) | **[C] Read 2026-12-19 (PDF from the user).** A C++ HelioLinC3D. Each *pair* of detections (5–90 min apart) under an r(t) hypothesis gives a full state, propagated to a reference time; linkages are found by clustering in **position and velocity**. The background density sets the cluster radius, and the cluster radius sets the hypothesis spacing. On two weeks of whole-sky simulated LSST data (≥3 nights in 14 d): pure linkages for 98.8% of main-belt (197,620 of 200,063) and 97% of NEOs (437 of 449). | [C] |
| Heinze et al., HelioLinC3D in the Rubin pipeline (DPS 2023 abstract) | The Rubin linker: tracklets on at least 3 nights within 14 days. Tested on ATLAS, Pan-STARRS and **ITF** data. Public code. | [C] (DP0.3/DP1 docs, ADS abstract) |
| Moeyens, Jurić & Ford 2021, AJ 162, 143 (arXiv:2105.01056), *THOR* | Test orbits, transformation into a co-moving frame and a Hough transform, with no tracklets needed. On two weeks of ZTF: 97% recovery of known objects, 10 likely new objects, and a precovery of an e ≈ 1 comet. | [C] |
| FindPOTATOs 2025 (arXiv:2501.12922) | Another public linker. Reviews HelioLinC3D and THOR. | [C] (abstract only) |
| Cerati 2026, *OrbitSift* (arXiv:2612.01499, 1 Dec 2026) | Links outer-Solar-System orbits from NOIRLab Source Catalog DR2 single-night detections (mostly DECam), **not** the ITF; the ITF appears only as a cross-check. Uses rotated or shifted-sky controls, injection (retrograde recall lower than prograde) and blind recall of known TNOs. Presets reach 80–1500 au. No new distant TNO claimed. **Closest recent work in method. Overlap: W84 (DECam) is the ITF's #2 contributor.** | [C] abstract; details [C-sum] |
| A personal GitHub project (mepotts/astronomy) | Claims a 93% re-derivation rate of hidden ITF linkages. Self-reported. | [C] it exists; claim unverified |

**Gap (as far as this check found):** no published ITF search aimed at hyperbolic or interstellar orbits,
retrograde or captured orbits, or bodies at r > 100 au, and none with an injection-calibrated completeness on
the real ITF. HelioLinC's ITF run used a single main-belt distance and a narrow radial-rate range, and was followed by MPC validation and removal: **today's ITF is the residue after HelioLinC's ~270 k clusters were removed** (14 M observations then, 8.9 M now, despite eight more years of input). **To do:** re-check ADS full-text for "Isolated
Tracklet File" from 2019 to 2026 before Phase 2 ends.

## 2. Interstellar objects (ISOs): archival searches and rates

| Work | Point | Tag |
|---|---|---|
| Engelhardt et al. 2017, AJ 153, 133 (arXiv:1702.02237) | A pre-'Oumuamua upper limit from CSS, MLS and Pan-STARRS1, using a synthetic ISO population and survey simulations. Best 90% limit 1.4×10⁻⁴ au⁻³ (active, comet-like). The inactive limit is quoted as both 2.4×10⁻² and 1.4×10⁻² au⁻³ in secondary sources, and its size convention also needs checking. **This is the template for our publishable null.** | [C] abstract; inactive number unresolved |
| 3I/ATLAS (C/2025 N1) 2025 papers (e.g. arXiv:2507.05881, 2507.08111, 2507.13409 Rubin observations) | Density from rate arguments: ~10⁻⁴ au⁻³ for 3I-sized objects (Γ ≈ 0.1–0.2 yr⁻¹). These are not survey-efficiency analyses. | [C] abstracts |
| 1I/'Oumuamua (2017) and 2I/Borisov (2019); Do, Tucker & Tonry 2018 density ~0.2 au⁻³ for 'Oumuamua-sized bodies | Context for rates. | [R] |
| Survey-archive ISO searches using linking (for example ZTF or ATLAS archives) | None found in this check. | gap; re-check |

## 3. Planet Nine and Planet Y

| Work | Point | Tag |
|---|---|---|
| Brown, Holman & Batygin 2024, AJ 167, 146 (arXiv:2401.17977), PS1 search | Single-night PS1 transients linked under a P9 hypothesis. Excludes the Brown & Batygin (2021) P9 to a 50% depth of V = 21.5, using >50,000 injected P9s (99.9% recovered). Press reports ~78% of the parameter space excluded when combined with ZTF and DES; ZTF plus DES had excluded 61.2%. **Directly relevant: their input is essentially PS1 detections that are not on known orbits, which overlaps the ITF's F51/F52 content.** | [C] abstract; 78% is from press |
| A targeted, parallax-based search for Planet Nine (arXiv:2504.05473, 2025) | Follow-up; the chance of missing P9 in its fields is ~8–50% by subfield. Authors to be confirmed. | [C] title and quoted number |
| Siraj, Chyba & Tremaine 2025 (arXiv:2508.14156), *Planet Y* | The mean plane of the distant Kuiper belt is warped for 80 < a < 200 au, with ~4% false-alarm probability. A planet of roughly Mercury-to-Earth mass at ~100–200 au is suggested; LSST should test this. | [C] abstract |
| Batygin & Brown 2016; Brown & Batygin 2021 (a ≈ 380 au, ~6 M⊕, V ≈ 19–24) | P9 prior. | [R] |
| Bernstein & Khushalani 2000 | Orbit fitting for short arcs of distant objects, with the (α, β, γ, γ̇) parametrisation. Needed here because short-arc fits of distant bodies are degenerate (see `LOG.md`, self-test). | [R] |

## 4. Rubin / LSST status and data access

- Full DP2 (visit, difference and template images added to the July EDP2 catalogs) was announced for
  15 Dec 2026 (dp2.lsst.io; a Rubin forum post). **[C]** It is announced; whether it went live is unconfirmed.
- Early DP2 was released 27 Jul 2026. **[C]**
- LSST survey start: late June 2026 per secondary sources. **[C-sum]** Treat as approximate.
- DR1 date: not confirmed. Rubin data rights apply: proprietary data need US/Chile or in-kind affiliation. **[R]**
  Not needed here: we use only what reaches the MPC.
- **Measured here:** today's ITF already holds **70,835 detections from X05** (Rubin's Simonyi Survey Telescope)
  (`results/itf_stats_itf_2026-12-19.json`). Rubin's unlinked tracklets are flowing into the public ITF, so the
  ITF will grow quickly; plan to re-run on later snapshots.

## 5. Methods notes we rely on (all [R] unless noted)

- Short arcs (< 1 lunation) cannot separate distance from eccentricity for r ≳ 30 au. A free 6-parameter fit can
  return e ≫ 1 for a bound distant body (reproduced in our self-test: a 300 au circular orbit fitted with e = 43 on a
  17-day arc). **[C], our own test.** So "hyperbolic" claims need multi-month arcs or explicit tests against a
  bound prior: Δχ² between the best bound fit and the best unbound fit.
- Planetary perturbations matter over multi-year arcs for r < 50 au. Two-body is adequate for linking; the final
  fits need an N-body propagator (e.g. ASSIST/REBOUND or find_orb). Add this in Phase 3.
