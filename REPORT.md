# Wave 8 Superlative #2 (v4): Outer Solar System Ultra-Distant Survey and Multi-Opposition Archival DECam Links

**Bundle Version:** `bundle_p2_v4` (clean versioned successor; all three sealed predecessors preserved untouched: `bundle_p2` manifest SHA-256 `d89f6fba310c0ec7508f3fde3fac4da7b8cd10d86318210630b7844642cea09b`, `bundle_p2_v2` manifest SHA-256 `5926a961f446c44fec80c4043a1af9c8765232ed977c3bbf1def070d4807ba80`, and `bundle_p2_v3` manifest SHA-256 `a882ad458895d2c75abaa5bc88e7e971984413c47894d7d5f60556df6f4cd29b`).
**Honest Scope & Independent Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):** Global **`A . E2 . [POP]`** on the explicitly scoped archival and survey deliverables below:
- `2015 UH87` 2024 `W84` fourth-opposition archival recovery: **`A . E2 . [OBJ]`**
- `2023 PW4` 2022-07-05 `W84` third-opposition archival precovery: **`A . E2 . [OBJ]`**
- `2016 TP120` proposed fifth-opposition 36.01-day track normal point: **`A . E1 . [OBJ]`** (tentative; competing H1 peak and hold-2020 window sensitivity documented)
- Four selected Subaru 8.2m HSC COSMOS two-night pairs (`HSC-COS14-01, 02, 03, 05`): **`B . E2 . [POP]`** (selected two-night list; individual new-object identities remain `E1` pending a third night)
- Farfarout-regime (`100-160 AU`, `i_orb <= 35.0 deg`) observed **`0/16`** and fixed-efficiency conditional single-magnitude sensitivities: **`B . E2 . [NULL]`** (no general population-coverage guarantee claimed)

At the archival epochs the three DECam targets lie at barycentric distances `80.571`, `59.637`, and `76.282 AU`; this survey establishes no new farthest-object or perihelion record. External verification or MPC acceptance is required for `E3`.

---

## 1. Executive Summary & R3 -> R4 Remediation Summary

This v4 successor addresses every item raised in `ASTRA_AUDIT_FARTHEST_TNO_DECAM_HSC_R3.md` while keeping the core observational reductions reproducible:

1. **Farfarout-Regime Null Scope, Deterministic `1F1` Integration & Zero-Exposure Bootstrap Retention (§8.4, Fig 4):**
   - Removed the circular same-draw `cov >= 95%` frequentist coverage claim across code, JSON, prose, and Fig 4.
   - Scoped the certified `100-160 AU` null (`B . E2 . [NULL]`) strictly to observed `0/16` plus **fixed-efficiency conditional single-magnitude sensitivities** (`i = 25.5`: `< 7.51`, `i = 26.2`: `< 13.58`, `i = 26.8`: `< 687.80 deg^-2`), supplemented by **exact deterministic Laplace-transform `1F1(k, n+1, -s*Sigma) = 0.05` roots** (cross-checked against 160-node Gauss-Jacobi quadrature to `< 1e-7`, explicitly labeled as idealized homogeneous Beta-mixture model endpoints, NOT a general frequentist coverage guarantee).
   - Retained **all `2,000` patch-bootstrap draws including zero-exposure resamples** (`735/2,000` at `i = 26.8` yield `A_eff = 0`, giving unconstrained `p84 = inf`, plotted as an open upward arrow on Fig 4).
2. **Unified HSC ID Crosswalk, Identical Selection Order, Insertion Geometry Audit & Upstream Provenance (§4.3, §7.1, §8.2-§8.3):**
   - Eliminated the R3 pre-dedup `04/05/06` ID collision via an immutable canonical `hsc_id_crosswalk` (`01, 02, 03, 05, 06, REV-NULL-01`; R2 artifact `04` permanently retired) with programmatic coordinate-and-ID assertions.
   - Applied **one shared function `run_unified_selection_pipeline` (`Stage-2 -> Global 3.0" dedup -> Circular classifier`)** across `FWD`, `REV`, and `INJ` with a programmatic close-neighbor tie regression test (`passed = True`), fixed the near-bin classifier to require explicit `near_prograde` roots (no negation of no-root pairs), and archived exact 51x51 per-pixel contributing-visit counts and Stage-1 inverse-variance weights for all 4 retained HSC pairs in `inputs/pillar1_cosmos_stamps.npz`.
   - Logged exact geometric `[10, 4190)` vs rounded `[11, 4189)` insertion differences (`15` trial/patch pairs, `29` patch-visits, zero-insert pairs `[(412, '5,3'), (670, '4,6')]`, `8` trials lacking both-night insertion across the mosaic union, and `9` lacking single-patch both-night insertion because `trial 492` splits N1 on `4,5` and N2 on `5,5`; all retained conservatively in the `720`-trial denominator), plus froze all script SHA-256 hashes, `16` checkpoint digests, PSF fallback disclosures, and `266`-full vs `342`-range `608`-warp inventory status in `inputs/upstream_provenance_v4.json`.
3. **Guaranteed Complete-Frame Blind Shams + End-to-End Orbit Gate, `TP120` 4D Gaussian Likelihood & Difficult-Season Families (§4-§6, Fig 1-3):**
   - Re-extracted **100% full-length interior blind sham suites** across all 3 DECam objects (`UH87`: `15/15` planted & `15/15` empty full 20f; `TP120`: `15/15` & `15/15` full 20f; `PW4`: **`15/15` & `15/15` full 36f `z+r+i`**) and carried surviving controls through the **exact same night-selection (`UH87`) and 5-body N-body orbit gate** (`1/45` image-only empty FP -- `2015 UH87` trial 9 (`S/N = 5.57`, 5 nights), rejected by the 5-body N-body orbit gate at `RMS = 0.679"` > `0.60"` -- yielding **`0/45` end-to-end image+orbit empty FPs** across all `45` empty tracks).
   - Added a genuine **4D linear inverse-variance PSF-matched Gaussian log-likelihood** (`Delta(-2 ln L) = 46.71`) with full 4x4 `(dRA_0, dDec_0, dv_RA, dv_Dec)` covariance and axis-specific `rmsRA/rmsDec` for `2016 TP120`, exact exposure-loss logging for `UH87 hold-2019` (`18/20`), and pre-extraction difficult-season tests (`UH87 hold-2015` bound rival & `PW4 2024`-only circular family).
   - Fixed every residual numerical and prose precision item: exact `PW4` mean-epoch (`-35.09 deg`) vs arithmetic-mean exposure (`-35.22 deg`) solar altitudes, `UH87` `108`-day promoted vs `176`-day search span, direct unrounded formatting (`10.825 AU` and `42.68 AU`), separated WCS/Gaia/PS1 catalog attributions, and candid model-prediction scoping on 2027 `X05` ellipses.

---

## 2. Fresh Live Bounded Gate V0++ Priority & MPC/ITF Audit (`2026-12-19T03:28:10Z`)

- **Live MPC `get-obs` & Live Spherical MPC ITF Scan (`2026-12-19T03:23:43Z`):** All `43` historical MPC rows verified (`UH87=15`, `TP120=13`, `PW4=15`, zero extensions present). Fresh `itf.txt.gz` (`8,931,338` total rows, Last-Modified `Sat, 19 Dec 2026 02:27:16 GMT`, compressed SHA-256 `4452727e1d5e1452...`, exact spherical Haversine distance): **`0/361`** W84 matches within `+/-15 min` & `120"` (nearest `822.55"`) and **`0/21548`** T09/568 matches within `120"` on 2014-03-27/28 (nearest great-circle `225417.7"`).
- **SkyDex FTS5 Refreshed Live (`2026-12-19T03:25:00Z`):** Commit `5f424ba1d765e0d46a4947881a893111ed57a901` (`1620` findings, `2` open PRs). Direct hits across all spaced, packed (`K15U87H`, `K16TC0P`, `K23P04W`), and Subaru HSC terms: **`0`**.
- **Live Zenodo Verification:** `Zenodo 25157200` (`Catalogue of trans-Neptunian objects linked in public archival imaging (supplementary tables) (Giorgi, F., 10.5281/zenodo.25157200)`) verified live: `Table_S1_catalogue.csv` (**`2,230` data rows**, `2017 DN170` positive control **`True`**, `0` target matches) and `Table_S5_linked_detections.csv` (**`30,267` data rows** / `30,268` lines incl. header, `0` target matches). Prior inventory awareness verified live from downloaded archives (NO new astrometric measurements): `Zenodo 25112447` (`1` matched inventory row: `2023 PW4`) and `Zenodo 25108796` (`3` matched distant-catalog rows: `K15U87H`, `K16TC0P`, `K23P04W`).
- **Bounded-Search Scope Statement:** Bounded live priority searches (MPC get-obs, MPC ITF spherical scan, SkyDex FTS5 refreshed at 2026-12-19T03:25:00Z, Recent MPECs, Zenodo API, Crossref, arXiv, SciScape, hence.pub, first-light.news) located no matching public astrometric measurements for our 2022/2023/2024 DECam archival epochs or Subaru HSC COSMOS 2014 pairs as of 2026-12-19T03:28:10Z. Bounded searches cannot exclude unpublished work, aliases, unindexed tables, or subsequent submissions. Prior inventory/catalog awareness without new astrometric measurements (live-inspected Zenodo 25112447 and 25108796) is archived verbatim below.

---

## 3. Pillar 2: Archival DECam Multi-Opposition Links (`W84`, `104/104` Gaia DR3 Tied)

**Separated Catalog Attribution (`W84`):** WCS base = NOIRLab DECam Community Pipeline TAN-TPV WCS; astrometric registration = Per-CCD Gaia DR3 translation (35-231 stars/CCD; axis scatter 9.4-52.3 mas); photometry = Empirical per-frame Pan-STARRS1 (PS1) zero points.

| Object | `r_bary` at Epoch | New DECam Data | Oppositions (Span) | Primary Stack S/N | Common-Epoch `a` (MJD 60000) | Common-Epoch `q` (MJD 60000) | Common-Epoch 5k Shrinkage (`a` 68% / `1/a`) | Honest Scope Grade |
|---|---:|---|---|---|---:|---:|---:|---|
| **2015 UH87** | 80.571 AU | 2024 r (9 nights / 13 prom. of 20f) | 3 -> **4** (9.23 yr) | **11.04** (LO1=9.87, 20/20 pos) | 62.41 +/- 0.01 AU | 34.568 +/- 0.015 AU | **5.54x** (1/a: 5.46x) | A . E2 . [OBJ] |
| **2016 TP120** | 59.637 AU | 2023 rzi (20f / 10n normal pt) | 4 -> **5** (6.28 yr) | **5.82** (LO1=5.11, 19/20 pos) | 166.52 +/- 0.35 AU | 40.133 +/- 0.009 AU | **2.98x** (1/a: 2.97x) | A . E1 . [OBJ] (tentative archival link) |
| **2023 PW4** | 76.282 AU | 2022-07-05 seq. z/r/i (36f) | 2 -> **3** (2.25 yr) | **7.85** (LO1=7.29, 34/36 pos) | 105.10 +/- 2.32 AU | 38.155 +/- 0.242 AU | **14.61x** (1/a: 10.11x) | A . E2 . [OBJ] |

![Pillar 2 DECam Stamps, Matched Controls, and Complete-Frame Randomized Blind Shams](outputs/fig1_pillar2_stamps_and_controls.png)

### 3.1 `2015 UH87` (`A . E2 . [OBJ]`): Nine Single-Night Detections (`108`-Day Promoted Arc; `176`-Day Search Span)

On `2015 UH87` (`20` DECam `r` exposures spanning `176` days across 14 nights; `20/20` Gaia DR3 tied at `18.8 mas` median arithmetic-mean 1D axis scatter / `18.8 mas` quadratic 1D RMS, track sync `0.000231"`), the blind full-stack search (`+/-6.5"`, effective `+/-6.575"`) recovers **`S/N = 11.04`** (`LO1 = 9.87`, `20/20` pos, off-sky blank `-1.30`, shifted nulls `+26" = 2.86` / `-26" = 4.11`). Nine individual UT nights (`13` frames spanning `108` days, all dark: solar altitudes `-57.74` to `-26.04` deg) pass `S/N >= 4.5`:

| UT Night | Frames | Span | CTIO Solar Alt | Night S/N | Offset vs MPC-Only | `rmsRA/rmsDec` | Post-Fit O-C | Status |
|---|---:|---:|---:|---:|---|---:|---|---|
| 2024-06-03 | 1 | 0.00 h | -57.3 deg | 1.07 | (-3.64, -1.06)" | 0.56/0.56" | -- | below 4.5 cut |
| 2024-08-10 | 1 | 0.00 h | -54.8 deg | 4.77 | (-5.46, -0.76)" | 0.16/0.16" | (-0.17, +0.14)" | **PROMOTED (ADES)** |
| 2024-08-28 | 1 | 0.00 h | -57.7 deg | 4.96 | (-5.49, -0.54)" | 0.17/0.17" | (-0.51, +0.23)" | **PROMOTED (ADES)** |
| 2024-08-31 | 1 | 0.00 h | -48.4 deg | 3.12 | (-4.98, -0.81)" | 0.31/0.31" | -- | below 4.5 cut |
| 2024-09-03 | 2 | 1.29 h | -43.6 deg | 4.62 | (-4.45, -0.53)" | 0.18/0.18" | (+0.42, +0.20)" | **PROMOTED (ADES)** |
| 2024-09-06 | 1 | 0.00 h | -32.7 deg | 2.60 | (-4.73, -0.56)" | 0.32/0.32" | -- | below 4.5 cut |
| 2024-09-09 | 2 | 1.30 h | -37.8 deg | 6.55 | (-4.78, -1.04)" | 0.11/0.11" | (-0.01, -0.35)" | **PROMOTED (ADES)** |
| 2024-09-12 | 2 | 1.29 h | -38.8 deg | 2.91 | (-4.73, -0.53)" | 0.25/0.25" | -- | below 4.5 cut |
| 2024-09-21 | 1 | 0.00 h | -49.8 deg | 4.71 | (-4.45, -1.05)" | 0.16/0.16" | (+0.12, -0.41)" | **PROMOTED (ADES)** |
| 2024-09-27 | 1 | 0.00 h | -27.7 deg | 6.50 | (-4.45, -0.76)" | 0.12/0.12" | (+0.05, -0.14)" | **PROMOTED (ADES)** |
| 2024-09-30 | 1 | 0.00 h | -32.6 deg | 4.57 | (-4.44, -0.45)" | 0.17/0.17" | (+0.02, +0.16)" | **PROMOTED (ADES)** |
| 2024-10-03 | 2 | 1.29 h | -35.2 deg | 7.51 | (-4.46, -0.54)" | 0.10/0.10" | (-0.04, +0.07)" | **PROMOTED (ADES)** |
| 2024-10-21 | 2 | 0.24 h | -27.9 deg | 4.18 | (-3.14, -0.78)" | 0.21/0.21" | -- | below 4.5 cut |
| 2024-11-26 | 2 | 0.23 h | -26.0 deg | 4.81 | (-4.20, -0.52)" | 0.16/0.16" | (+0.06, +0.18)" | **PROMOTED (ADES)** |

Post-selection holdout-2015 LOO-CV across all 7 rows drops from **`114.717"`** (unconstrained hyperbolic) and **`51.136"`** (bound `e <= 0.98` competitor) to **`0.611"`**.

### 3.2 `2016 TP120` (`A . E1 . [OBJ]`): Tentative 5-Opposition Archival Normal Point & 4D Gaussian Position-Rate Likelihood

- **Primary `36.01`-Day Track Stack (`2023_rzi`):** `20` frames (Gaia DR3 tied at `19.3 mas` median arithmetic-mean 1D axis scatter, track sync `0.000225"`) across `10` nights yield **`S/N = 5.82`** (`LO1 = 5.11`, `Odd/Evn = 4.31/3.72`, `19/20` pos, off-sky blank `+0.78`, `+26" = 3.21` / `-26" = 3.06`), evaluated at contributing nighttime exposure `2023-01-18T03:09:47.77Z` (solar altitude `-33.5` deg).
- **4D Linear Inverse-Variance Gaussian Likelihood & Temporal Split Audit (Why Tentatively Scoped at `E1`):** Evaluating a genuine 4D linear inverse-variance matched-filter Gaussian log-likelihood `Delta(-2 ln L)(dRA_0, dDec_0, dv_RA, dv_Dec)` over the 20 frames (conditional on the MPC track frame) gives peak `Delta(-2 ln L) = 46.71` with marginalized 1-sigma widths `sigma(dRA_0) = 0.180"`, `sigma(dDec_0) = 0.068"`, `sigma(dv_RA) = 0.0580"/d`, `sigma(dv_Dec) = 0.0068"/d` and position-rate correlations `rho(dRA, dv_RA) = -0.840`, `rho(dDec, dv_Dec) = -0.165`. Axis-specific velocity-profile dispersions `(0.136, 0.159)"` are folded axis-by-axis into `rmsRA/rmsDec`. Freely searching Half-1 (`10f`) finds a competing maximum at `(-2.31, +0.31)"` (`S/N = 5.51`), scoring `-0.20` in Half-2; Half-2 finds `(-0.25, +0.24)"` (`S/N = 4.20`), scoring `+3.39` in Half-1; alternate-night cross-tests give `3.93` / `2.74` and whole-night LOO minimum is `4.85`. Because of the competing H1 peak and hold-2020 prior shift, `2016 TP120` remains **`A . E1 . [OBJ]`** pending an independent time-resolved epoch.
- **Common-Pixel 4-Band Forced Fluxes & Limits:** `g` (`n=6`, S/N `1.40`, 3-sigma limit `>24.004`, formal `24.836 +/- 0.778`), `r` (`n=9`, S/N `4.35`, `23.933 +/- 0.249`), `i` (`n=1`, S/N `1.51`, 3-sigma limit `>22.388`, single noisy frame `23.135 +/- 0.72`), `z` (`n=10`, S/N `3.72`, `23.761 +/- 0.292`). Excluded diagnostics: `2022_rzg` (`S/N = 3.10`) and `2015_rizg` (`S/N = 3.51` vs adverse `-26" = 4.06`).
- **Sampled 50-kyr COM-Centered Dynamics (`10`-yr Cadence, `5,001` Samples):** Sampled nominal `q = [40.1325, 40.1368] AU`, sampled minimum Neptune distance **`10.825 AU`**, `0/5,001` nominal and `0/60,012` 12-clone samples `< 40 AU` (`[40.1076, 40.1484] AU`). Finite sampled diagnostic only -- not a continuous lower bound or multi-Gyr detached classification.

### 3.3 `2023 PW4` (`A . E2 . [OBJ]`): Single-Pivot Reversal, Twilight Veto, Split-Half Templates & Forced Common-Pixel SED

- **Station `269` Reconciled & Exact Twilight Audit:** Track sync = **`0.000222"`** (`36/36` Gaia DR3 tied at `15.1 mas` median arithmetic-mean 1D axis scatter). On `2022-07-05`, the `36` exposures span solar altitudes **`-59.23` to `-14.29` deg** (solar altitude at mean epoch = **`-35.09` deg**; arithmetic mean of the 36 exposure altitudes = **`-35.22` deg**; **`5`** exposures in astronomical twilight `> -18 deg`). Removing twilight preserves the detection at the exact pixel `(39, 36)`: all 36f `S/N = 7.85` (`LO1 = 7.29`), dark `< -18 deg` (`31f`): **`S/N = 6.91` (`LO1 = 6.54`)**, `< -20 deg` (`28f`): `S/N = 6.52`, `< -26 deg` (`22f`): `S/N = 5.54`; the strictest `< -40 deg` subset (`13f`) drops just below `4.5` to `S/N = 4.40` (`LO1 = 3.89`).
- **Single-Pivot Global Reversal, Split-Half Templates & Intra-Night Motion:** Reversing all 36 frames around ONE common pivot (Catalog mean start time of 23 catalog r exposures on 2022-07-05 (MJD 59765.3732348, 605 s earlier than the 15-retained-frame midpoint 59765.3802345).) crushes the global 36f reversed stack to **`S/N = 3.76`** (3-band joint **`4.02`**) and stationary 36f to `4.00` (3-band joint `4.09`, at `r`-peak `4.06`), vs moving 36f **`S/N = 7.85`** (3-band joint **`6.93`**; combined 36f `+26" = 3.07`, `-26" = 2.60`). Disjoint alternating template halves recover `tmpl_A = 6.20` / `tmpl_B = 5.07`. Fixed-sky `z -> i` displacement over `2.61 h` is `3.25"` vs `2.70"` expected motion.
- **Distinguished Photometry:** Common-pixel forced magnitudes at the combined 36f peak (plotted in Fig 2d and matching ADES `r`): `r = 24.577`, `i = 24.062`, `z = 23.942` (vs independent per-band peak maxima: `r = 24.563`, `i = 24.110`, `z = 23.759`).

### 3.4 Complete-Frame Randomized Blind Shams (Image + Night + Orbit Gate), LOO-CV, Pre-Extraction Tests & 2027 Model Predictions

| Target (Complete Full-Frame Trials) | Effective Box | Planted (`SNR>=4.5 & <=0.8"`) | **Planted Image+Orbit Gate** | Empty FPs (Img -> Orbit Gate) | Empty Max S/N | 95% Per-Track Upper FP |
|---|---:|---:|---:|---:|---:|---:|
| 2015 UH87 (`2024_r`, 15/15 & 15/15 full 20f) | `+/-6.575"` | 15/15 | **9/15** (vet 15/15) | 1/15 img -> **0/15 orb** | 5.569 | 18.1% |
| 2016 TP120 (`2023_rzi`, 15/15 & 15/15 full 20f) | `+/-4.734"` | 11/15 | **6/15** (vet 9/15) | 0/15 img -> **0/15 orb** | 3.69 | 18.1% |
| 2023 PW4 (`2022 z+r+i`, 15/15 & 15/15 full 36f!) | `+/-3.682"` | 13/15 | **13/15** (vet 13/15) | 0/15 img -> **0/15 orb** | 3.982 | 18.1% |

On `2015 UH87`, the sole empty-track image-vetted survivor (`2015 UH87` trial 9 (`S/N = 5.57`, 5 nights), rejected by the 5-body N-body orbit gate at `RMS = 0.679"` > `0.60"`) demonstrates the physical necessity of evaluating the end-to-end 5-body N-body orbit gate on controls rather than stopping at image vetting alone.

**Pre-Extraction Prior-Sensitivity & Difficult-Season Tests (Same Science Images; Distinct From Unused-Epoch Predictive Error):**

| Object | Withheld Opp (Train Obs) | Track Shift `(dE, dN)` | Narrow Box Blind Result | Wide / Family Result |
|---|---|---|---|---|
| 2015 UH87 | 2019 (11 train MPC) (18/20f) | (-5.72, +0.51)" | +/-6.5" (YES, peak 9.91) | +/-12.0" (RECOVERED, peak 9.91, err 0.20") |
| 2015 UH87 | 2015_bound_rival (8 train MPC, 11/20f) | (+369.09, +59.87)" | off-box (>360" shift) | +/-12.0" (MISS, noise peak 4.39) |
| 2016 TP120 | 2020 (11 train MPC) | (+5.05, +2.42)" | +/-4.5" (MISS, peak 3.37) | +/-8.5" (RECOVERED, peak 4.89, err 0.19") |
| 2016 TP120 | 2019 (9 train MPC) | (+2.02, +0.98)" | +/-4.5" (YES, peak 5.84) | +/-8.5" (RECOVERED, peak 5.84, err 0.07") |
| 2023 PW4 | 2023 (2024-only 8-obs single-season family) (5 circular r=68-84 AU) | sep 161-2856" in 2022 | off-box (single opp) | withheld 2023 MPC RMS 78-1446" |

**Complete Post-Selection Leave-Opposition-Out CV (All 12 Groups; `0` RuntimeWarnings):**

| Object | Held-Out Opposition | Rows | Full Group RMS | Max Row Offset | Train `a` | Jacobian Cond |
|---|---|---:|---:|---:|---:|---:|
| 2015 UH87 | opp_1_2015 | 7 | 0.611" | 0.675" | 62.37 AU | 325 |
| 2015 UH87 | opp_2_2016 | 4 | 0.470" | 0.609" | 62.40 AU | 310 |
| 2015 UH87 | opp_3_2019 | 4 | 1.107" | 1.173" | 62.52 AU | 347 |
| 2015 UH87 | opp_4_2024 | 9 | 4.762" | 5.512" | 62.66 AU | 450 |
| 2016 TP120 | opp_1_2016 | 2 | 0.497" | 0.525" | 166.60 AU | 497 |
| 2016 TP120 | opp_2_2017 | 5 | 0.299" | 0.395" | 166.79 AU | 540 |
| 2016 TP120 | opp_3_2019 | 4 | 0.149" | 0.208" | 166.70 AU | 235 |
| 2016 TP120 | opp_4_2020 | 2 | 0.093" | 0.120" | 166.50 AU | 282 |
| 2016 TP120 | opp_5_2023 | 1 | 0.353" | 0.353" | 166.71 AU | 338 |
| 2023 PW4 | opp_1_2022 | 1 | 1.082" | 1.082" | 119.50 AU | 3040 |
| 2023 PW4 | opp_2_2023 | 7 | 7.504" | 9.954" | 340.32 AU | 56620 |
| 2023 PW4 | opp_3_2024 | 8 | 0.321" | 0.621" | 103.47 AU | 1197 |

**2027 Rubin `X05` Model Predictions (5,000 Extended Clones Under 5-Body N-Body + Per-Clone Light Time; Uncalibrated Pending Future Epochs; 1-sigma Contour = `68.269%` `chi^2 = 2.296`):**

| Object | 2027 Epoch (`X05`) | MPC-Arc vs Live JPL | Extended Model 2027 `X05` | Range `rho` | 2D 68.3% Model Ellipse (`draw frac`) | 2D 95% Model Ellipse (`draw frac`) | Weight Shift (`0.30" / PSV`) |
|---|---|---|---|---:|---|---|---|
| **2015 UH87** | 61655.0 (2027-09-07) | **1.555"** (3sig SMAA=53.0") | **328.056196, -22.135867** | 79.01 AU | 0.49" x 0.15" (PA 79.5 deg; draw frac=67.2%) | 0.79" x 0.25" (draw frac=94.8%) | 0.282" / 0.051" |
| **2016 TP120** | 61715.0 (2027-11-06) | **0.873"** (3sig SMAA=98.5") | **54.160117, -14.395083** | 56.19 AU | 1.89" x 0.36" (PA 69.0 deg; draw frac=68.0%) | 3.05" x 0.59" (draw frac=94.9%) | 0.226" / 0.100" |
| **2023 PW4** | 61640.0 (2027-08-23) | **5.411"** (3sig SMAA=474.3") | **336.570126, -2.616738** | 72.78 AU | 5.17" x 0.36" (PA 50.1 deg; draw frac=67.7%) | 8.36" x 0.58" (draw frac=94.9%) | 0.375" / 0.074" |

![Pillar 2 Common-Epoch Orbits, Complete 12-Group LOO-CV, 10-yr Sampled Dynamics, and Common-Pixel Forced SEDs](outputs/fig2_pillar2_orbits_loocv_dynamics.png)

---

## 4. Pillar 1: Subaru 8.2m HSC COSMOS 2014 Blind GPU Survey (`T09`, `16` Patches)

**Separated Catalog Attribution (`T09`):** WCS base = Subaru HSC-SSP PDR3 Tract 9813 TAN coadd WCS (internally tied to PS1 PV3); astrometric registration check = Local Gaia DR3 diagnostic comparison (~30-50 mas; warp WCS unmodified); photometry = HSC-SSP PDR3 PS1-calibrated coadd zero point (ZP = 27.0 AB).

### 4.1 Four Selected Two-Night Pairs (`FWD = 4` vs `REV_NULL = 0`) + Rejected `REV-NULL-01`

All timestamps use exact header `TIMESYS=TAI -> UTC` (`UTC = TAI - 35.0 s`): Night 1 `MJD 56743.3559499` (offline solar alt `-54.17 deg`, `< 0.35 deg` from Astropy vacuum AltAz), Night 2 `MJD 56744.4889535` (offline solar alt `-60.24 deg`), baseline `27.19209 h`. Stage-2 moving-coadd cutouts use float64 sky/pixel coordinates and float64 Gaussian matched filtering over float32 resampled HSC-SSP PDR3 warp stamps and medians. Running the **single shared selection function `run_unified_selection_pipeline`** (tie regression passed = `True`) with unified canonical ID crosswalk yields **`4` two-night candidates vs `0` `REV_NULL`** (symmetrically archived `REV-NULL-01` fails Stage-2 at `N1 = 2.254` and is plotted as Row 5 of Fig 3):

| Candidate | Patch | N1 `(RA, Dec)` | Sky Rate | Circular Branches (Pro / Retro) | S2 N1 / N2 S/N (S2 / GPU LO1) | Blanks `N2@N1 / N1@N2` | `i_AB` N1 / N2 | 2D FWHM N1 / N2 vs Star | Refined N2 Masks (Support & Shift) | Both-Night SkyBoT (`-observer=T09`) |
|---|---|---|---|---|---|---|---|---|---|---|
| **HSC-COS14-01** | 3,5 | 150.37769, +2.43659 | 2.4862"/h | **42.14 / 56.64 AU** | 14.52 / 5.56 (S2 LO1=4.352, GPU LO1=6.54) | +0.41 / +1.13 | 26.45 / 25.80 | 0.45x0.57" (star 0.57") / 0.97x1.46" (star 0.76") | NO_DATA=2 (ctr 24/30, 6/8; shift 0.154") | N1: 204/0 hits; N2: 204/0 hits (-observer=T09) |
| **HSC-COS14-02** | 5,3 | 150.08659, +2.07403 | 2.4091"/h | **42.68 / 59.47 AU** | 10.87 / 6.11 (S2 LO1=4.443, GPU LO1=6.25) | +0.17 / -0.24 | 26.01 / 26.32 | 0.67x0.78" (star 0.56") / 0.65x0.73" (star 0.76") | BAD=2, INTRP=2, EDGE=1 (ctr 27/30, 6/8; shift 0.007") | N1: 204/0 hits; N2: 200/1 hits (-observer=T09) |
| **HSC-COS14-03** | 2,4 | 150.71668, +2.28419 | 2.1966"/h | **48.28 / 64.15 AU** | 12.04 / 7.01 (S2 LO1=5.622, GPU LO1=6.38) | -0.49 / -0.69 | 26.49 / 26.08 | 0.51x0.58" (star 0.57") / 0.72x1.04" (star 0.75") | NO_DATA=1 (ctr 22/30, 7/8; shift 0.013") | N1: 204/0 hits; N2: 204/0 hits (-observer=T09) |
| **HSC-COS14-05** | 2,4 | 150.66164, +2.15496 | 2.5083"/h | **41.62 / 56.87 AU** | 12.27 / 6.49 (S2 LO1=5.335, GPU LO1=4.97) | -0.55 / -0.32 | 26.58 / 26.03 | 0.46x0.62" (star 0.57") / 1.23x2.37" (star 0.75") | NO_DATA=1 (ctr 28/30, 7/8; shift 0.521") | N1: 204/0 hits; N2: 200/1 hits (-observer=T09) |

- **Topocentric SkyBoT (`-observer=T09`) Neighbors & Honest Caveats:** `HSC-COS14-02` N2 (`-observer=T09`, ticket `188496657562893302`): `124678 2001 SD111` (MB>Inner, sep `81.005", err=0.015"`, rates `-19.7799, 10.180"/h`); `HSC-COS14-05` N2 (`-observer=T09`, ticket `188496658851369408`): `- 2014 EC86` (MB>Middle, sep `48.814", err=227601.500"`, rates `-10.6500, 22.494"/h`). Both main-belt nominal rates exceed our candidate rates (`2.20-2.51"/h`), though `2014 EC86`'s huge positional uncertainty prevents categorical exclusion by nominal position alone, and HTTP `204` cannot exclude uncataloged bodies. Morphology caveats: `HSC-COS14-03` is cleanest; `HSC-COS14-01` has a broad N2 profile; `HSC-COS14-02` sits near a background source with `MP_BAD/MP_INTRP` visits; and **`HSC-COS14-05` is the most fragile** (elongated/capped N2 profile, `0.521"` N2 shift; refined-centroid mask audit and exact 51x51 per-pixel support maps archived in `pillar1_cosmos_stamps.npz`). Two nights (`27.19 h`) cannot determine a unique orbit or certify undesignated identity (`E1` per object) without a third epoch.

![Pillar 1 Subaru HSC COSMOS 2014 Candidates and Rejected Control REV-NULL-01](outputs/fig3_pillar1_subaru_cosmos_discoveries.png)

### 4.2 Unified-Order 16-Patch Calibration (`i_orb <= 35.0 deg`, Empirical 2D PSF, Exact `1F1` & Retained Zero-Area Bootstraps)

- **Footprint (Zero Double-Rounding):** `264,040,000` unique pixels = **`0.575020 deg^2`** flat-pixel (`0.574994 deg^2` exact spherical TAN solid angle; gross 16-patch overlapping sum = `0.614656 deg^2`).
- **Exact Angular Prior, PSF Disclosure & Insertion Accounting:** Exact 3D circular Keplerian orbits with i_orb drawn uniformly on [|beta_ecl|, 35.0 deg] via exact cos(psi) = cos(i_orb)/cos(beta_ecl) and equal ascending/descending branch probability; 0/720 trials exceed i_orb = 35.0 deg. (`max i_orb = 34.9964 deg`, `0/720` above `35.0 deg`). Planting uses empirical 21x21 per-visit Gaia stellar kernels truncated at `9.5 px` (falling back to patch-night median when `< 5` clean stars survive; per-visit fallback flags were not individually recorded during GPU extraction and are disclosed in `inputs/upstream_provenance_v4.json`, alongside the `266` full-SHA256 vs `342` range-read warp inventory). Geometric `[10, 4190)` vs rounded planting `[11, 4189)` differs on `15` trial/patch pairs (`29` patch-visits, zero-insert pairs `[(412, '5,3'), (670, '4,6')]`, `8` trials lacking both-night insertion across the mosaic union, and `9` lacking single-patch both-night insertion because `trial 492` has N1 on `4,5` and N2 on `5,5`; all retained conservatively in the `720`-trial denominator).
- **Exact Measurement-to-Classification Leakage Matrix (Unified Pipeline, Truth Matched LAST):**
  - `45-100 AU` (`144` attempted): `60` Stage-2 -> `60` explicit `near_prograde` (`< 100 AU`), **`0` leaked `>= 100 AU`** (`3` seam-rescued).
  - `100-160 AU` (`384` attempted): `139` Stage-2 -> **`139` `>= 100 AU`**, `0` leaked `< 100 AU`, `0` retro/no-root (`6` seam-rescued).
  - `160-270 AU` (`192` attempted): `21` Stage-2 -> **`21` `>= 100 AU`**, `0` leaked `< 100 AU`, `0` retro/no-root (`1` seam-rescued).
  - Unmatched planted-field detections outside `10/12 px` truth tolerance (excluded from recovery credit; potential planted-field contamination diagnostics archived in JSON, incl. one `106.90 AU` prograde case on patch `3,5` and one no-root case on `4,5`): **`2`**.

| Exact Circular Regime (`i_orb <= 35 deg`) | Mag | Attempted | S2 Det | **Matched End-to-End** | CP 68% Eff | Exact `A_eff` | Conditional 95% Sens (and Exact `1F1` Hom. Model) | CP 68% / 16-Patch Boot `[p16, p84]` (All 2k Draws) |
|---|---|---:|---:|---|---:|---:|---|---|
| 45-100 AU (non-zero bin) | i=25.5 | 48 | 33/48 | **33/48 (68.8%)** | [60.7%, 75.9%] | 0.39583 deg^2 | N/A (non-zero bin; ref 2.996/A_eff = 7.57) | [6.86, 8.59] / [7.00, 8.31] |
| 45-100 AU (non-zero bin) | i=26.2 | 48 | 25/48 | **25/48 (52.1%)** | [43.9%, 60.2%] | 0.29706 deg^2 | N/A (non-zero bin; ref 2.996/A_eff = 10.08) | [8.66, 11.87] / [8.78, 11.90] |
| 45-100 AU (non-zero bin) | i=26.8 | 48 | 2/48 | **2/48 (4.2%)** | [1.5%, 9.4%] | 0.02411 deg^2 | N/A (non-zero bin; ref 2.996/A_eff = 124.26) | [55.43, 352.02] / [81.85, 257.92] |
| 100-160 AU (Farfarout, 0/16) | i=25.5 | 128 | 89/128 | **89/128 (69.5%)** | [64.9%, 73.8%] | 0.39892 deg^2 | < **7.51** (1F1 hom. model: 7.61) | [7.06, 8.02] / [7.09, 7.97] |
| 100-160 AU (Farfarout, 0/16) | i=26.2 | 128 | 49/128 | **49/128 (38.3%)** | [33.7%, 43.0%] | 0.22054 deg^2 | < **13.58** (1F1 hom. model: 13.95) | [12.10, 15.45] / [12.24, 15.40] |
| 100-160 AU (Farfarout, 0/16) | i=26.8 | 128 | 1/128 | **1/128 (0.8%)** | [0.1%, 2.5%] | 0.00436 deg^2 | < **687.80** (1F1 hom. model: 4364) | [203.93, 3862.74] / [343.90, inf] (735/2k zero) |
| 160-270 AU (Slow, 0/16) | i=25.5 | 64 | 16/64 | **16/64 (25.0%)** | [19.3%, 31.6%] | 0.14465 deg^2 | < **20.71** (1F1 hom. model: 22.62) | [16.49, 27.00] / [16.77, 25.80] |
| 160-270 AU (Slow, 0/16) | i=26.2 | 64 | 5/64 | **5/64 (7.8%)** | [4.5%, 12.8%] | 0.04443 deg^2 | < **67.43** (1F1 hom. model: 91.83) | [40.85, 116.30] / [47.60, 114.63] |
| 160-270 AU (Slow, 0/16) | i=26.8 | 64 | 0/64 | **0/64 (0.0%)** | [0.0%, 2.8%] | 0.00000 deg^2 | unconstrained (0 rec) | -- / unconstrained (2000/2k zero) |

- **Scoped Farfarout-Regime Null (`r = 100-160 AU`, `i_orb <= 35.0 deg`, `0/16` observed under exact symmetric classifier `r_prograde >= 100 AU`):** `i = 25.5`: **< 7.51 deg^-2 conditional (exact 1F1 hom. Beta-mixture model: 7.61 deg^-2)**; `i = 26.2`: **< 13.58 deg^-2 conditional (exact 1F1 hom. Beta-mixture model: 13.95 deg^-2)**; `i = 26.8`: **< 687.80 deg^-2 conditional (exact 1F1 hom. Beta-mixture model: ~4364 deg^-2)** (with `735/2,000` zero-exposure patch bootstraps giving unconstrained `p84 = inf`). These pointwise fixed-efficiency sensitivities (and idealized homogeneous `1F1` Beta-mixture roots) do NOT assert a general frequentist population-coverage guarantee under patch-correlated seeing or a luminosity-function integral. The `45-100 AU` bin carries NO zero-count limit (`4` total prograde roots `< 100 AU`, with `1` prograde root inside `[45, 100)` AU: `HSC-COS14-03` at `48.28 AU`, plus retrograde alternatives that do not add extra objects).

![Pillar 1 Unified-Order 16-Patch Efficiency and Conditional Farfarout-Regime Sensitivities](outputs/fig4_pillar1_completeness_and_limits.png)

---

## 5. Supplementary Contextual Nulls & Search Denominator

- **Rubin LSST Fink DDF 7-Field Null (Supplied Context):** `0` confirmed 4-night ultra-distant (`4-32"/day`) tracks (`FWD = 0`, `REV = 0`).
- **Euclid DR1 Low-Latitude Cross-Check (Supplied Context):** `0` ultra-distant `r > 100 AU` multi-epoch tracks (`EDF-N` excluded).
- **Track B DECam Denominator (`18` objects screened):** `3` archival links (`2015 UH87`, `2016 TP120`, `2023 PW4`), `3` priority exclusions (`2017 DN170`, `2026 EJ144`, `2021 RW209`), `3` held (`2015 TH367`, `2023 PX4`, `2021 DK18`), `9` rejected.

---

## 6. Offline Reproducibility & ADES 2017 Draft Verification

Running `PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 python -B -W error::RuntimeWarning reproduce_all.py --check-manifest` executes 100% offline from the sealed `inputs/` archives (`inputs/*.npz`, `inputs/*.json`, `inputs/*.xsd`) with zero network imports, zero `astropy` dependency, zero warning suppression, strict RFC-8259 JSON (`allow_nan=False`), `0` ADES 2017 XSD diagnostics on BOTH single-telescope draft files (`ades_decam_w84.psv`: `11` rows; `ades_subaru_t09.psv`: `8` rows), and byte-exact `LIVE == coldA == coldB` reproduction across all outputs, figures, and Markdown documents (all prose statistics are rendered directly from `forensic_results.json`; figures are regenerated deterministically from sealed `inputs/*.npz` stamp/ephemeris arrays, `inputs/*.json` receipts, and `forensic_results.json`). **Archival Status:** Schema-valid archival ADES 2017 draft tables only (not yet submitted to MPC; archival submitter verification, accountable human observer/measurer approval, NOIRLab/HSC program credits, and MPC guidance on track-conditioned normal points are required prior to any submission).
