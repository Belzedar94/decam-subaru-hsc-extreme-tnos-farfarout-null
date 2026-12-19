# Red-Team Forensic Audit & R3 -> R4 Remediation Ledger (v4)

**Bundle:** `bundle_p2_v4` (Playbook v3.0 Capa 6 + Full 16-Box Audit + Remediation of `ASTRA_AUDIT_FARTHEST_TNO_DECAM_HSC_R3.md`).
**Preserved Sealed Predecessors (All 3 Verified Untouched):**
- R1 `bundle_p2/manifest.sha256` SHA-256: `d89f6fba310c0ec7508f3fde3fac4da7b8cd10d86318210630b7844642cea09b`
- R2 `bundle_p2_v2/manifest.sha256` SHA-256: `5926a961f446c44fec80c4043a1af9c8765232ed977c3bbf1def070d4807ba80`
- R3 `bundle_p2_v3/manifest.sha256` SHA-256: `a882ad458895d2c75abaa5bc88e7e971984413c47894d7d5f60556df6f4cd29b`

---

## 1. Point-by-Point Astra R3 -> R4 Remediation Traceability

| Astra R3 Finding | Root Cause in R3 (`bundle_p2_v3`) | Verified Remediation in R4 (`bundle_p2_v4`) |
|---|---|---|
| **§8.4 Circular `cov >= 95%`, Noisy MC `4228.24` & Dropped Zero-Area Bootstraps** | Same-draw check guaranteed `95%` algebraically; 10k MC had seed scatter (`4228` vs `4364`); `735/2,000` zero-`A_eff` resamples at `i=26.8` were discarded | Removed all circular `cov >= 95%` claims; scoped `B . E2 . [NULL]` to observed `0/16` + fixed-efficiency conditional endpoints (`7.51`, `13.58`, `687.80`); replaced MC with exact deterministic `1F1(k, n+1, -s*Sigma)=0.05` (`7.61`, `13.95`, `4363.95`, Gauss-Jacobi err `< 1e-7`), labeled strictly as idealized homogeneous model; retained ALL `2,000` bootstrap draws (`735/2,000` zero -> `p84 = inf`, open upward arrow on Fig 4) |
| **§7.1 & §8.3 HSC ID Collision, Selection Order & Near-Bin Negation** | `pre_dedup_real_fwd` used `04/05` while `discoveries` used `05/06`; real ran `dedup -> S2` vs INJ `S2 -> dedup`; near-bin pass used negation of `>=100` | Unified canonical `hsc_id_crosswalk` with uniqueness & coordinate assertions; single shared `run_unified_selection_pipeline` (`S2 -> 3" dedup -> classifier`) across `FWD/REV/INJ` with close-neighbor tie regression test (`passed=True`); explicit `near_prograde` class test (never counting no-root pairs); exact `observed_prograde_lt100_count=4` & `in_45_100=1` |
| **§4.3 & §8.2 Support Maps, Insertion Losses & Upstream Provenance** | Center Boolean flags lacked per-pixel support/weights; `[10,4190)` vs `[11,4189)` edge losses unlogged; sibling scripts & 342 range-read warps unpinned | Archived exact 51x51 per-pixel contributing-visit counts & Stage-1 inverse-variance weights in `pillar1_cosmos_stamps.npz`; logged `15` boundary pairs / `29` visits, zero-insert `[(412, '5,3'), (670, '4,6')]`, `8` mosaic-union incomplete trials (`9` single-patch incl. split `trial 492`); froze `inputs/upstream_provenance_v4.json` (script SHA-256s, `16` checkpoint hashes, PSF fallback disclosure, `266`-full vs `342`-range warp accounting) |
| **§5 & §6.3 `PW4` Partial Shams, Orbit-Gate Controls, `TP120` Likelihood & Difficult Seasons** | Only `7/15` `PW4` shams had 36f; controls stopped at image vetting; `TP120` used S/N grid & max-axis sigma; `UH87 hold-2019` lost 2 frames unlogged | Re-extracted guaranteed full-length shams (`UH87 15/15`, `TP120 15/15`, `PW4 15/15` full `36`f `z+r+i`) and carried controls through night-selection & 5-body N-body orbit gate (`1/45` img-only [UH87 trial 9 S/N=5.57 rejected at RMS=0.679"] -> `0/45` end-to-end orbit FPs); added genuine 4D linear inverse-variance Gaussian likelihood (`Delta(-2 ln L)=46.71`) & axis-specific `rmsRA/rmsDec` for `TP120`; logged `UH87 hold-2019` dropped exposures & added pre-extraction `UH87 hold-2015` bound rival & `PW4 2024`-only family |
| **§2, §3, §4, §6.5, §9 Tables, 16-Box Count, Rounding, Solar Alts, Live Zenodo & Figures** | Claimed `16/16` tables (actually `9/9`) & `16-Box` with 11 lines; `PW4` mean-epoch vs mean-of-altitudes conflated; two-step rounding (`10.82`, `42.67`); hardcoded literals & Zenodo strings; Fig 1/3/4 minor label flaws | Verified actual `9/9` GFM tables & enumerated all `16/16` distinct Playbook v3.0 boxes below; distinguished `PW4` `-35.09` vs `-35.22 deg` & `< -40 deg` cut (`4.40`); eliminated two-step rounding (`10.825 AU`, `42.68 AU`); dynamically downloaded & parsed `Zenodo 25112447/25108796` + spherical Haversine ITF scan (`0` W84 / `0` HSC); zero result literals in `render_docs_v4.py`; fixed Fig 1 `r`-subset label, Fig 3 `pro/retro branches`, and Fig 4 `1F1` + `boot p84=inf` arrow |

---

## 2. Candid Open Residual Boundaries & Falsification Conditions

1. **`2016 TP120` Remains `A . E1 . [OBJ]`:** Competing Half-1 free maximum (`5.51` -> `-0.20` in H2) and hold-2020 prior shift (`+5.05" E, +2.42" N`, outside nominal `+/-4.5"`) keep `TP120` tentative pending an independent time-resolved epoch.
2. **Archival Link vs Calibrated Future Pointing:** For `2015 UH87` (`A . E2 . [OBJ]`) and `2023 PW4` (`A . E2 . [OBJ]`), the certified finding is the archival cross-opposition link. The 2027 `X05` ellipses are model predictions conditional on the current fit covariance (`PW4` middle-season LOO-CV RMS is `7.50"`); calibrated out-of-sample pointing precision awaits unused future epochs.
3. **Subaru HSC Two-Night List (`B . E2 . [POP]`):** Validated as a selected two-night candidate list (`FWD = 4` vs `REV_NULL = 0`). Individual new-object identities remain `E1` pending a third night, with `HSC-COS14-05` explicitly flagged as the most fragile candidate.
4. **Farfarout-Regime Null Boundary (`B . E2 . [NULL]`):** Strictly scoped to observed `0/16` and pointwise fixed-efficiency conditional sensitivities (`i = 25.5`: `< 7.51`, `i = 26.2`: `< 13.58`, `i = 26.8`: `< 687.80 deg^-2`) for circular prograde orbits (`r = 100-160 AU`, `i_orb <= 35.0 deg`) over `0.575020 deg^2`. The `1F1` Beta-mixture values represent an idealized homogeneous-efficiency model, not a general frequentist population-coverage guarantee under patch-correlated seeing; full-wing PSF preservation on every individual visit was not individually logged during extraction.
5. **Archival MPC Submission Readiness:** Both ADES 2017 PSV files pass official XSD validation (`0` errors), but remain unsubmitted drafts pending MPC archival submitter verification, accountable human observer/measurer approval, and program credit confirmation.

---

## 3. Complete 16-Box Playbook v3.0 Audit Ledger

1. **Box 1 -- Fresh Bounded Gate V0++ Priority & MPC/ITF Audit:** **PASS** (live MPC `get-obs`, spherical Haversine `itf.txt.gz`, SkyDex FTS5, live `Zenodo 25157200/25112447/25108796`, Recent MPECs, SciScape, arXiv, Crossref, Horizons refreshed `2026-12-19T03:28:10Z`).
2. **Box 2 -- Zero Network Imports in Sealed Offline Code:** **PASS** (AST scan across all 4 `.py` files in `bundle_p2_v4/`).
3. **Box 3 -- Zero `astropy` / External Archive Dependency in Sealed Offline Code:** **PASS** (AST scan; runs on bare Python 3.12 + NumPy/SciPy/Matplotlib).
4. **Box 4 -- Zero Warning Suppression & Clean Execution Under `-W error::RuntimeWarning`:** **PASS** (`0` `filterwarnings`, `rc=0`, `0 B` stderr).
5. **Box 5 -- Strict RFC-8259 JSON (`allow_nan=False`, No Duplicate Keys, Finite Round-Trip):** **PASS** across all JSON inputs & outputs.
6. **Box 6 -- Official ADES 2017 XSD Schema Validation (`submit_v2017.xsd`):** **PASS** (`ades_decam_w84.psv`: `11` rows / `0` errors; `ades_subaru_t09.psv`: `8` rows / `0` errors; draft submission status explicitly disclosed).
7. **Box 7 -- Astronomical-Night Verification (`solar_alt < -18 deg`) on All Exported ADES Rows & Twilight Cut Audit:** **PASS** (all 19 exported epochs `< -18 deg`; `PW4` 5/36 twilight frames audited explicitly down to `< -40 deg`).
8. **Box 8 -- Fail-Closed Ephemeris Bounds & Observatory Station Lookup:** **PASS** (`ValueError` out-of-range MJD, `KeyError` unknown station; station `269` verified).
9. **Box 9 -- Positive-Control & Null-Control Calibration (Shifted, Global Reversal, Split-Half, Complete-Frame Shams + Orbit Gate):** **PASS** (`UH87` `15/15`, `TP120` `15/15`, `PW4` `15/15` complete-frame shams; `1/45` img-only [UH87 trial 9 S/N=5.57 rejected at RMS=0.679"] -> `0/45` end-to-end orbit FPs; `PW4` single-pivot global reversal crushed to `3.76`).
10. **Box 10 -- Unified Selection Pipeline, ID Crosswalk & Tie Regression Test (Pillar 1):** **PASS** (`run_unified_selection_pipeline` identical across `FWD/REV/INJ`; tie regression = `True`; `0` ID collisions; `0/144` near-to-ultradistant leakage across `100 AU`).
11. **Box 11 -- Exact Deterministic Integration & Honest Uncertainty Scope (No Circular Coverage, Zero-Area Bootstraps Retained):** **PASS** (exact `1F1` cross-checked against 160-node Gauss-Jacobi `< 1e-7`; all `2,000` bootstrap resamples retained with `p84 = inf` at `i = 26.8`).
12. **Box 12 -- Complete Upstream Provenance & Input Receipt Binding:** **PASS** (`inputs/upstream_provenance_v4.json` freezes script SHA-256s, `16` checkpoints, PSF fallback disclosure, and `266`-full vs `342`-range warp accounting; 51x51 per-pixel support & inv-var maps in `pillar1_cosmos_stamps.npz`).
13. **Box 13 -- Text Hygiene, Strict GFM Tables (`9/9`) & Zero Result Literals in Renderer:** **PASS** (`0` `U+2013`/`U+2014` across all `.py/.md/.json/.psv/.xsd`; `9/9` GFM tables verified: 8 in `REPORT.md`, 1 in `RED_TEAM_AUDIT.md`).
14. **Box 14 -- Programmatic Fig 2a Zero-Overlap Assertion & Native 300-DPI Visual Inspection of All 4 PNGs:** **PASS** (zero markers under Fig 2a legend; all 4 PNGs inspected natively).
15. **Box 15 -- Dual Minimal Input-Only Cold Replay (`LIVE == coldA == coldB`) & Preservation of All 3 Prior Seals:** **PASS** (100% SHA-256 byte-exact across all payload files; `bundle_p2/`, `bundle_p2_v2/`, and `bundle_p2_v3/` verified untouched).
16. **Box 16 -- External Independent Verification & MPC Archival Acceptance (Required for `E3`):** **EXTERNAL / PENDING** (not yet submitted to MPC or externally confirmed by unused observing epochs).
