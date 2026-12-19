# Archival DECam Extreme TNO Links (2015 UH87, 2023 PW4, 2016 TP120), Four Subaru HSC COSMOS 2014 Pairs, and Conditional Farfarout-Regime Null (v1.0.0)

Independent offline-reproducible archival Solar System study by **David Jimenez Alba** (ORCID: `0009-0007-2264-3540`), audited across four independent astrophysics referee rounds (`24/24` byte-exact cold replay, `19/19` ADES 2017 XSD rows with zero schema errors, `0/45` end-to-end N-body orbit false positives).

## Independent Audited Grades (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0)

- **Overall Observational Package:** **`A / E2 / [POP]`** (does not claim a new farthest-object or perihelion record; `E3` requires independent external verification / MPC acceptance)
- **`2015 UH87` (80.57 AU archival 2024 W84 4th-opposition link, 9 single nights, S/N 11.04, 5.54x shrinkage):** **`A / E2 / [OBJ]`**
- **`2023 PW4` (76.28 AU archival 2022-07-05 W84 3rd-opposition 36f z+r+i link, S/N 7.85, 14.61x shrinkage):** **`A / E2 / [OBJ]`**
- **`2016 TP120` (59.64 AU tentative 5th-opposition 36.01 d track normal point, S/N 5.82):** **`A / E1 / [OBJ]`**
- **Four Subaru HSC COSMOS 2014 Two-Night Pairs (`HSC-COS14-01, 02, 03, 05`):** **`B / E2 / [POP]`** (individual new-object identities `B / E1 / [OBJ]` pending a third night)
- **Farfarout-Regime (`100-160 AU`, `i_orb <= 35.0 deg`) Observed `0/16` + Conditional Fixed-Efficiency Sensitivities (`< 7.51`, `< 13.58`, `< 687.80 deg^-2` at `i = 25.5, 26.2, 26.8`; idealized `1F1` roots `7.61, 13.95, 4363.95`; `735/2,000` zero-exposure bootstraps retained -> `p84 = inf`):** **`B / E2 / [NULL]`**

## Full Offline Reproduction (`24/24` Byte-Exact)

Because `inputs/pillar2_stamps.npz` (`97.09 MiB`) exceeds GitHub's single-file git recommendation, the complete sealed 26-file `bundle_p2_v4` archive is attached as `decam-subaru-hsc-extreme-tnos-farfarout-null-v1.0.0.tar.gz` in the **GitHub `v1.0.0` Release** and permanently archived on **Zenodo**. Extract the release tarball and run:

```bash
PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 SOURCE_DATE_EPOCH=0 python -B -W error::RuntimeWarning reproduce_all.py --check-manifest
```

See `REPORT.md`, `RED_TEAM_AUDIT.md`, `outputs/ades_decam_w84.psv` (unsubmitted archival draft), `outputs/ades_subaru_t09.psv` (unsubmitted archival draft), and `manifest.sha256` for full documentation and candid disclosures (including that archived `51x51` HSC diagnostic arrays match core `11x11` pixels while differing on outer pixels from Stage-2 bilinear support and Stage-1 normalized MAD weights, and that the 5 exploratory single-season `2024`-only `2023 PW4` rival orbits have fitted `e = 0.22-0.92`).

## License

Code and data released under **CC BY 4.0**.
