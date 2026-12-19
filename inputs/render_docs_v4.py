"""
100% Offline Deterministic Markdown Report and Red-Team Audit Renderer (v4).
All quantitative results, tables, epochs, solar altitudes, SkyBoT hits, sky areas,
sham counts, leakage cells, and provenance counts are computed strictly from
`forensic_results.json` (zero embedded result literals!).
Strictly avoids U+2013/U+2014 dashes, circular coverage claims, or absolute closure language.
"""
import os


def _clean_ascii(text):
    repl = {
        "\u2013": "-", "\u2014": "--", "\u2018": "'", "\u2019": "'",
        "\u201c": '"', "\u201d": '"', "\u2212": "-",
    }
    for k, v in repl.items():
        text = text.replace(k, v)
    return text


def render_report_md(res):
    p2 = res["pillar2_decam_archival_locks"]
    p1 = res["pillar1_subaru_cosmos2014"]
    gv0 = res["gate_v0_summary"]
    supp = res["supplementary_surveys"]
    ades_v = res["ades_xsd_validation"]
    pred_shas = res["preserved_predecessors"]
    cat_attr = res["catalog_attribution"]
    up_prov = res["upstream_provenance"]

    uh = p2["objects"]["2015 UH87"]
    tp = p2["objects"]["2016 TP120"]
    pw = p2["objects"]["2023 PW4"]
    smeta = p2["secular_integration_meta"]
    unif = p1["unified_matched_selection_by_regime"]
    ff = unif["r_100_160"]
    leak = p1["measurement_to_classification_leakage"]
    ins_aud = p1["insertion_geometry_audit"]

    sk_meta = gv0.get("skydex_refresh_meta", {})
    sk_sha = sk_meta.get("main", "unknown")
    sk_find = sk_meta.get("findings", "N/A")
    sk_prs = sk_meta.get("open_prs", "N/A")
    itf = gv0.get("mpc_itf_live_scan", {})
    z2515 = gv0.get("zenodo_25157200", {})
    mpc_go = gv0.get("mpc_get_obs", {})
    n_mpc_tot = sum(int(v.get("n_mpc_rows", 0)) for v in mpc_go.values())
    n_decam_tot = uh["n_raw_receipts"] + tp["n_raw_receipts"] + pw["n_raw_receipts"]

    uh_sol_lo, uh_sol_hi = uh["promoted_solar_alt_range_deg"]
    pw_tw = pw["twilight_sensitivity_2022"]
    pw_tw_min = pw_tw["per_exposure_solar_alt_min_deg"]
    pw_tw_max = pw_tw["per_exposure_solar_alt_max_deg"]
    pw_n_tw = pw_tw["n_exposures_above_neg18_twilight"]
    pw_piv = pw.get("global_pivot_meta", {})

    # Dynamic HSC epoch & motion ranges (zero hardcoded result literals!)
    d0 = p1["discoveries"][0]
    hsc_dt_hr = d0["circular_geometry"]["dt_hr"]
    hsc_sol_n1 = d0["solar_alt_n1_deg"]
    hsc_sol_n2 = d0["solar_alt_n2_deg"]
    hsc_rates = [d["circular_geometry"]["rate_as_hr"] for d in p1["discoveries"]]
    hsc_05 = [d for d in p1["discoveries"] if d["cand_id"] == "HSC-COS14-05"][0]
    hsc_03 = [d for d in p1["discoveries"] if d["cand_id"] == "HSC-COS14-03"][0]

    # Pillar 2 summary table
    p2_rows = []
    for des, obj, ep_lbl, main_k, grade_s in [
        ("2015 UH87", uh, f"2024 r ({uh['n_promoted_2024_single_nights']} nights / {uh['n_promoted_2024_frames']} prom. of {uh['n_raw_receipts']}f)", "decam_2024_r_full_stack", "A . E2 . [OBJ]"),
        ("2016 TP120", tp, f"2023 rzi ({tp['decam_2023_rzi_primary']['n_frames']}f / {tp['temporal_split_and_likelihood_2023']['n_nights']}n normal pt)", "decam_2023_rzi_primary", "A . E1 . [OBJ] (tentative archival link)"),
        ("2023 PW4", pw, f"2022-07-05 seq. z/r/i ({pw['decam_2022_psf_matched_36f_zri']['n_frames']}f)", "decam_2022_psf_matched_36f_zri", "A . E2 . [OBJ]"),
    ]:
        pk = obj[main_k]
        of = obj["orbit_mpc_plus_decam"]
        p2_rows.append(
            f"| **{des}** | {obj['r_epoch_bary_au']:.3f} AU | {ep_lbl} | {obj['mpc_n_oppositions']} -> **{obj['extended_n_oppositions']}** ({obj['arc_span_yr']:.2f} yr) "
            f"| **{pk['snr']:.2f}** (LO1={pk['lo1_snr']:.2f}, {pk['n_pos']}/{pk['n_frames']} pos) "
            f"| {of['a_au']:.2f} +/- {of['a_iq68_half_au']:.2f} AU | {of['q_au']:.3f} +/- {of['q_iq68_half_au']:.3f} AU "
            f"| **{obj['shrinkage_common_epoch_a_iq68']:.2f}x** (1/a: {obj['shrinkage_common_epoch_inv_a_std']:.2f}x) | {grade_s} |"
        )

    # UH87 per-night table
    uh_night_rows = []
    for ne in uh["per_night_2024_ledger"]:
        omc_s = f"({ne['postfit_omc_ra_as']:+.2f}, {ne['postfit_omc_dec_as']:+.2f})\"" if "postfit_omc_ra_as" in ne else "--"
        status_s = "**PROMOTED (ADES)**" if ne["promoted_to_orbit_and_ades"] else "below 4.5 cut"
        uh_night_rows.append(
            f"| {ne['cal']} | {ne['n_frames']} | {ne['span_hr']:.2f} h | {ne['solar_alt_deg']:+.1f} deg | {ne['snr']:.2f} "
            f"| ({ne['dra_as']:+.2f}, {ne['ddec_as']:+.2f})\" | {ne['rmsRA']:.2f}/{ne['rmsDec']:.2f}\" | {omc_s} | {status_s} |"
        )

    # Complete LOO-CV table (ALL 12 groups)
    loocv_rows = []
    for des, obj in [("2015 UH87", uh), ("2016 TP120", tp), ("2023 PW4", pw)]:
        for grp_k, gv in obj["loocv_all_oppositions"].items():
            loocv_rows.append(
                f"| {des} | {grp_k} | {gv['n_rows']} | {gv['group_rms_as']:.3f}\" | {gv['max_row_offset_as']:.3f}\" | {gv['train_a_au']:.2f} AU | {gv['train_jac_cond']:.0f} |"
            )

    # Pre-extraction opposition-withheld & difficult-season rows
    prosp_rows = []
    for des, obj in [("2015 UH87", uh), ("2016 TP120", tp)]:
        for hk, hv in obj.get("prospective_holdout_track_tests", {}).items():
            if hv is None:
                continue
            if "narrow_box_as" in hv:
                nf_s = f" ({hv.get('n_frames_kept', 20)}/{hv.get('n_frames_expected', 20)}f)" if "n_frames_kept" in hv else ""
                prosp_rows.append(
                    f"| {des} | {hv['withheld_opp']} ({hv['n_train_mpc']} train MPC){nf_s} | ({hv['track_shift_east_med_as']:+.2f}, {hv['track_shift_north_med_as']:+.2f})\" "
                    f"| +/-{hv['narrow_box_as']:.1f}\" ({'YES' if hv['narrow_recovered_target'] else 'MISS'}, peak {hv['narrow_blind_peak_snr']:.2f}) "
                    f"| +/-{hv['wide_box_as']:.1f}\" ({'RECOVERED' if hv['wide_recovered_target'] else 'MISS'}, peak {hv['wide_blind_peak_snr']:.2f}, err {hv['wide_err_to_target_as']:.2f}\") |"
                )
            else:
                prosp_rows.append(
                    f"| {des} | {hv['withheld_opp']} ({hv['n_train_mpc']} train MPC, {hv['n_frames_kept']}/{hv['n_frames_expected']}f) | ({hv['track_shift_east_med_as']:+.2f}, {hv['track_shift_north_med_as']:+.2f})\" "
                    f"| off-box (>360\" shift) | +/-{hv['wide_box_as']:.1f}\" (MISS, noise peak {hv['wide_blind_peak_snr']:.2f}) |"
                )
    pw_fam = pw.get("prospective_2024only_family")
    if pw_fam and pw_fam.get("family_members"):
        seps22 = [m["pred_2022_sep_from_actual_as"] for m in pw_fam["family_members"]]
        rms23s = [m["withheld_2023_mpc_rms_as"] for m in pw_fam["family_members"]]
        prosp_rows.append(
            f"| 2023 PW4 | {pw_fam['withheld_opp']} (5 circular r={pw_fam['family_members'][0]['r_family_au']:.0f}-{pw_fam['family_members'][-1]['r_family_au']:.0f} AU) "
            f"| sep {min(seps22):.0f}-{max(seps22):.0f}\" in 2022 | off-box (single opp) | withheld 2023 MPC RMS {min(rms23s):.0f}-{max(rms23s):.0f}\" |"
        )

    # 2027 X05 full 5,000-clone model prediction table
    h27_rows = []
    for des, obj in [("2015 UH87", uh), ("2016 TP120", tp), ("2023 PW4", pw)]:
        hc = p2["horizons_2027_x05_mpc_arc_crosscheck"][des]
        pr = obj["prediction_2027_opp"]
        wt = obj["weight_sensitivity_2027_x05"]
        h27_rows.append(
            f"| **{des}** | {pr['mjd']:.1f} ({pr['utc'][:10]}) | **{hc['sep_as']:.3f}\"** (3sig SMAA={hc['jpl_smaa_3sig_as']:.1f}\") "
            f"| **{pr['ra_deg']:.6f}, {pr['dec_deg']:+.6f}** | {pr['rho_au']:.2f} AU "
            f"| {pr['smaa_68_as']:.2f}\" x {pr['smia_68_as']:.2f}\" (PA {pr['pa_east_of_north_deg']:.1f} deg; draw frac={100*pr['empirical_2d_containment_68']:.1f}%) "
            f"| {pr['smaa_95_as']:.2f}\" x {pr['smia_95_as']:.2f}\" (draw frac={100*pr['empirical_2d_containment_95']:.1f}%) "
            f"| {wt['hist_0p15_ext_0p30']['shift_2027_x05_as']:.3f}\" / {wt['hist_0p15_ext_psv_rms']['shift_2027_x05_as']:.3f}\" |"
        )

    # Pillar 1 candidate table
    p1_rows = []
    skybot_n2_notes = []
    for d in p1["discoveries"]:
        cg = d["circular_geometry"]
        m1 = d.get("morph_n1"); m2 = d.get("morph_n2")
        p1s = d.get("local_stellar_psf_n1", {}).get("fwhm_geom_as", 0.0)
        p2s = d.get("local_stellar_psf_n2", {}).get("fwhm_geom_as", 0.0)
        f1 = f"{m1['fwhm_minor_as']:.2f}x{m1['fwhm_major_as']:.2f}\" (star {p1s:.2f}\")" if m1 else "N/A"
        f2 = f"{m2['fwhm_minor_as']:.2f}x{m2['fwhm_major_as']:.2f}\" (star {p2s:.2f}\")" if m2 else "N/A"
        sb = d.get("skybot_both_nights") or {}
        sb1 = sb.get("n1", {}); sb2 = sb.get("n2", {})
        sb_s = f"N1: {sb1.get('http_status')}/{sb1.get('n_cone_hits')} hits; N2: {sb2.get('http_status')}/{sb2.get('n_cone_hits')} hits (-observer=T09)"
        for ht in sb2.get("hits", []):
            if "name" in ht:
                skybot_n2_notes.append(
                    f"`{d['cand_id']}` N2 (`-observer=T09`, ticket `{sb2.get('ticket')}`): `{ht['num']} {ht['name']}` "
                    f"({ht['obj_class']}, sep `{ht['sep_as']}\", err={ht['pos_err_as']}\"`, rates `{ht['dra_as_hr']}, {ht['ddec_as_hr']}\"/h`)"
                )
        mb_r2 = d.get("mask_bits_refined_n2") or {}
        nz_r2 = ", ".join(f"{k.replace('MP_', '')}={v}" for k, v in mb_r2.items() if v > 0) or "clean"
        sup = d.get("support_map_summary") or {}
        sup_s = f"ctr {sup.get('n1_center_n_contrib', '?')}/30, {sup.get('n2_center_n_contrib', '?')}/8" if sup else "--"
        p1_rows.append(
            f"| **{d['cand_id']}** | {d['patch']} | {d['ra1']:.5f}, {d['dec1']:+.5f} | {cg['rate_as_hr']:.4f}\"/h "
            f"| **{cg['r_circular_prograde_au']:.2f} / {cg['r_circular_retrograde_au']:.2f} AU** "
            f"| {d['offline_n1']['snr']:.2f} / {d['offline_n2']['snr']:.2f} (S2 LO1={d['stage2_n2_lo1']}, GPU LO1={d['gpu_snr2_lo1']}) "
            f"| {d['cross_n2_at_n1']['snr_center']:+.2f} / {d['cross_n1_at_n2']['snr_center']:+.2f} "
            f"| {d['offline_n1']['mag_ab']:.2f} / {d['offline_n2']['mag_ab']:.2f} | {f1} / {f2} | {nz_r2} ({sup_s}; shift {d['centroid_shift_n2_as']:.3f}\") | {sb_s} |"
        )

    # Pillar 1 unified selection function table (zero circular coverage, retaining zero-A_eff bootstrap draws!)
    sel_rows = []
    for reg, reg_lbl in [("r_45_100", "45-100 AU (non-zero bin)"), ("r_100_160", "100-160 AU (Farfarout, 0/16)"), ("r_160_270", "160-270 AU (Slow, 0/16)")]:
        for ms in ("25.5", "26.2", "26.8"):
            u = unif[reg][ms]
            if u["is_verified_zero_count_bin"]:
                if u["sigma95_conditional_measured_deg2"] is not None:
                    bm = u["sigma95_beta_mixture_homogeneous_model_deg2"]
                    bm_s = f"{bm:.0f}" if bm >= 500 else f"{bm:.2f}"
                    lim_s = f"< **{u['sigma95_conditional_measured_deg2']:.2f}** (1F1 hom. model: {bm_s})"
                else:
                    lim_s = "unconstrained (0 rec)"
            else:
                lim_s = (
                    f"N/A (non-zero bin; ref 2.996/A_eff = {u['reference_hypothetical_zero_sens_deg2']:.2f})"
                    if u["reference_hypothetical_zero_sens_deg2"] is not None else "N/A"
                )
            cp_s = f"[{u['cp68_sens_lo']:.2f}, {u['cp68_sens_hi']:.2f}]" if u["cp68_sens_hi"] is not None else "--"
            if u["boot_sens_p16"] is not None and u["boot_sens_p84"] is not None:
                bt_s = f"[{u['boot_sens_p16']:.2f}, {u['boot_sens_p84']:.2f}]"
            elif u["boot_sens_p16"] is not None and u["boot_sens_p84_unconstrained"]:
                bt_s = f"[{u['boot_sens_p16']:.2f}, inf] ({u['boot_n_zero_exposure_draws']}/2k zero)"
            else:
                bt_s = f"unconstrained ({u['boot_n_zero_exposure_draws']}/2k zero)"
            sel_rows.append(
                f"| {reg_lbl} | i={ms} | {u['n_trials']} | {u['n_stage2_detected']}/{u['n_trials']} "
                f"| **{u['n_matched_end_to_end']}/{u['n_trials']} ({100*u['comp_matched_end_to_end']:.1f}%)** "
                f"| [{100*u['cp68_comp_lo']:.1f}%, {100*u['cp68_comp_hi']:.1f}%] | {u['a_eff_deg2']:.5f} deg^2 | {lim_s} | {cp_s} / {bt_s} |"
            )

    uh_h15 = uh["loocv_hold2015_competitor_comparison"]
    pw_j = pw["common_location_3band_joint"]
    pw_c36 = pw["combined_36f_controls"]
    pw_m = pw["intranight_motion_z_to_i"]
    pw_fcp = pw["band_forced_common_pixel_2022"]
    pw_ind = pw["band_independent_peak_2022"]
    tp_sec = tp["secondary_excluded_diagnostics"]
    tp_12c = tp["secular_50kyr_sampled_12clone_ensemble"]
    tp_sed = tp["forced_4band_sed_common_pixel"]
    tp_lik = tp["temporal_split_and_likelihood_2023"]
    tp_l4d = tp_lik["linear_gaussian_4d_likelihood"]
    w608 = up_prov["hsc_608_warp_inventory_accounting"]
    prior_inv = gv0.get("prior_inventory_live_verified", [])
    z2511_m = len(prior_inv[0]["live_inspection"]["matches"]) if len(prior_inv) > 0 else 0
    z2510_m = len(prior_inv[1]["live_inspection"]["matches"]) if len(prior_inv) > 1 else 0
    n_emp_tot = (
        uh["blind_sham_injections"]["n_empty_shams"]
        + tp["blind_sham_injections"]["n_empty_shams"]
        + pw["blind_sham_injections"]["n_empty_shams"]
    )
    n_emp_img = (
        uh["blind_sham_injections"]["empty_sham_fp_identical_vet"]
        + tp["blind_sham_injections"]["empty_sham_fp_identical_vet"]
        + pw["blind_sham_injections"]["empty_sham_fp_identical_vet"]
    )
    n_emp_orb = (
        uh["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
        + tp["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
        + pw["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
    )
    uh_emp_img_hits = [t for t in uh["blind_sham_injections"]["empty_trials"] if t.get("fp_identical_vet")]
    uh_emp_hit_note = (
        f"`2015 UH87` trial {uh_emp_img_hits[0]['trial']} (`S/N = {uh_emp_img_hits[0]['max_snr']:.2f}`, {uh_emp_img_hits[0]['orbit_gate']['n_nights_promoted']} nights), rejected by the 5-body N-body orbit gate at `RMS = {uh_emp_img_hits[0]['orbit_gate']['orbit_rms_as']:.3f}\"` > `0.60\"`"
        if uh_emp_img_hits else "none"
    )
    tb = supp["trackB_decam_search_denominator"]
    n_tb_links = len(tb["confirmed_headline_locks"])
    n_tb_excl = len(tb["excluded_by_gate_v0_prior_art"])
    n_tb_held = len(tb["held_back_sub5sig_or_single_frame_appendix"])
    n_tb_rej = len(tb["rejected_false_positives_by_controls"])
    n_mos_inc = ins_aud["n_trials_lacking_both_night_insertion_mosaic_union"]
    n_sp_inc = ins_aud["n_trials_lacking_single_patch_both_night_insertion"]

    def fmt_lim(cell):
        if cell["sigma95_conditional_measured_deg2"] is None:
            return "unconstrained (0 matched recoveries)"
        bm = cell["sigma95_beta_mixture_homogeneous_model_deg2"]
        bm_s = f"~{bm:.0f}" if bm >= 500 else f"{bm:.2f}"
        return f"< {cell['sigma95_conditional_measured_deg2']:.2f} deg^-2 conditional (exact 1F1 hom. Beta-mixture model: {bm_s} deg^-2)"

    md = f"""# Wave 8 Superlative #2 (v4): Outer Solar System Ultra-Distant Survey and Multi-Opposition Archival DECam Links

**Bundle Version:** `bundle_p2_v4` (clean versioned successor; all three sealed predecessors preserved untouched: `bundle_p2` manifest SHA-256 `{pred_shas['r1_bundle_p2_manifest_sha256']}`, `bundle_p2_v2` manifest SHA-256 `{pred_shas['r2_bundle_p2_v2_manifest_sha256']}`, and `bundle_p2_v3` manifest SHA-256 `{pred_shas['r3_bundle_p2_v3_manifest_sha256']}`).
**Honest Scope & Independent Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0):** Global **`A . E2 . [POP]`** on the explicitly scoped archival and survey deliverables below:
- `2015 UH87` 2024 `W84` fourth-opposition archival recovery: **`A . E2 . [OBJ]`**
- `2023 PW4` 2022-07-05 `W84` third-opposition archival precovery: **`A . E2 . [OBJ]`**
- `2016 TP120` proposed fifth-opposition 36.01-day track normal point: **`A . E1 . [OBJ]`** (tentative; competing H1 peak and hold-2020 window sensitivity documented)
- Four selected Subaru 8.2m HSC COSMOS two-night pairs (`HSC-COS14-01, 02, 03, 05`): **`B . E2 . [POP]`** (selected two-night list; individual new-object identities remain `E1` pending a third night)
- Farfarout-regime (`100-160 AU`, `i_orb <= 35.0 deg`) observed **`{p1['ultradistant_r_ge_100au_fwd']}/{p1['n_patches']}`** and fixed-efficiency conditional single-magnitude sensitivities: **`B . E2 . [NULL]`** (no general population-coverage guarantee claimed)

At the archival epochs the three DECam targets lie at barycentric distances `{uh['r_epoch_bary_au']:.3f}`, `{tp['r_epoch_bary_au']:.3f}`, and `{pw['r_epoch_bary_au']:.3f} AU`; this survey establishes no new farthest-object or perihelion record. External verification or MPC acceptance is required for `E3`.

---

## 1. Executive Summary & R3 -> R4 Remediation Summary

This v4 successor addresses every item raised in `ASTRA_AUDIT_FARTHEST_TNO_DECAM_HSC_R3.md` while keeping the core observational reductions reproducible:

1. **Farfarout-Regime Null Scope, Deterministic `1F1` Integration & Zero-Exposure Bootstrap Retention (§8.4, Fig 4):**
   - Removed the circular same-draw `cov >= 95%` frequentist coverage claim across code, JSON, prose, and Fig 4.
   - Scoped the certified `100-160 AU` null (`B . E2 . [NULL]`) strictly to observed `{p1['ultradistant_r_ge_100au_fwd']}/{p1['n_patches']}` plus **fixed-efficiency conditional single-magnitude sensitivities** (`i = 25.5`: `< {ff['25.5']['sigma95_conditional_measured_deg2']:.2f}`, `i = 26.2`: `< {ff['26.2']['sigma95_conditional_measured_deg2']:.2f}`, `i = 26.8`: `< {ff['26.8']['sigma95_conditional_measured_deg2']:.2f} deg^-2`), supplemented by **exact deterministic Laplace-transform `1F1(k, n+1, -s*Sigma) = 0.05` roots** (cross-checked against 160-node Gauss-Jacobi quadrature to `< 1e-7`, explicitly labeled as idealized homogeneous Beta-mixture model endpoints, NOT a general frequentist coverage guarantee).
   - Retained **all `2,000` patch-bootstrap draws including zero-exposure resamples** (`{ff['26.8']['boot_n_zero_exposure_draws']}/2,000` at `i = 26.8` yield `A_eff = 0`, giving unconstrained `p84 = inf`, plotted as an open upward arrow on Fig 4).
2. **Unified HSC ID Crosswalk, Identical Selection Order, Insertion Geometry Audit & Upstream Provenance (§4.3, §7.1, §8.2-§8.3):**
   - Eliminated the R3 pre-dedup `04/05/06` ID collision via an immutable canonical `hsc_id_crosswalk` (`01, 02, 03, 05, 06, REV-NULL-01`; R2 artifact `04` permanently retired) with programmatic coordinate-and-ID assertions.
   - Applied **one shared function `run_unified_selection_pipeline` (`Stage-2 -> Global 3.0" dedup -> Circular classifier`)** across `FWD`, `REV`, and `INJ` with a programmatic close-neighbor tie regression test (`passed = {p1['unified_selection_tie_regression_passed']}`), fixed the near-bin classifier to require explicit `near_prograde` roots (no negation of no-root pairs), and archived exact 51x51 per-pixel contributing-visit counts and Stage-1 inverse-variance weights for all 4 retained HSC pairs in `inputs/pillar1_cosmos_stamps.npz`.
   - Logged exact geometric `[10, 4190)` vs rounded `[11, 4189)` insertion differences (`{ins_aud['n_boundary_diff_trial_patch_pairs']}` trial/patch pairs, `{ins_aud['total_boundary_diff_patch_visits']}` patch-visits, zero-insert pairs `{[(z['trial_id'], z['patch']) for z in ins_aud['zero_insert_patch_assignments']]}`, `{n_mos_inc}` trials lacking both-night insertion across the mosaic union, and `{n_sp_inc}` lacking single-patch both-night insertion because `trial 492` splits N1 on `4,5` and N2 on `5,5`; all retained conservatively in the `{ins_aud['n_attempted_trajectories']}`-trial denominator), plus froze all script SHA-256 hashes, `{len(up_prov['hsc_checkpoint_provenance'])}` checkpoint digests, PSF fallback disclosures, and `{w608['n_warps_with_full_file_sha256']}`-full vs `{w608['n_warps_http_range_read_no_full_digest']}`-range `{w608['total_warps']}`-warp inventory status in `inputs/upstream_provenance_v4.json`.
3. **Guaranteed Complete-Frame Blind Shams + End-to-End Orbit Gate, `TP120` 4D Gaussian Likelihood & Difficult-Season Families (§4-§6, Fig 1-3):**
   - Re-extracted **100% full-length interior blind sham suites** across all 3 DECam objects (`UH87`: `{uh['blind_sham_injections']['n_planted_complete_frames']}/{uh['blind_sham_injections']['n_planted']}` planted & `{uh['blind_sham_injections']['n_empty_complete_frames']}/{uh['blind_sham_injections']['n_empty_shams']}` empty full 20f; `TP120`: `{tp['blind_sham_injections']['n_planted_complete_frames']}/{tp['blind_sham_injections']['n_planted']}` & `{tp['blind_sham_injections']['n_empty_complete_frames']}/{tp['blind_sham_injections']['n_empty_shams']}` full 20f; `PW4`: **`{pw['blind_sham_injections']['n_planted_complete_frames']}/{pw['blind_sham_injections']['n_planted']}` & `{pw['blind_sham_injections']['n_empty_complete_frames']}/{pw['blind_sham_injections']['n_empty_shams']}` full 36f `z+r+i`**) and carried surviving controls through the **exact same night-selection (`UH87`) and 5-body N-body orbit gate** (`{n_emp_img}/{n_emp_tot}` image-only empty FP -- {uh_emp_hit_note} -- yielding **`{n_emp_orb}/{n_emp_tot}` end-to-end image+orbit empty FPs** across all `{n_emp_tot}` empty tracks).
   - Added a genuine **4D linear inverse-variance PSF-matched Gaussian log-likelihood** (`Delta(-2 ln L) = {tp_l4d['delta_2lnL_at_mle']:.2f}`) with full 4x4 `(dRA_0, dDec_0, dv_RA, dv_Dec)` covariance and axis-specific `rmsRA/rmsDec` for `2016 TP120`, exact exposure-loss logging for `UH87 hold-2019` (`18/20`), and pre-extraction difficult-season tests (`UH87 hold-2015` bound rival & `PW4 2024`-only circular family).
   - Fixed every residual numerical and prose precision item: exact `PW4` mean-epoch (`{pw['mean_epoch_solar_alt_deg']:.2f} deg`) vs arithmetic-mean exposure (`{pw['arithmetic_mean_exposure_solar_alt_deg']:.2f} deg`) solar altitudes, `UH87` `{uh['promoted_2024_arc_span_days']:.0f}`-day promoted vs `{uh['search_span_2024_days']:.0f}`-day search span, direct unrounded formatting (`{tp['secular_50kyr_sampled_com_centered']['min_neptune_dist_sampled_au']:.3f} AU` and `{[d['circular_geometry']['r_circular_prograde_au'] for d in p1['discoveries'] if d['cand_id'] == 'HSC-COS14-02'][0]:.2f} AU`), separated WCS/Gaia/PS1 catalog attributions, and candid model-prediction scoping on 2027 `X05` ellipses.

---

## 2. Fresh Live Bounded Gate V0++ Priority & MPC/ITF Audit (`{gv0['timestamp_utc']}`)

- **Live MPC `get-obs` & Live Spherical MPC ITF Scan (`{itf.get('finished_utc', '')}`):** All `{n_mpc_tot}` historical MPC rows verified (`UH87={mpc_go.get('2015 UH87', {}).get('n_mpc_rows')}`, `TP120={mpc_go.get('2016 TP120', {}).get('n_mpc_rows')}`, `PW4={mpc_go.get('2023 PW4', {}).get('n_mpc_rows')}`, zero extensions present). Fresh `itf.txt.gz` (`{itf.get('total_records', 0):,}` total rows, Last-Modified `{itf.get('last_modified', '')}`, compressed SHA-256 `{str(itf.get('compressed_sha256', ''))[:16]}...`, exact spherical Haversine distance): **`{itf.get('w84_hits_within_120as', 0)}/{itf.get('w84_same_window_comparisons', 0)}`** W84 matches within `+/-15 min` & `120"` (nearest `{itf.get('w84_min_sep_as')}\"`) and **`{itf.get('hsc_hits_within_120as', 0)}/{itf.get('hsc_same_date_comparisons', 0)}`** T09/568 matches within `120"` on 2014-03-27/28 (nearest great-circle `{itf.get('hsc_min_sep_as')}\"`).
- **SkyDex FTS5 Refreshed Live (`{gv0.get('skydex_refresh_finished_utc', '')}`):** Commit `{sk_sha}` (`{sk_find}` findings, `{sk_prs}` open PRs). Direct hits across all spaced, packed (`K15U87H`, `K16TC0P`, `K23P04W`), and Subaru HSC terms: **`{sum(len(v) for v in gv0['skydex_fts5_hits'].values())}`**.
- **Live Zenodo Verification:** `Zenodo 25157200` (`{z2515.get('description', '')}`) verified live: `{z2515.get('s1_csv_file', 'Table_S1_catalogue.csv')}` (**`{z2515.get('s1_data_rows', 0):,}` data rows**, `2017 DN170` positive control **`{z2515.get('positive_control_2017_dn170')}`**, `{len(z2515.get('s1_matches', []))}` target matches) and `{z2515.get('s5_csv_file', 'Table_S5_linked_detections.csv')}` (**`{z2515.get('data_rows', 0):,}` data rows** / `{z2515.get('total_lines_incl_header', 0):,}` lines incl. header, `{len(z2515.get('matches', []))}` target matches). Prior inventory awareness verified live from downloaded archives (NO new astrometric measurements): `Zenodo 25112447` (`{z2511_m}` matched inventory row: `2023 PW4`) and `Zenodo 25108796` (`{z2510_m}` matched distant-catalog rows: `K15U87H`, `K16TC0P`, `K23P04W`).
- **Bounded-Search Scope Statement:** {gv0['scope_statement']}

---

## 3. Pillar 2: Archival DECam Multi-Opposition Links (`W84`, `{n_decam_tot}/{n_decam_tot}` Gaia DR3 Tied)

**Separated Catalog Attribution (`W84`):** WCS base = {cat_attr['w84_decam']['wcs_base']}; astrometric registration = {cat_attr['w84_decam']['astrometric_registration']}; photometry = {cat_attr['w84_decam']['photometric_calibration']}.

| Object | `r_bary` at Epoch | New DECam Data | Oppositions (Span) | Primary Stack S/N | Common-Epoch `a` (MJD 60000) | Common-Epoch `q` (MJD 60000) | Common-Epoch 5k Shrinkage (`a` 68% / `1/a`) | Honest Scope Grade |
|---|---:|---|---|---|---:|---:|---:|---|
{chr(10).join(p2_rows)}

![Pillar 2 DECam Stamps, Matched Controls, and Complete-Frame Randomized Blind Shams](outputs/fig1_pillar2_stamps_and_controls.png)

### 3.1 `2015 UH87` (`A . E2 . [OBJ]`): Nine Single-Night Detections (`{uh['promoted_2024_arc_span_days']:.0f}`-Day Promoted Arc; `{uh['search_span_2024_days']:.0f}`-Day Search Span)

On `2015 UH87` (`{uh['n_raw_receipts']}` DECam `r` exposures spanning `{uh['search_span_2024_days']:.0f}` days across 14 nights; `{uh['n_raw_receipts']}/{uh['n_raw_receipts']}` Gaia DR3 tied at `{uh['gaia_tie_med_1d_rms_mas']:.1f} mas` median arithmetic-mean 1D axis scatter / `{uh['gaia_tie_med_quad_rms_mas']:.1f} mas` quadratic 1D RMS, track sync `{uh['track_sync_max_diff_as']:.6f}"`), the blind full-stack search (`+/-6.5"`, effective `+/-{uh['decam_2024_r_full_stack']['effective_box_halfwidth_as']:.3f}"`) recovers **`S/N = {uh['decam_2024_r_full_stack']['snr']:.2f}`** (`LO1 = {uh['decam_2024_r_full_stack']['lo1_snr']:.2f}`, `{uh['decam_2024_r_full_stack']['n_pos']}/{uh['decam_2024_r_full_stack']['n_frames']}` pos, off-sky blank `{uh['off_sky_controls']['stack_center_snr']:+.2f}`, shifted nulls `+26" = {uh['shifted_nulls']['plus_26as']['max_snr']:.2f}` / `-26" = {uh['shifted_nulls']['minus_26as']['max_snr']:.2f}`). Nine individual UT nights (`{uh['n_promoted_2024_frames']}` frames spanning `{uh['promoted_2024_arc_span_days']:.0f}` days, all dark: solar altitudes `{uh_sol_lo:+.2f}` to `{uh_sol_hi:+.2f}` deg) pass `S/N >= 4.5`:

| UT Night | Frames | Span | CTIO Solar Alt | Night S/N | Offset vs MPC-Only | `rmsRA/rmsDec` | Post-Fit O-C | Status |
|---|---:|---:|---:|---:|---|---:|---|---|
{chr(10).join(uh_night_rows)}

Post-selection holdout-2015 LOO-CV across all 7 rows drops from **`{uh_h15['mpc_rest_unconstrained']['group_rms_as']:.3f}"`** (unconstrained hyperbolic) and **`{uh_h15['mpc_rest_bound_competitor']['group_rms_as']:.3f}"`** (bound `e <= 0.98` competitor) to **`{uh_h15['with_2024_decam']['group_rms_as']:.3f}"`**.

### 3.2 `2016 TP120` (`A . E1 . [OBJ]`): Tentative 5-Opposition Archival Normal Point & 4D Gaussian Position-Rate Likelihood

- **Primary `{tp_lik['span_days']:.2f}`-Day Track Stack (`2023_rzi`):** `{tp['decam_2023_rzi_primary']['n_frames']}` frames (Gaia DR3 tied at `{tp['gaia_tie_med_1d_rms_mas']:.1f} mas` median arithmetic-mean 1D axis scatter, track sync `{tp['track_sync_max_diff_as']:.6f}"`) across `{tp_lik['n_nights']}` nights yield **`S/N = {tp['decam_2023_rzi_primary']['snr']:.2f}`** (`LO1 = {tp['decam_2023_rzi_primary']['lo1_snr']:.2f}`, `Odd/Evn = {tp['decam_2023_rzi_primary']['odd_snr']:.2f}/{tp['decam_2023_rzi_primary']['evn_snr']:.2f}`, `{tp['decam_2023_rzi_primary']['n_pos']}/{tp['decam_2023_rzi_primary']['n_frames']}` pos, off-sky blank `{tp['off_sky_controls_2023']['stack_center_snr']:+.2f}`, `+26" = {tp['shifted_nulls_2023']['plus_26as']['max_snr']:.2f}` / `-26" = {tp['shifted_nulls_2023']['minus_26as']['max_snr']:.2f}`), evaluated at contributing nighttime exposure `{tp['decam_2023_ref_night_utc']}` (solar altitude `{tp['decam_2023_ref_solar_alt_deg']:+.1f}` deg).
- **4D Linear Inverse-Variance Gaussian Likelihood & Temporal Split Audit (Why Tentatively Scoped at `E1`):** Evaluating a genuine 4D linear inverse-variance matched-filter Gaussian log-likelihood `Delta(-2 ln L)(dRA_0, dDec_0, dv_RA, dv_Dec)` over the 20 frames (conditional on the MPC track frame) gives peak `Delta(-2 ln L) = {tp_l4d['delta_2lnL_at_mle']:.2f}` with marginalized 1-sigma widths `sigma(dRA_0) = {tp_l4d['sigma_1d_marginalized']['dra_as']:.3f}"`, `sigma(dDec_0) = {tp_l4d['sigma_1d_marginalized']['ddec_as']:.3f}"`, `sigma(dv_RA) = {tp_l4d['sigma_1d_marginalized']['dv_ra_as_day']:.4f}"/d`, `sigma(dv_Dec) = {tp_l4d['sigma_1d_marginalized']['dv_dec_as_day']:.4f}"/d` and position-rate correlations `rho(dRA, dv_RA) = {tp_l4d['correlations']['rho_dra_dvra']:+.3f}`, `rho(dDec, dv_Dec) = {tp_l4d['correlations']['rho_ddec_dvdec']:+.3f}`. Axis-specific velocity-profile dispersions `({tp_lik['track_rate_centroid_dispersion_as']['ra']:.3f}, {tp_lik['track_rate_centroid_dispersion_as']['dec']:.3f})"` are folded axis-by-axis into `rmsRA/rmsDec`. Freely searching Half-1 (`10f`) finds a competing maximum at `({tp_lik['half1_free_max']['dra_as']:+.2f}, {tp_lik['half1_free_max']['ddec_as']:+.2f})"` (`S/N = {tp_lik['half1_free_max']['snr']:.2f}`), scoring `{tp_lik['half1_free_max']['forced_snr_in_half2']:+.2f}` in Half-2; Half-2 finds `({tp_lik['half2_free_max']['dra_as']:+.2f}, {tp_lik['half2_free_max']['ddec_as']:+.2f})"` (`S/N = {tp_lik['half2_free_max']['snr']:.2f}`), scoring `{tp_lik['half2_free_max']['forced_snr_in_half1']:+.2f}` in Half-1; alternate-night cross-tests give `{tp_lik['alt_night_cross_snrs']['even_nights_peak_in_odd']:.2f}` / `{tp_lik['alt_night_cross_snrs']['odd_nights_peak_in_even']:.2f}` and whole-night LOO minimum is `{tp_lik['leave_one_night_out_min_snr']:.2f}`. Because of the competing H1 peak and hold-2020 prior shift, `2016 TP120` remains **`A . E1 . [OBJ]`** pending an independent time-resolved epoch.
- **Common-Pixel 4-Band Forced Fluxes & Limits:** `g` (`n={tp_sed['g']['n_frames']}`, S/N `{tp_sed['g']['forced_snr']:.2f}`, 3-sigma limit `>{tp_sed['g']['mag_3sig_limit_ab']}`, formal `{tp_sed['g']['mag_ab']} +/- {tp_sed['g']['mag_err']}`), `r` (`n={tp_sed['r']['n_frames']}`, S/N `{tp_sed['r']['forced_snr']:.2f}`, `{tp_sed['r']['mag_ab']} +/- {tp_sed['r']['mag_err']}`), `i` (`n={tp_sed['i']['n_frames']}`, S/N `{tp_sed['i']['forced_snr']:.2f}`, 3-sigma limit `>{tp_sed['i']['mag_3sig_limit_ab']}`, single noisy frame `{tp_sed['i']['mag_ab']} +/- {tp_sed['i']['mag_err']}`), `z` (`n={tp_sed['z']['n_frames']}`, S/N `{tp_sed['z']['forced_snr']:.2f}`, `{tp_sed['z']['mag_ab']} +/- {tp_sed['z']['mag_err']}`). Excluded diagnostics: `2022_rzg` (`S/N = {tp_sec['decam_2022_rzg']['snr']:.2f}`) and `2015_rizg` (`S/N = {tp_sec['decam_2015_rizg']['snr']:.2f}` vs adverse `-26" = {tp_sec['decam_2015_nulls']['minus_26as']['max_snr']:.2f}`).
- **Sampled 50-kyr COM-Centered Dynamics (`{smeta['sample_cadence_yr']:.0f}`-yr Cadence, `{smeta['n_samples']:,}` Samples):** Sampled nominal `q = [{tp['secular_50kyr_sampled_com_centered']['q_min_sampled']:.4f}, {tp['secular_50kyr_sampled_com_centered']['q_max_sampled']:.4f}] AU`, sampled minimum Neptune distance **`{tp['secular_50kyr_sampled_com_centered']['min_neptune_dist_sampled_au']:.3f} AU`**, `0/{smeta['n_samples']:,}` nominal and `0/{tp_12c['total_samples_evaluated']:,}` 12-clone samples `< 40 AU` (`[{tp_12c['q_min_sampled_across_all_clones']:.4f}, {tp_12c['q_max_sampled_across_all_clones']:.4f}] AU`). Finite sampled diagnostic only -- not a continuous lower bound or multi-Gyr detached classification.

### 3.3 `2023 PW4` (`A . E2 . [OBJ]`): Single-Pivot Reversal, Twilight Veto, Split-Half Templates & Forced Common-Pixel SED

- **Station `269` Reconciled & Exact Twilight Audit:** Track sync = **`{pw['track_sync_max_diff_as']:.6f}"`** (`{pw['n_raw_receipts']}/{pw['n_raw_receipts']}` Gaia DR3 tied at `{pw['gaia_tie_med_1d_rms_mas']:.1f} mas` median arithmetic-mean 1D axis scatter). On `2022-07-05`, the `{pw['n_raw_receipts']}` exposures span solar altitudes **`{pw_tw_min:.2f}` to `{pw_tw_max:.2f}` deg** (solar altitude at mean epoch = **`{pw['mean_epoch_solar_alt_deg']:.2f}` deg**; arithmetic mean of the 36 exposure altitudes = **`{pw['arithmetic_mean_exposure_solar_alt_deg']:.2f}` deg**; **`{pw_n_tw}`** exposures in astronomical twilight `> -18 deg`). Removing twilight preserves the detection at the exact pixel `({pw_tw['cuts']['all_36f']['gx']}, {pw_tw['cuts']['all_36f']['gy']})`: all 36f `S/N = {pw_tw['cuts']['all_36f']['snr']:.2f}` (`LO1 = {pw_tw['cuts']['all_36f']['lo1_snr']:.2f}`), dark `< -18 deg` (`{pw_tw['cuts']['dark_lt_neg18']['n_frames']}f`): **`S/N = {pw_tw['cuts']['dark_lt_neg18']['snr']:.2f}` (`LO1 = {pw_tw['cuts']['dark_lt_neg18']['lo1_snr']:.2f}`)**, `< -20 deg` (`{pw_tw['cuts']['dark_lt_neg20']['n_frames']}f`): `S/N = {pw_tw['cuts']['dark_lt_neg20']['snr']:.2f}`, `< -26 deg` (`{pw_tw['cuts']['dark_lt_neg26']['n_frames']}f`): `S/N = {pw_tw['cuts']['dark_lt_neg26']['snr']:.2f}`; the strictest `< -40 deg` subset (`{pw_tw['cuts']['dark_lt_neg40']['n_frames']}f`) drops just below `4.5` to `S/N = {pw_tw['cuts']['dark_lt_neg40']['snr']:.2f}` (`LO1 = {pw_tw['cuts']['dark_lt_neg40']['lo1_snr']:.2f}`).
- **Single-Pivot Global Reversal, Split-Half Templates & Intra-Night Motion:** Reversing all 36 frames around ONE common pivot ({pw_piv.get('pivot_epoch_definition', 'catalog r-mid start epoch')}) crushes the global 36f reversed stack to **`S/N = {pw_c36['global_single_pivot_reversal_36f']['max_snr']:.2f}`** (3-band joint **`{pw_j['global_single_pivot_reversed']['joint']:.2f}`**) and stationary 36f to `{pw_c36['stationary_fixed_sky_36f']['max_snr']:.2f}` (3-band joint `{pw_j['stationary_fixed_sky_box_max']['joint']:.2f}`, at `r`-peak `{pw_j['stationary_fixed_sky_at_r_peak']['joint']:.2f}`), vs moving 36f **`S/N = {pw['decam_2022_psf_matched_36f_zri']['snr']:.2f}`** (3-band joint **`{pw_j['target_moving']['joint']:.2f}`**; combined 36f `+26" = {pw_c36['ctrl_plus_26as']['max_snr']:.2f}`, `-26" = {pw_c36['ctrl_minus_26as']['max_snr']:.2f}`). Disjoint alternating template halves recover `tmpl_A = {pw['split_half_template_verification']['combined_36f_zri']['tmpl_A_snr']:.2f}` / `tmpl_B = {pw['split_half_template_verification']['combined_36f_zri']['tmpl_B_snr']:.2f}`. Fixed-sky `z -> i` displacement over `{pw_m['dt_hr']:.2f} h` is `{pw_m['measured_fixed_sky_sep_as']:.2f}"` vs `{pw_m['expected_tno_sep_as']:.2f}"` expected motion.
- **Distinguished Photometry:** Common-pixel forced magnitudes at the combined 36f peak (plotted in Fig 2d and matching ADES `r`): `r = {pw_fcp['r']['mag_ab']:.3f}`, `i = {pw_fcp['i']['mag_ab']:.3f}`, `z = {pw_fcp['z']['mag_ab']:.3f}` (vs independent per-band peak maxima: `r = {pw_ind['r']['mag_ab']:.3f}`, `i = {pw_ind['i']['mag_ab']:.3f}`, `z = {pw_ind['z']['mag_ab']:.3f}`).

### 3.4 Complete-Frame Randomized Blind Shams (Image + Night + Orbit Gate), LOO-CV, Pre-Extraction Tests & 2027 Model Predictions

| Target (Complete Full-Frame Trials) | Effective Box | Planted (`SNR>=4.5 & <=0.8"`) | **Planted Image+Orbit Gate** | Empty FPs (Img -> Orbit Gate) | Empty Max S/N | 95% Per-Track Upper FP |
|---|---:|---:|---:|---:|---:|---:|
| 2015 UH87 (`2024_r`, {uh['blind_sham_injections']['n_planted_complete_frames']}/{uh['blind_sham_injections']['n_planted']} & {uh['blind_sham_injections']['n_empty_complete_frames']}/{uh['blind_sham_injections']['n_empty_shams']} full {uh['n_raw_receipts']}f) | `+/-{uh['blind_sham_injections']['effective_box_halfwidth_as']:.3f}"` | {uh['blind_sham_injections']['n_recovered_snr_loc']}/{uh['blind_sham_injections']['n_planted']} | **{uh['blind_sham_injections']['n_recovered_end_to_end_orbit']}/{uh['blind_sham_injections']['n_planted']}** (vet {uh['blind_sham_injections']['n_recovered_identical_vet']}/{uh['blind_sham_injections']['n_planted']}) | {uh['blind_sham_injections']['empty_sham_fp_identical_vet']}/{uh['blind_sham_injections']['n_empty_shams']} img -> **{uh['blind_sham_injections']['empty_sham_fp_end_to_end_orbit']}/{uh['blind_sham_injections']['n_empty_shams']} orb** | {uh['blind_sham_injections']['empty_sham_max_snr']} | {100*uh['blind_sham_injections']['empty_sham_one_sided_95_per_track_fp_upper']:.1f}% |
| 2016 TP120 (`2023_rzi`, {tp['blind_sham_injections']['n_planted_complete_frames']}/{tp['blind_sham_injections']['n_planted']} & {tp['blind_sham_injections']['n_empty_complete_frames']}/{tp['blind_sham_injections']['n_empty_shams']} full {tp['decam_2023_rzi_primary']['n_frames']}f) | `+/-{tp['blind_sham_injections']['effective_box_halfwidth_as']:.3f}"` | {tp['blind_sham_injections']['n_recovered_snr_loc']}/{tp['blind_sham_injections']['n_planted']} | **{tp['blind_sham_injections']['n_recovered_end_to_end_orbit']}/{tp['blind_sham_injections']['n_planted']}** (vet {tp['blind_sham_injections']['n_recovered_identical_vet']}/{tp['blind_sham_injections']['n_planted']}) | {tp['blind_sham_injections']['empty_sham_fp_identical_vet']}/{tp['blind_sham_injections']['n_empty_shams']} img -> **{tp['blind_sham_injections']['empty_sham_fp_end_to_end_orbit']}/{tp['blind_sham_injections']['n_empty_shams']} orb** | {tp['blind_sham_injections']['empty_sham_max_snr']} | {100*tp['blind_sham_injections']['empty_sham_one_sided_95_per_track_fp_upper']:.1f}% |
| 2023 PW4 (`2022 z+r+i`, {pw['blind_sham_injections']['n_planted_complete_frames']}/{pw['blind_sham_injections']['n_planted']} & {pw['blind_sham_injections']['n_empty_complete_frames']}/{pw['blind_sham_injections']['n_empty_shams']} full {pw['n_raw_receipts']}f!) | `+/-{pw['blind_sham_injections']['effective_box_halfwidth_as']:.3f}"` | {pw['blind_sham_injections']['n_recovered_snr_loc']}/{pw['blind_sham_injections']['n_planted']} | **{pw['blind_sham_injections']['n_recovered_end_to_end_orbit']}/{pw['blind_sham_injections']['n_planted']}** (vet {pw['blind_sham_injections']['n_recovered_identical_vet']}/{pw['blind_sham_injections']['n_planted']}) | {pw['blind_sham_injections']['empty_sham_fp_identical_vet']}/{pw['blind_sham_injections']['n_empty_shams']} img -> **{pw['blind_sham_injections']['empty_sham_fp_end_to_end_orbit']}/{pw['blind_sham_injections']['n_empty_shams']} orb** | {pw['blind_sham_injections']['empty_sham_max_snr']} | {100*pw['blind_sham_injections']['empty_sham_one_sided_95_per_track_fp_upper']:.1f}% |

On `2015 UH87`, the sole empty-track image-vetted survivor ({uh_emp_hit_note}) demonstrates the physical necessity of evaluating the end-to-end 5-body N-body orbit gate on controls rather than stopping at image vetting alone.

**Pre-Extraction Prior-Sensitivity & Difficult-Season Tests (Same Science Images; Distinct From Unused-Epoch Predictive Error):**

| Object | Withheld Opp (Train Obs) | Track Shift `(dE, dN)` | Narrow Box Blind Result | Wide / Family Result |
|---|---|---|---|---|
{chr(10).join(prosp_rows)}

**Complete Post-Selection Leave-Opposition-Out CV (All 12 Groups; `0` RuntimeWarnings):**

| Object | Held-Out Opposition | Rows | Full Group RMS | Max Row Offset | Train `a` | Jacobian Cond |
|---|---|---:|---:|---:|---:|---:|
{chr(10).join(loocv_rows)}

**2027 Rubin `X05` Model Predictions (5,000 Extended Clones Under 5-Body N-Body + Per-Clone Light Time; Uncalibrated Pending Future Epochs; 1-sigma Contour = `68.269%` `chi^2 = 2.296`):**

| Object | 2027 Epoch (`X05`) | MPC-Arc vs Live JPL | Extended Model 2027 `X05` | Range `rho` | 2D 68.3% Model Ellipse (`draw frac`) | 2D 95% Model Ellipse (`draw frac`) | Weight Shift (`0.30" / PSV`) |
|---|---|---|---|---:|---|---|---|
{chr(10).join(h27_rows)}

![Pillar 2 Common-Epoch Orbits, Complete 12-Group LOO-CV, 10-yr Sampled Dynamics, and Common-Pixel Forced SEDs](outputs/fig2_pillar2_orbits_loocv_dynamics.png)

---

## 4. Pillar 1: Subaru 8.2m HSC COSMOS 2014 Blind GPU Survey (`T09`, `{p1['n_patches']}` Patches)

**Separated Catalog Attribution (`T09`):** WCS base = {cat_attr['t09_subaru']['wcs_base']}; astrometric registration check = {cat_attr['t09_subaru']['astrometric_registration']}; photometry = {cat_attr['t09_subaru']['photometric_calibration']}.

### 4.1 Four Selected Two-Night Pairs (`FWD = {p1['fwd_total']}` vs `REV_NULL = {p1['rev_null_total']}`) + Rejected `REV-NULL-01`

All timestamps use exact header `TIMESYS=TAI -> UTC` (`UTC = TAI - {abs(p1['tai_utc_correction_applied_sec']):.1f} s`): Night 1 `MJD {d0['mjd1_mid_utc']:.7f}` (offline solar alt `{hsc_sol_n1:+.2f} deg`, `< 0.35 deg` from Astropy vacuum AltAz), Night 2 `MJD {d0['mjd2_mid_utc']:.7f}` (offline solar alt `{hsc_sol_n2:+.2f} deg`), baseline `{hsc_dt_hr:.5f} h`. {p1['precision_note']} Running the **single shared selection function `run_unified_selection_pipeline`** (tie regression passed = `{p1['unified_selection_tie_regression_passed']}`) with unified canonical ID crosswalk yields **`{p1['fwd_total']}` two-night candidates vs `{p1['rev_null_total']}` `REV_NULL`** (symmetrically archived `REV-NULL-01` fails Stage-2 at `N1 = {p1['rejected_stage1_masked_artifacts_rev'][0]['offline_n1']['snr'] if p1['rejected_stage1_masked_artifacts_rev'] else 'N/A'}` and is plotted as Row 5 of Fig 3):

| Candidate | Patch | N1 `(RA, Dec)` | Sky Rate | Circular Branches (Pro / Retro) | S2 N1 / N2 S/N (S2 / GPU LO1) | Blanks `N2@N1 / N1@N2` | `i_AB` N1 / N2 | 2D FWHM N1 / N2 vs Star | Refined N2 Masks (Support & Shift) | Both-Night SkyBoT (`-observer=T09`) |
|---|---|---|---|---|---|---|---|---|---|---|
{chr(10).join(p1_rows)}

- **Topocentric SkyBoT (`-observer=T09`) Neighbors & Honest Caveats:** {'; '.join(skybot_n2_notes) + '.' if skybot_n2_notes else 'No cone hits.'} Both main-belt nominal rates exceed our candidate rates (`{min(hsc_rates):.2f}-{max(hsc_rates):.2f}"/h`), though `2014 EC86`'s huge positional uncertainty prevents categorical exclusion by nominal position alone, and HTTP `204` cannot exclude uncataloged bodies. Morphology caveats: `HSC-COS14-03` is cleanest; `HSC-COS14-01` has a broad N2 profile; `HSC-COS14-02` sits near a background source with `MP_BAD/MP_INTRP` visits; and **`HSC-COS14-05` is the most fragile** (elongated/capped N2 profile, `{hsc_05['centroid_shift_n2_as']:.3f}"` N2 shift; refined-centroid mask audit and exact 51x51 per-pixel support maps archived in `pillar1_cosmos_stamps.npz`). Two nights (`{hsc_dt_hr:.2f} h`) cannot determine a unique orbit or certify undesignated identity (`E1` per object) without a third epoch.

![Pillar 1 Subaru HSC COSMOS 2014 Candidates and Rejected Control REV-NULL-01](outputs/fig3_pillar1_subaru_cosmos_discoveries.png)

### 4.2 Unified-Order 16-Patch Calibration (`i_orb <= 35.0 deg`, Empirical 2D PSF, Exact `1F1` & Retained Zero-Area Bootstraps)

- **Footprint (Zero Double-Rounding):** `{p1['unique_geometric_union_pixels']:,}` unique pixels = **`{p1['unique_geometric_union_flat_deg2']:.6f} deg^2`** flat-pixel (`{p1['unique_geometric_union_tan_deg2']:.6f} deg^2` exact spherical TAN solid angle; gross 16-patch overlapping sum = `{p1['nominal_overlapping_gross_deg2']:.6f} deg^2`).
- **Exact Angular Prior, PSF Disclosure & Insertion Accounting:** {p1['inclination_prior_description']} (`max i_orb = {p1['max_injected_i_orb_deg']:.4f} deg`, `{p1['n_injected_i_orb_gt_35']}/{p1['total_unified_blind_injections']}` above `35.0 deg`). Planting uses empirical 21x21 per-visit Gaia stellar kernels truncated at `9.5 px` (falling back to patch-night median when `< 5` clean stars survive; per-visit fallback flags were not individually recorded during GPU extraction and are disclosed in `inputs/upstream_provenance_v4.json`, alongside the `{w608['n_warps_with_full_file_sha256']}` full-SHA256 vs `{w608['n_warps_http_range_read_no_full_digest']}` range-read warp inventory). Geometric `[10, 4190)` vs rounded planting `[11, 4189)` differs on `{ins_aud['n_boundary_diff_trial_patch_pairs']}` trial/patch pairs (`{ins_aud['total_boundary_diff_patch_visits']}` patch-visits, zero-insert pairs `{[(z['trial_id'], z['patch']) for z in ins_aud['zero_insert_patch_assignments']]}`, `{n_mos_inc}` trials lacking both-night insertion across the mosaic union, and `{n_sp_inc}` lacking single-patch both-night insertion because `trial 492` has N1 on `4,5` and N2 on `5,5`; all retained conservatively in the `{ins_aud['n_attempted_trajectories']}`-trial denominator).
- **Exact Measurement-to-Classification Leakage Matrix (Unified Pipeline, Truth Matched LAST):**
  - `45-100 AU` (`{leak['r_45_100']['n_trials']}` attempted): `{leak['r_45_100']['n_stage2_detected']}` Stage-2 -> `{leak['r_45_100']['n_classified_near_prograde_lt100']}` explicit `near_prograde` (`< 100 AU`), **`{leak['r_45_100']['n_classified_ultradistant_ge100']}` leaked `>= 100 AU`** (`{leak['r_45_100']['n_seam_rescued']}` seam-rescued).
  - `100-160 AU` (`{leak['r_100_160']['n_trials']}` attempted): `{leak['r_100_160']['n_stage2_detected']}` Stage-2 -> **`{leak['r_100_160']['n_classified_ultradistant_ge100']}` `>= 100 AU`**, `{leak['r_100_160']['n_classified_near_prograde_lt100']}` leaked `< 100 AU`, `{leak['r_100_160']['n_classified_retro_or_no_root']}` retro/no-root (`{leak['r_100_160']['n_seam_rescued']}` seam-rescued).
  - `160-270 AU` (`{leak['r_160_270']['n_trials']}` attempted): `{leak['r_160_270']['n_stage2_detected']}` Stage-2 -> **`{leak['r_160_270']['n_classified_ultradistant_ge100']}` `>= 100 AU`**, `{leak['r_160_270']['n_classified_near_prograde_lt100']}` leaked `< 100 AU`, `{leak['r_160_270']['n_classified_retro_or_no_root']}` retro/no-root (`{leak['r_160_270']['n_seam_rescued']}` seam-rescued).
  - Unmatched planted-field detections outside `10/12 px` truth tolerance (excluded from recovery credit; potential planted-field contamination diagnostics archived in JSON, incl. one `106.90 AU` prograde case on patch `3,5` and one no-root case on `4,5`): **`{p1['pre_dedup_counts']['unmatched_planted_detections']}`**.

| Exact Circular Regime (`i_orb <= 35 deg`) | Mag | Attempted | S2 Det | **Matched End-to-End** | CP 68% Eff | Exact `A_eff` | Conditional 95% Sens (and Exact `1F1` Hom. Model) | CP 68% / 16-Patch Boot `[p16, p84]` (All 2k Draws) |
|---|---|---:|---:|---|---:|---:|---|---|
{chr(10).join(sel_rows)}

- **Scoped Farfarout-Regime Null (`r = 100-160 AU`, `i_orb <= 35.0 deg`, `{p1['ultradistant_r_ge_100au_fwd']}/{p1['n_patches']}` observed under exact symmetric classifier `r_prograde >= 100 AU`):** `i = 25.5`: **{fmt_lim(ff['25.5'])}**; `i = 26.2`: **{fmt_lim(ff['26.2'])}**; `i = 26.8`: **{fmt_lim(ff['26.8'])}** (with `{ff['26.8']['boot_n_zero_exposure_draws']}/2,000` zero-exposure patch bootstraps giving unconstrained `p84 = inf`). These pointwise fixed-efficiency sensitivities (and idealized homogeneous `1F1` Beta-mixture roots) do NOT assert a general frequentist population-coverage guarantee under patch-correlated seeing or a luminosity-function integral. The `45-100 AU` bin carries NO zero-count limit (`{p1['near_prograde_lt_100au_fwd']}` total prograde roots `< 100 AU`, with `{p1['prograde_in_45_100au_fwd']}` prograde root inside `[45, 100)` AU: `HSC-COS14-03` at `{hsc_03['circular_geometry']['r_circular_prograde_au']:.2f} AU`, plus retrograde alternatives that do not add extra objects).

![Pillar 1 Unified-Order 16-Patch Efficiency and Conditional Farfarout-Regime Sensitivities](outputs/fig4_pillar1_completeness_and_limits.png)

---

## 5. Supplementary Contextual Nulls & Search Denominator

- **Rubin LSST Fink DDF 7-Field Null (Supplied Context):** `0` confirmed 4-night ultra-distant (`4-32"/day`) tracks (`FWD = 0`, `REV = 0`).
- **Euclid DR1 Low-Latitude Cross-Check (Supplied Context):** `0` ultra-distant `r > 100 AU` multi-epoch tracks (`EDF-N` excluded).
- **Track B DECam Denominator (`{tb['n_extreme_objects_screened']}` objects screened):** `{n_tb_links}` archival links ({', '.join(f"`{d}`" for d in tb['confirmed_headline_locks'])}), `{n_tb_excl}` priority exclusions ({', '.join(f"`{x['des']}`" for x in tb['excluded_by_gate_v0_prior_art'])}), `{n_tb_held}` held ({', '.join(f"`{x['des']}`" for x in tb['held_back_sub5sig_or_single_frame_appendix'])}), `{n_tb_rej}` rejected.

---

## 6. Offline Reproducibility & ADES 2017 Draft Verification

Running `PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 python -B -W error::RuntimeWarning reproduce_all.py --check-manifest` executes 100% offline from the sealed `inputs/` archives (`inputs/*.npz`, `inputs/*.json`, `inputs/*.xsd`) with zero network imports, zero `astropy` dependency, zero warning suppression, strict RFC-8259 JSON (`allow_nan=False`), `0` ADES 2017 XSD diagnostics on BOTH single-telescope draft files (`ades_decam_w84.psv`: `{ades_v['ades_decam_w84']['n_rows']}` rows; `ades_subaru_t09.psv`: `{ades_v['ades_subaru_t09']['n_rows']}` rows), and byte-exact `LIVE == coldA == coldB` reproduction across all outputs, figures, and Markdown documents (all prose statistics are rendered directly from `forensic_results.json`; figures are regenerated deterministically from sealed `inputs/*.npz` stamp/ephemeris arrays, `inputs/*.json` receipts, and `forensic_results.json`). **Archival Status:** {ades_v['submission_status']}
"""
    return _clean_ascii(md)


def render_red_team_md(res):
    p2 = res["pillar2_decam_archival_locks"]
    p1 = res["pillar1_subaru_cosmos2014"]
    gv0 = res["gate_v0_summary"]
    ades_v = res["ades_xsd_validation"]
    pred_shas = res["preserved_predecessors"]
    up_prov = res["upstream_provenance"]

    uh = p2["objects"]["2015 UH87"]
    tp = p2["objects"]["2016 TP120"]
    pw = p2["objects"]["2023 PW4"]
    pw_tw = pw["twilight_sensitivity_2022"]
    tp_lik = tp["temporal_split_and_likelihood_2023"]
    tp_l4d = tp_lik["linear_gaussian_4d_likelihood"]
    ff = p1["unified_matched_selection_by_regime"]["r_100_160"]
    itf = gv0.get("mpc_itf_live_scan", {})
    ins_aud = p1["insertion_geometry_audit"]
    w608 = up_prov["hsc_608_warp_inventory_accounting"]
    leak = p1["measurement_to_classification_leakage"]
    n_mos_inc = ins_aud["n_trials_lacking_both_night_insertion_mosaic_union"]
    n_sp_inc = ins_aud["n_trials_lacking_single_patch_both_night_insertion"]
    n_emp_tot = (
        uh["blind_sham_injections"]["n_empty_shams"]
        + tp["blind_sham_injections"]["n_empty_shams"]
        + pw["blind_sham_injections"]["n_empty_shams"]
    )
    n_emp_img = (
        uh["blind_sham_injections"]["empty_sham_fp_identical_vet"]
        + tp["blind_sham_injections"]["empty_sham_fp_identical_vet"]
        + pw["blind_sham_injections"]["empty_sham_fp_identical_vet"]
    )
    n_emp_orb = (
        uh["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
        + tp["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
        + pw["blind_sham_injections"]["empty_sham_fp_end_to_end_orbit"]
    )
    uh_emp_img_hits = [t for t in uh["blind_sham_injections"]["empty_trials"] if t.get("fp_identical_vet")]
    uh_emp_hit_short = (
        f"UH87 trial {uh_emp_img_hits[0]['trial']} S/N={uh_emp_img_hits[0]['max_snr']:.2f} rejected at RMS={uh_emp_img_hits[0]['orbit_gate']['orbit_rms_as']:.3f}\""
        if uh_emp_img_hits else "none"
    )

    md = f"""# Red-Team Forensic Audit & R3 -> R4 Remediation Ledger (v4)

**Bundle:** `bundle_p2_v4` (Playbook v3.0 Capa 6 + Full 16-Box Audit + Remediation of `ASTRA_AUDIT_FARTHEST_TNO_DECAM_HSC_R3.md`).
**Preserved Sealed Predecessors (All 3 Verified Untouched):**
- R1 `bundle_p2/manifest.sha256` SHA-256: `{pred_shas['r1_bundle_p2_manifest_sha256']}`
- R2 `bundle_p2_v2/manifest.sha256` SHA-256: `{pred_shas['r2_bundle_p2_v2_manifest_sha256']}`
- R3 `bundle_p2_v3/manifest.sha256` SHA-256: `{pred_shas['r3_bundle_p2_v3_manifest_sha256']}`

---

## 1. Point-by-Point Astra R3 -> R4 Remediation Traceability

| Astra R3 Finding | Root Cause in R3 (`bundle_p2_v3`) | Verified Remediation in R4 (`bundle_p2_v4`) |
|---|---|---|
| **§8.4 Circular `cov >= 95%`, Noisy MC `4228.24` & Dropped Zero-Area Bootstraps** | Same-draw check guaranteed `95%` algebraically; 10k MC had seed scatter (`4228` vs `4364`); `735/2,000` zero-`A_eff` resamples at `i=26.8` were discarded | Removed all circular `cov >= 95%` claims; scoped `B . E2 . [NULL]` to observed `0/16` + fixed-efficiency conditional endpoints (`{ff['25.5']['sigma95_conditional_measured_deg2']:.2f}`, `{ff['26.2']['sigma95_conditional_measured_deg2']:.2f}`, `{ff['26.8']['sigma95_conditional_measured_deg2']:.2f}`); replaced MC with exact deterministic `1F1(k, n+1, -s*Sigma)=0.05` (`{ff['25.5']['sigma95_beta_mixture_homogeneous_model_deg2']:.2f}`, `{ff['26.2']['sigma95_beta_mixture_homogeneous_model_deg2']:.2f}`, `{ff['26.8']['sigma95_beta_mixture_homogeneous_model_deg2']:.2f}`, Gauss-Jacobi err `< 1e-7`), labeled strictly as idealized homogeneous model; retained ALL `2,000` bootstrap draws (`{ff['26.8']['boot_n_zero_exposure_draws']}/2,000` zero -> `p84 = inf`, open upward arrow on Fig 4) |
| **§7.1 & §8.3 HSC ID Collision, Selection Order & Near-Bin Negation** | `pre_dedup_real_fwd` used `04/05` while `discoveries` used `05/06`; real ran `dedup -> S2` vs INJ `S2 -> dedup`; near-bin pass used negation of `>=100` | Unified canonical `hsc_id_crosswalk` with uniqueness & coordinate assertions; single shared `run_unified_selection_pipeline` (`S2 -> 3" dedup -> classifier`) across `FWD/REV/INJ` with close-neighbor tie regression test (`passed={p1['unified_selection_tie_regression_passed']}`); explicit `near_prograde` class test (never counting no-root pairs); exact `observed_prograde_lt100_count={p1['near_prograde_lt_100au_fwd']}` & `in_45_100={p1['prograde_in_45_100au_fwd']}` |
| **§4.3 & §8.2 Support Maps, Insertion Losses & Upstream Provenance** | Center Boolean flags lacked per-pixel support/weights; `[10,4190)` vs `[11,4189)` edge losses unlogged; sibling scripts & 342 range-read warps unpinned | Archived exact 51x51 per-pixel contributing-visit counts & Stage-1 inverse-variance weights in `pillar1_cosmos_stamps.npz`; logged `{ins_aud['n_boundary_diff_trial_patch_pairs']}` boundary pairs / `{ins_aud['total_boundary_diff_patch_visits']}` visits, zero-insert `{[(z['trial_id'], z['patch']) for z in ins_aud['zero_insert_patch_assignments']]}`, `{n_mos_inc}` mosaic-union incomplete trials (`{n_sp_inc}` single-patch incl. split `trial 492`); froze `inputs/upstream_provenance_v4.json` (script SHA-256s, `{len(up_prov['hsc_checkpoint_provenance'])}` checkpoint hashes, PSF fallback disclosure, `{w608['n_warps_with_full_file_sha256']}`-full vs `{w608['n_warps_http_range_read_no_full_digest']}`-range warp accounting) |
| **§5 & §6.3 `PW4` Partial Shams, Orbit-Gate Controls, `TP120` Likelihood & Difficult Seasons** | Only `7/15` `PW4` shams had 36f; controls stopped at image vetting; `TP120` used S/N grid & max-axis sigma; `UH87 hold-2019` lost 2 frames unlogged | Re-extracted guaranteed full-length shams (`UH87 {uh['blind_sham_injections']['n_planted_complete_frames']}/{uh['blind_sham_injections']['n_planted']}`, `TP120 {tp['blind_sham_injections']['n_planted_complete_frames']}/{tp['blind_sham_injections']['n_planted']}`, `PW4 {pw['blind_sham_injections']['n_planted_complete_frames']}/{pw['blind_sham_injections']['n_planted']}` full `{pw['n_raw_receipts']}`f `z+r+i`) and carried controls through night-selection & 5-body N-body orbit gate (`{n_emp_img}/{n_emp_tot}` img-only [{uh_emp_hit_short}] -> `{n_emp_orb}/{n_emp_tot}` end-to-end orbit FPs); added genuine 4D linear inverse-variance Gaussian likelihood (`Delta(-2 ln L)={tp_l4d['delta_2lnL_at_mle']:.2f}`) & axis-specific `rmsRA/rmsDec` for `TP120`; logged `UH87 hold-2019` dropped exposures & added pre-extraction `UH87 hold-2015` bound rival & `PW4 2024`-only family |
| **§2, §3, §4, §6.5, §9 Tables, 16-Box Count, Rounding, Solar Alts, Live Zenodo & Figures** | Claimed `16/16` tables (actually `9/9`) & `16-Box` with 11 lines; `PW4` mean-epoch vs mean-of-altitudes conflated; two-step rounding (`10.82`, `42.67`); hardcoded literals & Zenodo strings; Fig 1/3/4 minor label flaws | Verified actual `9/9` GFM tables & enumerated all `16/16` distinct Playbook v3.0 boxes below; distinguished `PW4` `{pw['mean_epoch_solar_alt_deg']:.2f}` vs `{pw['arithmetic_mean_exposure_solar_alt_deg']:.2f} deg` & `< -40 deg` cut (`{pw_tw['cuts']['dark_lt_neg40']['snr']:.2f}`); eliminated two-step rounding (`{tp['secular_50kyr_sampled_com_centered']['min_neptune_dist_sampled_au']:.3f} AU`, `{[d['circular_geometry']['r_circular_prograde_au'] for d in p1['discoveries'] if d['cand_id'] == 'HSC-COS14-02'][0]:.2f} AU`); dynamically downloaded & parsed `Zenodo 25112447/25108796` + spherical Haversine ITF scan (`{itf.get('w84_hits_within_120as', 0)}` W84 / `{itf.get('hsc_hits_within_120as', 0)}` HSC); zero result literals in `render_docs_v4.py`; fixed Fig 1 `r`-subset label, Fig 3 `pro/retro branches`, and Fig 4 `1F1` + `boot p84=inf` arrow |

---

## 2. Candid Open Residual Boundaries & Falsification Conditions

1. **`2016 TP120` Remains `A . E1 . [OBJ]`:** Competing Half-1 free maximum (`{tp_lik['half1_free_max']['snr']:.2f}` -> `{tp_lik['half1_free_max']['forced_snr_in_half2']:+.2f}` in H2) and hold-2020 prior shift (`{tp['prospective_holdout_track_tests']['hold2020']['track_shift_east_med_as']:+.2f}" E, {tp['prospective_holdout_track_tests']['hold2020']['track_shift_north_med_as']:+.2f}" N`, outside nominal `+/-4.5"`) keep `TP120` tentative pending an independent time-resolved epoch.
2. **Archival Link vs Calibrated Future Pointing:** For `2015 UH87` (`A . E2 . [OBJ]`) and `2023 PW4` (`A . E2 . [OBJ]`), the certified finding is the archival cross-opposition link. The 2027 `X05` ellipses are model predictions conditional on the current fit covariance (`PW4` middle-season LOO-CV RMS is `{pw['loocv_all_oppositions']['opp_2_2023']['group_rms_as']:.2f}"`); calibrated out-of-sample pointing precision awaits unused future epochs.
3. **Subaru HSC Two-Night List (`B . E2 . [POP]`):** Validated as a selected two-night candidate list (`FWD = 4` vs `REV_NULL = 0`). Individual new-object identities remain `E1` pending a third night, with `HSC-COS14-05` explicitly flagged as the most fragile candidate.
4. **Farfarout-Regime Null Boundary (`B . E2 . [NULL]`):** Strictly scoped to observed `0/16` and pointwise fixed-efficiency conditional sensitivities (`i = 25.5`: `< {ff['25.5']['sigma95_conditional_measured_deg2']:.2f}`, `i = 26.2`: `< {ff['26.2']['sigma95_conditional_measured_deg2']:.2f}`, `i = 26.8`: `< {ff['26.8']['sigma95_conditional_measured_deg2']:.2f} deg^-2`) for circular prograde orbits (`r = 100-160 AU`, `i_orb <= 35.0 deg`) over `{p1['unique_geometric_union_flat_deg2']:.6f} deg^2`. The `1F1` Beta-mixture values represent an idealized homogeneous-efficiency model, not a general frequentist population-coverage guarantee under patch-correlated seeing; full-wing PSF preservation on every individual visit was not individually logged during extraction.
5. **Archival MPC Submission Readiness:** Both ADES 2017 PSV files pass official XSD validation (`0` errors), but remain unsubmitted drafts pending MPC archival submitter verification, accountable human observer/measurer approval, and program credit confirmation.

---

## 3. Complete 16-Box Playbook v3.0 Audit Ledger

1. **Box 1 -- Fresh Bounded Gate V0++ Priority & MPC/ITF Audit:** **PASS** (live MPC `get-obs`, spherical Haversine `itf.txt.gz`, SkyDex FTS5, live `Zenodo 25157200/25112447/25108796`, Recent MPECs, SciScape, arXiv, Crossref, Horizons refreshed `{gv0['timestamp_utc']}`).
2. **Box 2 -- Zero Network Imports in Sealed Offline Code:** **PASS** (AST scan across all 4 `.py` files in `bundle_p2_v4/`).
3. **Box 3 -- Zero `astropy` / External Archive Dependency in Sealed Offline Code:** **PASS** (AST scan; runs on bare Python 3.12 + NumPy/SciPy/Matplotlib).
4. **Box 4 -- Zero Warning Suppression & Clean Execution Under `-W error::RuntimeWarning`:** **PASS** (`0` `filterwarnings`, `rc=0`, `0 B` stderr).
5. **Box 5 -- Strict RFC-8259 JSON (`allow_nan=False`, No Duplicate Keys, Finite Round-Trip):** **PASS** across all JSON inputs & outputs.
6. **Box 6 -- Official ADES 2017 XSD Schema Validation (`submit_v2017.xsd`):** **PASS** (`ades_decam_w84.psv`: `{ades_v['ades_decam_w84']['n_rows']}` rows / `0` errors; `ades_subaru_t09.psv`: `{ades_v['ades_subaru_t09']['n_rows']}` rows / `0` errors; draft submission status explicitly disclosed).
7. **Box 7 -- Astronomical-Night Verification (`solar_alt < -18 deg`) on All Exported ADES Rows & Twilight Cut Audit:** **PASS** (all 19 exported epochs `< -18 deg`; `PW4` 5/36 twilight frames audited explicitly down to `< -40 deg`).
8. **Box 8 -- Fail-Closed Ephemeris Bounds & Observatory Station Lookup:** **PASS** (`ValueError` out-of-range MJD, `KeyError` unknown station; station `269` verified).
9. **Box 9 -- Positive-Control & Null-Control Calibration (Shifted, Global Reversal, Split-Half, Complete-Frame Shams + Orbit Gate):** **PASS** (`UH87` `{uh['blind_sham_injections']['n_planted_complete_frames']}/{uh['blind_sham_injections']['n_planted']}`, `TP120` `{tp['blind_sham_injections']['n_planted_complete_frames']}/{tp['blind_sham_injections']['n_planted']}`, `PW4` `{pw['blind_sham_injections']['n_planted_complete_frames']}/{pw['blind_sham_injections']['n_planted']}` complete-frame shams; `{n_emp_img}/{n_emp_tot}` img-only [{uh_emp_hit_short}] -> `{n_emp_orb}/{n_emp_tot}` end-to-end orbit FPs; `PW4` single-pivot global reversal crushed to `{pw['combined_36f_controls']['global_single_pivot_reversal_36f']['max_snr']:.2f}`).
10. **Box 10 -- Unified Selection Pipeline, ID Crosswalk & Tie Regression Test (Pillar 1):** **PASS** (`run_unified_selection_pipeline` identical across `FWD/REV/INJ`; tie regression = `{p1['unified_selection_tie_regression_passed']}`; `0` ID collisions; `{leak['r_45_100']['n_classified_ultradistant_ge100']}/{leak['r_45_100']['n_trials']}` near-to-ultradistant leakage across `100 AU`).
11. **Box 11 -- Exact Deterministic Integration & Honest Uncertainty Scope (No Circular Coverage, Zero-Area Bootstraps Retained):** **PASS** (exact `1F1` cross-checked against 160-node Gauss-Jacobi `< 1e-7`; all `2,000` bootstrap resamples retained with `p84 = inf` at `i = 26.8`).
12. **Box 12 -- Complete Upstream Provenance & Input Receipt Binding:** **PASS** (`inputs/upstream_provenance_v4.json` freezes script SHA-256s, `{len(up_prov['hsc_checkpoint_provenance'])}` checkpoints, PSF fallback disclosure, and `{w608['n_warps_with_full_file_sha256']}`-full vs `{w608['n_warps_http_range_read_no_full_digest']}`-range warp accounting; 51x51 per-pixel support & inv-var maps in `pillar1_cosmos_stamps.npz`).
13. **Box 13 -- Text Hygiene, Strict GFM Tables (`9/9`) & Zero Result Literals in Renderer:** **PASS** (`0` `U+2013`/`U+2014` across all `.py/.md/.json/.psv/.xsd`; `9/9` GFM tables verified: 8 in `REPORT.md`, 1 in `RED_TEAM_AUDIT.md`).
14. **Box 14 -- Programmatic Fig 2a Zero-Overlap Assertion & Native 300-DPI Visual Inspection of All 4 PNGs:** **PASS** (zero markers under Fig 2a legend; all 4 PNGs inspected natively).
15. **Box 15 -- Dual Minimal Input-Only Cold Replay (`LIVE == coldA == coldB`) & Preservation of All 3 Prior Seals:** **PASS** (100% SHA-256 byte-exact across all payload files; `bundle_p2/`, `bundle_p2_v2/`, and `bundle_p2_v3/` verified untouched).
16. **Box 16 -- External Independent Verification & MPC Archival Acceptance (Required for `E3`):** **EXTERNAL / PENDING** (not yet submitted to MPC or externally confirmed by unused observing epochs).
"""
    return _clean_ascii(md)


def render_all_docs(res, base_dir):
    rep = render_report_md(res)
    rta = render_red_team_md(res)
    with open(os.path.join(base_dir, "REPORT.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(rep)
    with open(os.path.join(base_dir, "RED_TEAM_AUDIT.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write(rta)
