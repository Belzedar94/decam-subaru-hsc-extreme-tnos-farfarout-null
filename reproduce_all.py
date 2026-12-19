"""
100% Offline Deterministic Float64 Forensic Reproduction Pipeline (v4)
Wave 8 Superlative #2: Outer Solar System Ultra-Distant Survey and Multi-Opposition Archival Locks
Zero network imports, zero astropy dependency, zero global warning suppression.

Reproduces deterministically from sealed inputs/ archives (inputs/*.npz, inputs/*.json, inputs/*.xsd):
  - outputs/forensic_results.json (strict RFC-8259 JSON, allow_nan=False)
  - outputs/exposure_ledger.json (full per-exposure W84 & per-visit T09 membership ledger)
  - outputs/ades_decam_w84.psv (CTIO 4.0m W84 single-telescope draft, 0 XSD errors vs submit_v2017.xsd)
  - outputs/ades_subaru_t09.psv (Subaru 8.2m T09 single-telescope draft, 0 XSD errors vs submit_v2017.xsd)
  - outputs/fig1_pillar2_stamps_and_controls.png (300 DPI, deterministic PNG metadata)
  - outputs/fig2_pillar2_orbits_loocv_dynamics.png (300 DPI, deterministic PNG metadata)
  - outputs/fig3_pillar1_subaru_cosmos_discoveries.png (300 DPI, deterministic PNG metadata)
  - outputs/fig4_pillar1_completeness_and_limits.png (300 DPI, deterministic PNG metadata)
  - REPORT.md & RED_TEAM_AUDIT.md (rendered deterministically from forensic_results.json)
"""
import argparse
import hashlib
import json
import math
import os
import sys
from datetime import datetime, timedelta, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter, shift as nd_shift
from scipy.optimize import brentq
from scipy.special import hyp1f1, roots_jacobi
from scipy.stats import beta as beta_dist
from scipy.stats import binomtest

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
IN_DIR = os.path.join(BASE_DIR, "inputs")
OUT_DIR = os.path.join(BASE_DIR, "outputs")
sys.path.insert(0, IN_DIR)
import ades_v2017_validator as av
import orbit_lib_offline as olo
import render_docs_v4 as rdoc

PIX_DECAM = 0.263
PIX_HSC = 0.168
PNG_META = {"Software": None, "Title": None, "Author": None, "Description": None, "Creation Time": None}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.titlesize": 9.8,
    "axes.labelsize": 8.8,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.4,
    "figure.facecolor": "#FFFFFF",
    "axes.facecolor": "#FFFFFF",
    "savefig.facecolor": "#FFFFFF",
    "svg.hashsalt": "0",
})


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def mjd_to_iso_utc(mjd):
    dt = datetime(1858, 11, 17, 0, 0, 0, tzinfo=timezone.utc) + timedelta(days=float(mjd))
    return dt.strftime("%Y-%m-%dT%H:%M:%S.%f")[:-4] + "Z"


def clopper_pearson(k, n, alpha=0.31731050786291415):
    """Exact Clopper-Pearson binomial confidence interval (default 1-sigma 68.27%; alpha=0.05 for 95%)."""
    if n <= 0:
        return 0.0, 1.0
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def safe_nanmedian(arr):
    cnt = np.sum(np.isfinite(arr), axis=0)
    out = np.zeros(arr.shape[1:], dtype=np.float64)
    ok = cnt >= 1
    if np.any(ok):
        out[ok] = np.nanmedian(arr[:, ok], axis=0)
    return out, cnt


def snr_map_and_stats(arr_u, min_frac=0.40, sigma_psf=1.45):
    n = len(arr_u)
    half = arr_u.shape[1] // 2
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    rr = np.hypot(xx, yy)
    stk, cnt = safe_nanmedian(arr_u)
    min_c = max(1, int(math.ceil(min_frac * n)))
    clean = np.where(cnt >= min_c, stk, 0.0)
    sm = gaussian_filter(clean, sigma_psf)
    ann_lo = 18 if half <= 45 else 24
    ann = sm[(rr >= ann_lo) & (rr <= half - 4)]
    med = float(np.median(ann))
    mad = float(1.4826 * np.median(np.abs(ann - med)))
    snr = (sm - med) / max(mad, 1e-9)
    return snr, sm, clean, rr, half


def measure_decam_peak(arr_u, arr_flx, box_as, center_as=(0.0, 0.0), min_frac=0.40):
    snr, sm, _, rr, half = snr_map_and_stats(arr_u, min_frac=min_frac)
    cy = half + int(round(center_as[1] / PIX_DECAM))
    cx = half - int(round(center_as[0] / PIX_DECAM))
    b = int(math.ceil(box_as / PIX_DECAM))
    eff_box = round(b * PIX_DECAM, 3)
    y0, y1 = max(4, cy - b), min(2 * half - 4, cy + b + 1)
    x0, x1 = max(4, cx - b), min(2 * half - 4, cx + b + 1)
    sub = snr[y0:y1, x0:x1]
    py, px = np.unravel_index(np.argmax(sub), sub.shape)
    gy, gx = y0 + int(py), x0 + int(px)
    p5 = np.maximum(sm[gy - 2:gy + 3, gx - 2:gx + 3], 0.0)
    wy, wx = np.mgrid[-2:3, -2:3]
    dxc = float(np.sum(p5 * wx) / max(np.sum(p5), 1e-9))
    dyc = float(np.sum(p5 * wy) / max(np.sum(p5), 1e-9))
    dra = -(gx + dxc - half) * PIX_DECAM
    ddec = (gy + dyc - half) * PIX_DECAM
    pk_snr = float(snr[gy, gx])

    n = len(arr_u)
    def eval_sub(sub_a):
        s_m, _, _, _, _ = snr_map_and_stats(sub_a, min_frac=0.35)
        return float(s_m[gy, gx])
    so = eval_sub(arr_u[0::2]) if n >= 2 else pk_snr
    se = eval_sub(arr_u[1::2]) if n >= 2 else pk_snr
    sh1 = eval_sub(arr_u[:n // 2]) if n >= 4 else so
    sh2 = eval_sub(arr_u[n // 2:]) if n >= 4 else se
    lo1 = min(eval_sub(np.delete(arr_u, k, axis=0)) for k in range(n)) if n >= 3 else min(so, se)
    pf = [eval_sub(arr_u[k:k + 1]) for k in range(n)]
    n_pos = int(sum(x > 0.0 for x in pf))
    p_binom = float(binomtest(n_pos, n, 0.5, alternative="greater").pvalue) if n >= 1 else 1.0

    mag_ab, mag_err, ap_flx_val, ap_flx_err = None, None, None, None
    if arr_flx is not None and len(arr_flx) > 0:
        valid_f = [f for f in arr_flx if np.any(np.isfinite(f))]
        if valid_f:
            fs, _ = safe_nanmedian(np.stack(valid_f))
            ann_lo = 18 if half <= 45 else 24
            bg_ann = fs[(rr >= ann_lo) & (rr <= half - 4)]
            bg = float(np.median(bg_ann))
            ap_flx = float(np.sum(fs[gy - 4:gy + 5, gx - 4:gx + 5] - bg))
            ap_flx_val = round(ap_flx, 4)
            if pk_snr > 0.25 and ap_flx > 0:
                ap_flx_err = round(ap_flx / pk_snr, 4)
            if ap_flx > 0:
                mag_ab = round(30.0 - 2.5 * math.log10(ap_flx), 3)
                mag_err = round(1.0857 / max(pk_snr, 1.0), 3)
    return dict(
        snr=round(pk_snr, 3), dra_as=round(dra, 4), ddec_as=round(ddec, 4),
        gx=int(gx), gy=int(gy), effective_box_halfwidth_as=eff_box,
        odd_snr=round(so, 3), evn_snr=round(se, 3), h1_snr=round(sh1, 3), h2_snr=round(sh2, 3),
        lo1_snr=round(lo1, 3), n_frames=n, n_pos=n_pos,
        p_binom_fixed_pixel_cond=float(f"{p_binom:.3e}"),
        ap_flux_zp30=ap_flx_val, ap_flux_err_zp30=ap_flx_err, mag_ab=mag_ab, mag_err=mag_err,
    ), snr


def measure_forced_at_pixel(arr_u, arr_flx, gx, gy, min_frac=0.35):
    """Forced S/N, flux likelihood (with empirical aperture noise and 3-sigma limit), and AB mag at ONE fixed pixel."""
    snr, _, _, rr, half = snr_map_and_stats(arr_u, min_frac=min_frac)
    f_snr = float(snr[gy, gx])
    mag_ab, mag_err, ap_flx_val, ap_flx_err, mag_3sig_lim = None, None, None, None, None
    if arr_flx is not None and len(arr_flx) > 0:
        valid_f = [f for f in arr_flx if np.any(np.isfinite(f))]
        if valid_f:
            fs, _ = safe_nanmedian(np.stack(valid_f))
            bg_ann = fs[(rr >= 18) & (rr <= half - 4)]
            bg = float(np.median(bg_ann))
            bg_mad = float(1.4826 * np.median(np.abs(bg_ann - bg)))
            ap_flx = float(np.sum(fs[gy - 4:gy + 5, gx - 4:gx + 5] - bg))
            ap_flx_val = round(ap_flx, 4)
            # Empirical 9x9 aperture noise scale from annulus sky MAD (~sqrt(81) * 1.15 correlated factor)
            flx_sig = max(bg_mad * math.sqrt(81.0), abs(ap_flx) / max(abs(f_snr), 0.5) if f_snr > 0.5 else 1e-6)
            ap_flx_err = round(flx_sig, 4)
            if flx_sig > 0:
                mag_3sig_lim = round(30.0 - 2.5 * math.log10(3.0 * flx_sig), 3)
            if ap_flx > 0 and f_snr > 0.5:
                mag_ab = round(30.0 - 2.5 * math.log10(ap_flx), 3)
                mag_err = round(1.0857 / max(f_snr, 0.5), 3)
    return dict(
        n_frames=int(len(arr_u)), forced_snr=round(f_snr, 3),
        ap_flux_zp30=ap_flx_val, ap_flux_err_zp30=ap_flx_err,
        mag_3sig_limit_ab=mag_3sig_lim, mag_ab=mag_ab, mag_err=mag_err,
    )


def eval_null_stats(arr_u, box_as, center_as=(0.0, 0.0)):
    if arr_u is None or len(arr_u) < 2:
        return dict(max_snr=None, min_snr=None, effective_box_halfwidth_as=None), None
    snr, _, _, _, half = snr_map_and_stats(arr_u, min_frac=0.40)
    cy = half + int(round(center_as[1] / PIX_DECAM))
    cx = half - int(round(center_as[0] / PIX_DECAM))
    b = int(math.ceil(box_as / PIX_DECAM))
    sub = snr[max(4, cy - b):min(2 * half - 4, cy + b + 1), max(4, cx - b):min(2 * half - 4, cx + b + 1)]
    return dict(
        max_snr=round(float(np.max(sub)), 3),
        min_snr=round(float(np.min(sub)), 3),
        effective_box_halfwidth_as=round(b * PIX_DECAM, 3),
    ), snr


def eval_off_sky_controls(arr_off):
    if arr_off is None or len(arr_off) == 0:
        return dict(n=0, stack_center_snr=None, stack_max_1p5as=None, per_stamp_median=None, per_stamp_max=None), None
    half = arr_off.shape[1] // 2
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    rr = np.hypot(xx, yy)
    per_s = []
    for k in range(len(arr_off)):
        sm = gaussian_filter(np.nan_to_num(arr_off[k], nan=0.0), 1.45)
        a = sm[(rr >= 14) & (rr <= half - 4)]
        med = float(np.median(a)); mad = float(1.4826 * np.median(np.abs(a - med)))
        per_s.append(float((sm[half, half] - med) / max(mad, 1e-9)))
    snr_stk, _, _, _, _ = snr_map_and_stats(arr_off, min_frac=0.35)
    b = int(round(1.5 / PIX_DECAM))
    return dict(
        n=int(len(arr_off)),
        stack_center_snr=round(float(snr_stk[half, half]), 3),
        stack_max_1p5as=round(float(np.max(snr_stk[half - b:half + b + 1, half - b:half + b + 1])), 3),
        per_stamp_median=round(float(np.median(per_s)), 3),
        per_stamp_max=round(float(np.max(per_s)), 3),
    ), snr_stk


def eval_randomized_blind_shams(
    items_planted, items_empty, science_box_as, snr_cut=4.5, seed=42,
    expected_full_frames=None, orbit_gate_ctx=None,
):
    """Unified randomized-label blind sham-track evaluation (Astra R3 §5, §10 Req 2):
    Pools ALL planted and empty sham cubes in randomized order, passes ZERO truth or label to the detector,
    applies the 100% IDENTICAL vetting rule (SNR >= 4.5, LO1 >= 3.8, odd >= 2.5, evn >= 2.5) to BOTH classes,
    separates complete-length vs partial-length trials explicitly, carries surviving controls (plus worst empty
    control stress test) through the SAME per-night selection (for UH87) and 5-body N-body orbital acceptance gate
    (bound 0 < a < 50,000 AU & post-fit RMS < 0.60"), and unblinds labels only after scoring."""
    eff_box = round(int(math.ceil(science_box_as / PIX_DECAM)) * PIX_DECAM, 3)
    pooled = [("planted", it) for it in items_planted] + [("empty", it) for it in items_empty]
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(pooled))

    def eval_end_to_end_orbit_gate(it, res):
        if orbit_gate_ctx is None:
            return None
        eph = orbit_gate_ctx["eph"]
        mpc_obs = orbit_gate_ctx["mpc_obs"]
        el_m = orbit_gate_ctx["el_m"]
        r_g = orbit_gate_ctx["r_g"]
        m_ref = orbit_gate_ctx["m_ref"]
        # Shift peak measured relative to sham track center back onto the nominal predicted sky track
        # (since a planted source at true_off on a shifted sky patch has residual offset res["dra_as"], res["ddec_as"])
        pr_r, pd_r, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m_ref]), eph.observer_xyz(np.array([m_ref]), ["W84"]), eph)
        cand_obs = []
        n_nights_pass = None
        if orbit_gate_ctx.get("by_cal") is not None and len(it["arr_u"]) == orbit_gate_ctx["n_expected"]:
            n_nights_pass = 0
            for cal, idxs in sorted(orbit_gate_ctx["by_cal"].items()):
                pk_n, _ = measure_decam_peak(it["arr_u"][idxs], None, box_as=1.3, center_as=(res["dra_as"], res["ddec_as"]), min_frac=0.5)
                if pk_n["snr"] >= 4.5:
                    n_nights_pass += 1
                    m_n = float(np.mean([orbit_gate_ctx["recs"][k]["mjd_mid"] for k in idxs]))
                    pr_n, pd_n, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m_n]), eph.observer_xyz(np.array([m_n]), ["W84"]), eph)
                    ra_n = float(pr_n[0]) + pk_n["dra_as"] / (3600.0 * math.cos(math.radians(float(pd_n[0]))))
                    dec_n = float(pd_n[0]) + pk_n["ddec_as"] / 3600.0
                    cand_obs.append([m_n, ra_n, dec_n, 24.3, "W84"])
        if not cand_obs:
            ra_c = float(pr_r[0]) + res["dra_as"] / (3600.0 * math.cos(math.radians(float(pd_r[0]))))
            dec_c = float(pd_r[0]) + res["ddec_as"] / 3600.0
            cand_obs = [[m_ref, ra_c, dec_c, 24.0, "W84"]]
        el_c = fit_from_obs(mpc_obs + cand_obs, r_g, eph, n_clones=10, seed=42)
        a_ce = el_c["elements_mjd60000"]["a"]
        passes_orb = bool(0.0 < a_ce < 50000.0 and el_c["rms_arcsec"] < 0.60)
        return dict(
            n_nights_promoted=n_nights_pass,
            orbit_rms_as=round(float(el_c["rms_arcsec"]), 4),
            orbit_a_mjd60000_au=round(float(a_ce), 2),
            passes_orbit_gate=passes_orb,
        )

    # Blind scoring pass (sees ONLY cube_u, cube_flx, science_box_as, center=(0,0)!)
    blind_scores = [None] * len(pooled)
    for idx in order:
        _, it = pooled[idx]
        res, _ = measure_decam_peak(it["arr_u"], it.get("arr_flx"), box_as=science_box_as, center_as=(0.0, 0.0))
        passes_snr = bool(res["snr"] >= snr_cut)
        passes_vet = bool(res["snr"] >= snr_cut and res["lo1_snr"] >= 3.8 and res["odd_snr"] >= 2.5 and res["evn_snr"] >= 2.5)
        orb_gate = eval_end_to_end_orbit_gate(it, res) if passes_vet else None
        blind_scores[idx] = (res, passes_snr, passes_vet, orb_gate)

    # Unblind AFTER identical scoring
    plant_recs, empty_recs = [], []
    for idx, (kind, it) in enumerate(pooled):
        res, passes_snr, passes_vet, orb_gate = blind_scores[idx]
        n_exp = expected_full_frames if expected_full_frames is not None else it.get("n_frames_expected", res["n_frames"])
        is_comp = bool(res["n_frames"] == n_exp)
        if kind == "planted":
            ta, td, tmag = it["true_dra_as"], it["true_ddec_as"], it.get("true_mag")
            rad_err = math.hypot(res["dra_as"] - ta, res["ddec_as"] - td)
            dmag = (res["mag_ab"] - tmag) if (res["mag_ab"] is not None and tmag is not None) else None
            rec_snr = bool(passes_snr and rad_err <= 0.80)
            rec_vet = bool(passes_vet and rad_err <= 0.80)
            rec_e2e = bool(rec_vet and (orb_gate is None or orb_gate["passes_orbit_gate"]))
            plant_recs.append(dict(
                trial=it["trial"], n_frames=res["n_frames"], n_frames_expected=int(n_exp),
                is_complete_frame_trial=is_comp, frame_expnums=it.get("frame_expnums"),
                true_dra_as=ta, true_ddec_as=td, true_mag=tmag,
                meas_snr=res["snr"], lo1_snr=res["lo1_snr"], odd_snr=res["odd_snr"], evn_snr=res["evn_snr"],
                meas_dra_as=res["dra_as"], meas_ddec_as=res["ddec_as"],
                rad_err_as=round(rad_err, 4), meas_mag=res["mag_ab"],
                dmag=None if dmag is None else round(dmag, 4),
                recovered_snr_loc=rec_snr, recovered_identical_vet=rec_vet,
                orbit_gate=orb_gate, recovered_end_to_end_orbit=rec_e2e,
            ))
        else:
            empty_recs.append(dict(
                trial=it["trial"], n_frames=res["n_frames"], n_frames_expected=int(n_exp),
                is_complete_frame_trial=is_comp, frame_expnums=it.get("frame_expnums"),
                max_snr=res["snr"], lo1_snr=res["lo1_snr"], odd_snr=res["odd_snr"], evn_snr=res["evn_snr"],
                meas_dra_as=res["dra_as"], meas_ddec_as=res["ddec_as"],
                fp_snr_only=passes_snr, fp_identical_vet=passes_vet,
                orbit_gate=orb_gate,
                fp_end_to_end_orbit=bool(passes_vet and (orb_gate is None or orb_gate["passes_orbit_gate"])),
            ))

    # Also stress-test the single highest-S/N empty sham peak through the orbit gate for transparency
    worst_empty_orb_stress = None
    if empty_recs and orbit_gate_ctx is not None:
        w_idx = int(np.argmax([r["max_snr"] for r in empty_recs]))
        w_item = items_empty[w_idx]
        w_res, _ = measure_decam_peak(w_item["arr_u"], None, box_as=science_box_as, center_as=(0.0, 0.0))
        worst_empty_orb_stress = dict(
            trial=empty_recs[w_idx]["trial"], max_snr=empty_recs[w_idx]["max_snr"],
            image_vet_passed=empty_recs[w_idx]["fp_identical_vet"],
            stress_orbit_eval=eval_end_to_end_orbit_gate(w_item, w_res),
        )

    rec_snr_l = [r for r in plant_recs if r["recovered_snr_loc"]]
    rec_vet_l = [r for r in plant_recs if r["recovered_identical_vet"]]
    rec_e2e_l = [r for r in plant_recs if r["recovered_end_to_end_orbit"]]
    comp_p = [r for r in plant_recs if r["is_complete_frame_trial"]]
    comp_e = [r for r in empty_recs if r["is_complete_frame_trial"]]
    dmags = [r["dmag"] for r in rec_vet_l if r["dmag"] is not None]
    rerrs = [r["rad_err_as"] for r in rec_vet_l]
    e_snrs = [r["max_snr"] for r in empty_recs]
    n_emp = len(empty_recs)
    fp95_per_track = round(1.0 - (0.05 ** (1.0 / n_emp)), 4) if n_emp > 0 else None
    return dict(
        detector_mode="RANDOMIZED_BLIND_IDENTICAL_IMAGE_NIGHT_AND_ORBIT_GATE",
        nominal_search_box_as=science_box_as,
        effective_box_halfwidth_as=eff_box,
        snr_threshold=snr_cut,
        identical_vet_rule="SNR >= 4.5, LO1 >= 3.8, odd >= 2.5, even >= 2.5 + 5-body N-body orbit gate (0 < a < 50,000 AU, RMS < 0.60\") + <= 0.8\" planted localization",
        n_planted=len(plant_recs),
        n_planted_complete_frames=len(comp_p),
        n_planted_complete_vetted=sum(1 for r in comp_p if r["recovered_identical_vet"]),
        n_planted_complete_end_to_end=sum(1 for r in comp_p if r["recovered_end_to_end_orbit"]),
        n_recovered_snr_loc=len(rec_snr_l),
        n_recovered_identical_vet=len(rec_vet_l),
        n_recovered_end_to_end_orbit=len(rec_e2e_l),
        recovery_frac_identical_vet=round(len(rec_vet_l) / max(len(plant_recs), 1), 3),
        median_rad_err_as=round(float(np.median(rerrs)), 4) if rerrs else None,
        rms_rad_err_as=round(float(np.sqrt(np.mean(np.square(rerrs)))), 4) if rerrs else None,
        median_dmag=round(float(np.median(dmags)), 4) if dmags else None,
        n_empty_shams=n_emp,
        n_empty_complete_frames=len(comp_e),
        n_empty_complete_fp=sum(1 for r in comp_e if r["fp_identical_vet"]),
        empty_sham_fp_snr_only=int(sum(r["fp_snr_only"] for r in empty_recs)),
        empty_sham_fp_identical_vet=int(sum(r["fp_identical_vet"] for r in empty_recs)),
        empty_sham_fp_end_to_end_orbit=int(sum(r["fp_end_to_end_orbit"] for r in empty_recs)),
        empty_sham_max_snr=round(float(max(e_snrs)), 3) if e_snrs else None,
        empty_sham_median_max_snr=round(float(np.median(e_snrs)), 3) if e_snrs else None,
        empty_sham_one_sided_95_per_track_fp_upper=fp95_per_track,
        worst_empty_orbit_stress_probe=worst_empty_orb_stress,
        planted_trials=plant_recs,
        empty_trials=empty_recs,
    )


def compute_row_astrom_sigma(snr, recs_subset, t_ref_mjd, track_drift_as_per_day=0.006, extra_span_sigma_ra_as=0.0, extra_span_sigma_dec_as=0.0):
    """Per-row axis-specific rmsRA / rmsDec combining centroid noise, empirical per-CCD Gaia DR3 WCS scatter,
    track-reference offset, and (for multi-night stacks) axis-specific track-rate covariance term."""
    fwhms = [r["fwhm_px"] for r in recs_subset if r.get("fwhm_px") is not None]
    fwhm_as = float(np.median(fwhms)) * PIX_DECAM if fwhms else 1.2
    sig_cent = (fwhm_as / (2.355 * max(float(snr), 1.5))) * 1.414
    g_ra = [r["gaia_tie"]["rms_dra_as"] for r in recs_subset if r.get("gaia_tie")]
    g_dc = [r["gaia_tie"]["rms_ddec_as"] for r in recs_subset if r.get("gaia_tie")]
    n_f = max(len(recs_subset), 1)
    sig_wcs_ra = math.hypot((float(np.median(g_ra)) if g_ra else 0.04) / math.sqrt(n_f), 0.025)
    sig_wcs_dc = math.hypot((float(np.median(g_dc)) if g_dc else 0.04) / math.sqrt(n_f), 0.025)
    m_mean = float(np.mean([r["mjd_mid"] for r in recs_subset]))
    sig_trk = track_drift_as_per_day * abs(float(t_ref_mjd) - m_mean)
    rms_ra = max(0.06, math.sqrt(sig_cent ** 2 + sig_wcs_ra ** 2 + sig_trk ** 2 + extra_span_sigma_ra_as ** 2))
    rms_dc = max(0.06, math.sqrt(sig_cent ** 2 + sig_wcs_dc ** 2 + sig_trk ** 2 + extra_span_sigma_dec_as ** 2))
    return round(rms_ra, 2), round(rms_dc, 2)


def fit_from_obs(obs_list, r_g, eph, n_clones=5000, seed=42, bound_prior=False, obs_sigma_as=None):
    obs_s = sorted(obs_list, key=lambda x: x[0])
    mjds = np.array([o[0] for o in obs_s], dtype=np.float64)
    ras = np.array([o[1] for o in obs_s], dtype=np.float64)
    decs = np.array([o[2] for o in obs_s], dtype=np.float64)
    stns = [o[4] for o in obs_s]
    xyz = eph.observer_xyz(mjds, stns)
    t_ref = float(np.mean(mjds))
    u0 = np.array([math.cos(math.radians(decs[0])) * math.cos(math.radians(ras[0])),
                   math.cos(math.radians(decs[0])) * math.sin(math.radians(ras[0])),
                   math.sin(math.radians(decs[0]))])
    u1 = np.array([math.cos(math.radians(decs[-1])) * math.cos(math.radians(ras[-1])),
                   math.cos(math.radians(decs[-1])) * math.sin(math.radians(ras[-1])),
                   math.sin(math.radians(decs[-1]))])
    best_bound, best_any = None, None
    for r_try in (max(20.0, r_g - 10.0), max(20.0, r_g - 5.0), r_g, r_g + 5.0, r_g + 10.0):
        p0 = xyz[0] + r_try * u0; p1 = xyz[-1] + r_try * u1
        v0 = (p1 - p0) / max(mjds[-1] - mjds[0], 0.5)
        elk_c = olo.fit_kepler_orbit(mjds, ras, decs, xyz, p0 + v0 * (t_ref - mjds[0]), v0, t_ref)
        if best_any is None or elk_c["rms_arcsec"] < best_any["rms_arcsec"]:
            best_any = elk_c
        if 0.0 < elk_c["a"] < 5000.0 and elk_c["e"] < 0.98:
            if best_bound is None or elk_c["rms_arcsec"] < best_bound["rms_arcsec"]:
                best_bound = elk_c
    seed_elk = best_bound if best_bound is not None else best_any
    return olo.fit_nbody_orbit(
        mjds, ras, decs, xyz, seed_elk["r_fit"], seed_elk["v_fit"], t_ref, eph,
        obs_sigma_as=obs_sigma_as, n_clones=n_clones, seed=seed, bound_prior=bound_prior,
    )


def eval_group_loocv(el_train, hold_rows, eph):
    mjds = np.array([o[0] for o in hold_rows], dtype=np.float64)
    ras = np.array([o[1] for o in hold_rows], dtype=np.float64)
    decs = np.array([o[2] for o in hold_rows], dtype=np.float64)
    stns = [o[4] for o in hold_rows]
    xyz = eph.observer_xyz(mjds, stns)
    pr, pd, _ = olo.predict_sky_nbody(el_train["r_fit"], el_train["v_fit"], el_train["t_ref"], mjds, xyz, eph)
    dra = ((ras - pr + 180.0) % 360.0 - 180.0) * 3600.0 * np.cos(np.radians(decs))
    ddec = (decs - pd) * 3600.0
    rads = np.hypot(dra, ddec)
    return dict(
        n_rows=int(len(hold_rows)),
        mjd_min=round(float(np.min(mjds)), 4),
        mjd_max=round(float(np.max(mjds)), 4),
        group_rms_as=round(float(np.sqrt(np.mean(dra ** 2 + ddec ** 2))), 3),
        max_row_offset_as=round(float(np.max(rads)), 3),
        median_row_offset_as=round(float(np.median(rads)), 3),
        train_a_au=round(float(el_train["a"]), 3),
        train_e=round(float(el_train["e"]), 4),
        train_jac_cond=round(float(el_train["jac_cond"]), 1),
    )


def predict_future_ephem_v3(el, mjd, stn, eph):
    """Full 5,000-clone 5-body N-body propagation with per-clone light time & proper 2D sky ellipses!"""
    xyz_single = eph.observer_xyz(np.array([float(mjd)]), [stn])[0]
    res = olo.predict_sky_nbody_clones(el["r_fit"], el["v_fit"], el["clones"], el["t_ref"], float(mjd), xyz_single, eph)
    res["mjd"] = float(mjd)
    res["utc"] = mjd_to_iso_utc(mjd)
    res["stn"] = stn
    return res


def compute_weight_sensitivity(mpc_obs, ext_obs_with_sig, r_g, mjd_2027, el_eq, eph):
    """Check 2027 X05 nominal sky shift under equal weights vs PSV rms weights vs 0.15/0.30 weighting."""
    all_eq = sorted(mpc_obs + [o[:5] for o in ext_obs_with_sig], key=lambda x: x[0])
    xyz27 = eph.observer_xyz(np.array([float(mjd_2027)]), ["X05"])
    ra0, dec0, _ = olo.predict_sky_nbody(el_eq["r_fit"], el_eq["v_fit"], el_eq["t_ref"], np.array([float(mjd_2027)]), xyz27, eph)
    out = {}
    for lbl, sig_fn in [
        ("hist_0p15_ext_0p30", lambda is_ext, s: 0.30 if is_ext else 0.15),
        ("hist_0p15_ext_psv_rms", lambda is_ext, s: max(s, 0.06) if is_ext else 0.15),
    ]:
        tagged = [(o[:5], False, 0.15) for o in mpc_obs] + [(o[:5], True, o[5]) for o in ext_obs_with_sig]
        tagged.sort(key=lambda z: z[0][0])
        obs_l = [z[0] for z in tagged]
        sigs = [sig_fn(z[1], z[2]) for z in tagged]
        el_w = fit_from_obs(obs_l, r_g, eph, n_clones=200, seed=42, obs_sigma_as=sigs)
        rw, dw, _ = olo.predict_sky_nbody(el_w["r_fit"], el_w["v_fit"], el_w["t_ref"], np.array([float(mjd_2027)]), xyz27, eph)
        sep = math.hypot(((float(rw[0]) - float(ra0[0]) + 180.0) % 360.0 - 180.0) * 3600.0 * math.cos(math.radians(float(dec0[0]))), (float(dw[0]) - float(dec0[0])) * 3600.0)
        out[lbl] = dict(
            shift_2027_x05_as=round(sep, 3),
            a_mjd60000_au=round(float(el_w["elements_mjd60000"]["a"]), 4),
            q_mjd60000_au=round(float(el_w["elements_mjd60000"]["q"]), 4),
        )
    return out


def group_oppositions(obs_list, gap_days=120.0):
    obs_s = sorted(obs_list, key=lambda x: x[0])
    groups = [[obs_s[0]]]
    for o in obs_s[1:]:
        if o[0] - groups[-1][-1][0] > gap_days:
            groups.append([o])
        else:
            groups[-1].append(o)
    return groups


def el_summary(el):
    ce = el["elements_mjd60000"]
    return dict(
        common_epoch_mjd=float(el.get("common_epoch_mjd", 60000.0)),
        a_au=round(float(ce["a"]), 4),
        a_p16_au=round(float(el["a_p16"]), 4),
        a_p50_au=round(float(el["a_p50"]), 4),
        a_p84_au=round(float(el["a_p84"]), 4),
        a_iq68_half_au=round(0.5 * float(el["a_iq68"]), 4),
        a_std_au=round(float(el["a_std"]), 4),
        inv_a_p50_au_inv=round(float(el["inv_a_p50"]), 7),
        inv_a_std_au_inv=round(float(el["inv_a_std"]), 7),
        inv_a_iq68_half_au_inv=round(0.5 * float(el["inv_a_iq68"]), 7),
        q_au=round(float(ce["q"]), 4),
        q_p16_au=round(float(el["q_p16"]), 4),
        q_p84_au=round(float(el["q_p84"]), 4),
        q_iq68_half_au=round(0.5 * float(el["q_iq68"]), 4),
        q_std_au=round(float(el["q_std"]), 4),
        e=round(float(ce["e"]), 5),
        e_iq68_half=round(0.5 * float(el["e_iq68"]), 5),
        inc_deg=round(float(ce["inc"]), 4),
        inc_iq68_half_deg=round(0.5 * float(el["inc_iq68"]), 4),
        node_deg=round(float(ce["node"]), 4),
        argp_deg=round(float(ce["argp"]), 4),
        r_mjd60000_au=round(float(ce["r_now"]), 3),
        t_ref_mjd=round(float(el["t_ref"]), 4),
        n_clones_total=int(el["n_clones_total"]),
        n_bound_clones=int(el["n_bound_clones"]),
        n_unbound_clones=int(el["n_unbound_clones"]),
        bound_fraction=round(float(el["bound_fraction"]), 5),
        rms_arcsec=round(float(el["rms_arcsec"]), 4),
        max_resid_arcsec=round(float(el["max_resid_arcsec"]), 4),
    )


def eval_prospective_holdout_cube(cube_u, hold_meta, full_peak_off, narrow_box_as, wide_box_as):
    """Evaluate a pre-extraction opposition-withheld wide cube blindly in BOTH narrow & wide boxes."""
    # Expected position of the full-MPC detection inside the withheld-track coordinate frame
    exp_e = full_peak_off[0] - hold_meta["shift_east_med_as"]
    exp_n = full_peak_off[1] - hold_meta["shift_north_med_as"]
    exp_in_narrow = (abs(exp_e) <= math.ceil(narrow_box_as / PIX_DECAM) * PIX_DECAM) and (abs(exp_n) <= math.ceil(narrow_box_as / PIX_DECAM) * PIX_DECAM)
    pk_nar, _ = measure_decam_peak(cube_u, None, box_as=narrow_box_as, center_as=(0.0, 0.0))
    pk_wid, _ = measure_decam_peak(cube_u, None, box_as=wide_box_as, center_as=(0.0, 0.0))
    err_nar = math.hypot(pk_nar["dra_as"] - exp_e, pk_nar["ddec_as"] - exp_n)
    err_wid = math.hypot(pk_wid["dra_as"] - exp_e, pk_wid["ddec_as"] - exp_n)
    return dict(
        withheld_opp=hold_meta["withheld_opp"],
        n_train_mpc=hold_meta["n_train_mpc"],
        train_a_au=hold_meta["train_a_au"],
        track_shift_east_med_as=hold_meta["shift_east_med_as"],
        track_shift_north_med_as=hold_meta["shift_north_med_as"],
        expected_target_in_withheld_frame_as=[round(exp_e, 3), round(exp_n, 3)],
        target_inside_narrow_box=bool(exp_in_narrow),
        narrow_box_as=narrow_box_as,
        narrow_blind_peak_snr=pk_nar["snr"],
        narrow_blind_peak_off_as=[pk_nar["dra_as"], pk_nar["ddec_as"]],
        narrow_recovered_target=bool(err_nar <= 1.0 and pk_nar["snr"] >= 4.5),
        wide_box_as=wide_box_as,
        wide_blind_peak_snr=pk_wid["snr"],
        wide_blind_peak_off_as=[pk_wid["dra_as"], pk_wid["ddec_as"]],
        wide_err_to_target_as=round(err_wid, 3),
        wide_recovered_target=bool(err_wid <= 1.0 and pk_wid["snr"] >= 4.5),
    )


def eval_tp120_36day_likelihood_and_splits(au23, recs23, m23_ref, pk_tp23):
    """Compute 2016 TP120 chronological split cross-tests, whole-night LOO, and 36-day track-velocity
    drift sensitivity grid (dv_ra, dv_dec) directly from the 20 frame stamps (Astra R2 §4.2, §5.1)."""
    # 1. Chronological Half-1 (first 10 frames) vs Half-2 (last 10 frames) FREE search + cross-test
    pk_h1_free, sm_h1 = measure_decam_peak(au23[:10], None, box_as=4.5, center_as=(0.0, 0.0), min_frac=0.35)
    pk_h2_free, sm_h2 = measure_decam_peak(au23[10:], None, box_as=4.5, center_as=(0.0, 0.0), min_frac=0.35)
    h1_peak_in_h2 = round(float(sm_h2[pk_h1_free["gy"], pk_h1_free["gx"]]), 3)
    h2_peak_in_h1 = round(float(sm_h1[pk_h2_free["gy"], pk_h2_free["gx"]]), 3)

    # 2. Alternate whole-night cross-tests & whole-night leave-one-night-out minimum
    nights = sorted(set(r["cal"] for r in recs23))
    idx_even_n = [k for k, r in enumerate(recs23) if nights.index(r["cal"]) % 2 == 0]
    idx_odd_n = [k for k, r in enumerate(recs23) if nights.index(r["cal"]) % 2 == 1]
    pk_en, sm_en = measure_decam_peak(au23[idx_even_n], None, box_as=4.5, center_as=(0.0, 0.0), min_frac=0.35)
    pk_on, sm_on = measure_decam_peak(au23[idx_odd_n], None, box_as=4.5, center_as=(0.0, 0.0), min_frac=0.35)
    en_in_on = round(float(sm_on[pk_en["gy"], pk_en["gx"]]), 3)
    on_in_en = round(float(sm_en[pk_on["gy"], pk_on["gx"]]), 3)
    lono_snrs = []
    for n_drop in nights:
        keep_k = [k for k, r in enumerate(recs23) if r["cal"] != n_drop]
        sm_lo, _, _, _, _ = snr_map_and_stats(au23[keep_k], min_frac=0.40)
        lono_snrs.append(float(sm_lo[pk_tp23["gy"], pk_tp23["gx"]]))

    # 3. 36-day track-velocity drift grid (dv_ra, dv_dec) AND genuine 4D Gaussian linear inverse-variance
    # profile log-likelihood surface Delta(-2 ln L)(dRA_0, dDec_0, dv_RA, dv_Dec) (Astra R3 §5, §10 Req 1)!
    dt_days = np.array([r["mjd_mid"] - m23_ref for r in recs23], dtype=np.float64)
    vel_grid = []
    best_snr_v, best_dv = -1.0, (0.0, 0.0)
    shifts_ra, shifts_dec = [], []
    for dv_ra in (-0.06, -0.03, 0.0, 0.03, 0.06):
        for dv_dec in (-0.06, -0.03, 0.0, 0.03, 0.06):
            shifted = np.empty_like(au23, dtype=np.float32)
            for k in range(len(au23)):
                dx_px = -(dv_ra * dt_days[k]) / PIX_DECAM
                dy_px = (dv_dec * dt_days[k]) / PIX_DECAM
                valid = np.isfinite(au23[k]).astype(np.float32)
                s_num = nd_shift(np.nan_to_num(au23[k], nan=0.0), (-dy_px, -dx_px), order=1, mode="constant", cval=0.0)
                s_den = nd_shift(valid, (-dy_px, -dx_px), order=1, mode="constant", cval=0.0)
                shifted[k] = np.where(s_den > 0.85, s_num / np.maximum(s_den, 1e-6), np.nan)
            pk_v, _ = measure_decam_peak(shifted, None, box_as=4.5, center_as=(0.0, 0.0), min_frac=0.40)
            vel_grid.append(dict(dv_ra_as_day=dv_ra, dv_dec_as_day=dv_dec, snr=pk_v["snr"], dra_as=pk_v["dra_as"], ddec_as=pk_v["ddec_as"]))
            if pk_v["snr"] > best_snr_v:
                best_snr_v = pk_v["snr"]; best_dv = (dv_ra, dv_dec)
            if pk_v["snr"] >= pk_tp23["snr"] - 1.0:
                shifts_ra.append(pk_v["dra_as"] - pk_tp23["dra_as"])
                shifts_dec.append(pk_v["ddec_as"] - pk_tp23["ddec_as"])
    sig_span_ra = float(np.std(shifts_ra)) if len(shifts_ra) >= 2 else 0.05
    sig_span_dec = float(np.std(shifts_dec)) if len(shifts_dec) >= 2 else 0.05

    # Genuine 4D linear Gaussian PSF-matched log-likelihood around nominal detection (x0, y0, dv_ra, dv_dec)
    half = au23.shape[1] // 2
    yy_l, xx_l = np.mgrid[-half:half + 1, -half:half + 1]
    rr_l = np.hypot(xx_l, yy_l)
    ann_l = (rr_l >= 14.0) & (rr_l <= half - 4.0)
    # Build normalized per-frame matched-filter maps and exact per-frame annular MAD noise sigmas
    mf_maps = []
    mf_sigs = []
    for k in range(len(au23)):
        fr = np.nan_to_num(au23[k].astype(np.float64), nan=0.0)
        val_k = np.isfinite(au23[k]).astype(np.float64)
        sm_f = gaussian_filter(fr, 1.45)
        sm_w = gaussian_filter(val_k, 1.45)
        m_k = np.where(sm_w > 0.5, sm_f / np.maximum(sm_w, 1e-6), np.nan)
        ann_vals = m_k[ann_l & np.isfinite(m_k)]
        med_k = float(np.median(ann_vals))
        sig_k = float(1.4826 * np.median(np.abs(ann_vals - med_k)))
        mf_maps.append(np.nan_to_num(m_k - med_k, nan=0.0))
        mf_sigs.append(max(sig_k, 1e-3))
    mf_maps = np.array(mf_maps, dtype=np.float64)
    inv_v = 1.0 / (np.array(mf_sigs, dtype=np.float64) ** 2)

    def neg2_lnL_4d(p4):
        """Linear inverse-variance matched-filter -2 ln(L / L_null) = -max(0, F_hat)^2 / Var(F_hat)."""
        dra0, ddec0, dvra, dvdec = p4
        num, den = 0.0, 0.0
        for k in range(len(au23)):
            xk = half - (dra0 + dvra * dt_days[k]) / PIX_DECAM
            yk = half + (ddec0 + dvdec * dt_days[k]) / PIX_DECAM
            if 5.0 <= xk < 2 * half - 5.0 and 5.0 <= yk < 2 * half - 5.0:
                val = float(map_coordinates_bilinear(mf_maps[k], yk, xk))
                num += val * inv_v[k]
                den += inv_v[k]
        if den <= 0.0 or num <= 0.0:
            return 0.0
        return -(num * num) / den

    # Evaluate exact finite-difference Hessian of -2 ln L at the maximum-likelihood 4D peak!
    p_init = np.array([pk_tp23["dra_as"], pk_tp23["ddec_as"], 0.0, 0.0], dtype=np.float64)
    # Fine grid search around p_init to find exact linear MLE
    best_p4 = p_init.copy()
    best_val = neg2_lnL_4d(best_p4)
    for da in np.linspace(-0.4, 0.4, 9):
        for dd in np.linspace(-0.4, 0.4, 9):
            for dva in (-0.04, -0.02, 0.0, 0.02, 0.04):
                for dvd in (-0.04, -0.02, 0.0, 0.02, 0.04):
                    pt = p_init + np.array([da, dd, dva, dvd])
                    v = neg2_lnL_4d(pt)
                    if v < best_val:
                        best_val = v; best_p4 = pt
    # Numerical Hessian of f(p) = -2 ln L (so Fisher matrix = 0.5 * H, Cov = 2 * H^-1)
    steps = np.array([0.08, 0.08, 0.008, 0.008], dtype=np.float64)
    H = np.zeros((4, 4), dtype=np.float64)
    f0 = neg2_lnL_4d(best_p4)
    for i in range(4):
        ei = np.zeros(4); ei[i] = steps[i]
        H[i, i] = (neg2_lnL_4d(best_p4 + ei) - 2.0 * f0 + neg2_lnL_4d(best_p4 - ei)) / (steps[i] ** 2)
        for j in range(i + 1, 4):
            ej = np.zeros(4); ej[j] = steps[j]
            hij = (
                neg2_lnL_4d(best_p4 + ei + ej) - neg2_lnL_4d(best_p4 + ei - ej)
                - neg2_lnL_4d(best_p4 - ei + ej) + neg2_lnL_4d(best_p4 - ei - ej)
            ) / (4.0 * steps[i] * steps[j])
            H[i, j] = H[j, i] = hij
    # Symmetrize & invert positive-definite Fisher matrix I = 0.5 * H
    fish = 0.5 * 0.5 * (H + H.T)
    ev_f, evec_f = np.linalg.eigh(fish)
    ev_f_pos = np.maximum(ev_f, 1e-6)
    cov_4d = (evec_f * (1.0 / ev_f_pos)[None, :]) @ evec_f.T
    sd_4d = np.sqrt(np.maximum(np.diag(cov_4d), 1e-12))
    rho_ra_vra = float(cov_4d[0, 2] / (sd_4d[0] * sd_4d[2]))
    rho_dec_vdec = float(cov_4d[1, 3] / (sd_4d[1] * sd_4d[3]))
    rho_ra_dec = float(cov_4d[0, 1] / (sd_4d[0] * sd_4d[1]))

    return dict(
        n_nights=len(nights),
        span_days=round(float(max(r["mjd_mid"] for r in recs23) - min(r["mjd_mid"] for r in recs23)), 3),
        half1_free_max=dict(snr=pk_h1_free["snr"], dra_as=pk_h1_free["dra_as"], ddec_as=pk_h1_free["ddec_as"], forced_snr_in_half2=h1_peak_in_h2),
        half2_free_max=dict(snr=pk_h2_free["snr"], dra_as=pk_h2_free["dra_as"], ddec_as=pk_h2_free["ddec_as"], forced_snr_in_half1=h2_peak_in_h1),
        alt_night_cross_snrs=dict(even_nights_peak_in_odd=en_in_on, odd_nights_peak_in_even=on_in_en),
        leave_one_night_out_min_snr=round(min(lono_snrs), 3),
        velocity_profile_best_dv_as_day=list(best_dv),
        velocity_profile_best_snr=round(best_snr_v, 3),
        track_rate_centroid_dispersion_as=dict(ra=round(sig_span_ra, 4), dec=round(sig_span_dec, 4)),
        linear_gaussian_4d_likelihood=dict(
            model="Linear inverse-variance PSF-matched Gaussian log-likelihood over 20 frames (conditional on MPC track frame; A.E1 diagnostic)",
            mle_params_dra_ddec_dvra_dvdec=[round(float(x), 4) for x in best_p4],
            delta_2lnL_at_mle=round(float(-f0), 2),
            sigma_1d_marginalized=dict(
                dra_as=round(float(sd_4d[0]), 4), ddec_as=round(float(sd_4d[1]), 4),
                dv_ra_as_day=round(float(sd_4d[2]), 4), dv_dec_as_day=round(float(sd_4d[3]), 4),
            ),
            correlations=dict(
                rho_dra_dvra=round(rho_ra_vra, 3),
                rho_ddec_dvdec=round(rho_dec_vdec, 3),
                rho_dra_ddec=round(rho_ra_dec, 3),
            ),
            cov_4x4=[[round(float(cov_4d[i, j]), 6) for j in range(4)] for i in range(4)],
        ),
        velocity_profile_grid=vel_grid,
    )


def map_coordinates_bilinear(arr2d, y, x):
    """Exact pure-NumPy bilinear sample on 2D array."""
    ix, iy = int(math.floor(x)), int(math.floor(y))
    fx, fy = x - ix, y - iy
    return (
        arr2d[iy, ix] * (1.0 - fx) * (1.0 - fy)
        + arr2d[iy, ix + 1] * fx * (1.0 - fy)
        + arr2d[iy + 1, ix] * (1.0 - fx) * fy
        + arr2d[iy + 1, ix + 1] * fx * fy
    )


def measure_hsc_stamp(stk, half=25, box_px=5, sigma_psf=2.0):
    sm = gaussian_filter(np.nan_to_num(stk.astype(np.float64), nan=0.0), sigma_psf)
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
    rr = np.hypot(xx, yy)
    ann = sm[(rr >= 12) & (rr <= half - 2)]
    med = float(np.median(ann))
    mad = float(1.4826 * np.median(np.abs(ann - med)))
    snr_m = (sm - med) / max(mad, 1e-9)
    sub = snr_m[half - box_px:half + box_px + 1, half - box_px:half + box_px + 1]
    py, px = np.unravel_index(np.argmax(sub), sub.shape)
    gy, gx = half - box_px + int(py), half - box_px + int(px)
    bg_f = float(np.nanmedian(stk[(rr >= 12) & (rr <= half - 2)])) if np.any(np.isfinite(stk[(rr >= 12) & (rr <= half - 2)])) else 0.0
    ap = np.nan_to_num(stk[gy - 4:gy + 5, gx - 4:gx + 5] - bg_f, nan=0.0)
    flx_tot = float(np.sum(ap)) / 0.9516
    pk_snr = float(snr_m[gy, gx])
    mag = round(27.0 - 2.5 * math.log10(flx_tot), 3) if flx_tot > 0 else None
    mag_err = round(1.0857 / max(pk_snr, 1.0), 3) if mag is not None else None
    return dict(snr=round(pk_snr, 3), snr_center=round(float(snr_m[half, half]), 3), mag_ab=mag, mag_err=mag_err), snr_m


def run_pillar2(eph, meta, stamps, gv0):
    rg_map = {"2015 UH87": 82.0, "2016 TP120": 60.0, "2023 PW4": 75.0}
    mpc_fits, horizons_hist_chk, horizons_2027_chk = {}, {}, {}
    for des, rg in rg_map.items():
        el_m = fit_from_obs(meta["objects"][des]["mpc_obs"], rg, eph, n_clones=5000, seed=42)
        mpc_fits[des] = el_m
        for bucket, gkey, site in [
            (horizons_hist_chk, "horizons_historical_w84", "W84"),
            (horizons_2027_chk, "horizons_2027_x05_mpc_arc", "X05"),
        ]:
            href = gv0.get(gkey, {}).get(des, {})
            if "ra_deg" in href:
                mjd_h = float(href["mjd_utc"])
                xyz_h = eph.observer_xyz(np.array([mjd_h]), [site])
                pr, pd, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([mjd_h]), xyz_h, eph)
                dra = ((float(pr[0]) - float(href["ra_deg"]) + 180.0) % 360.0 - 180.0) * 3600.0 * math.cos(math.radians(float(href["dec_deg"])))
                ddec = (float(pd[0]) - float(href["dec_deg"])) * 3600.0
                bucket[des] = dict(
                    mjd_utc=mjd_h, site=site,
                    jpl_ra_deg=href["ra_deg"], jpl_dec_deg=href["dec_deg"],
                    jpl_smaa_3sig_as=href.get("smaa_3sig_as"),
                    offline_minus_jpl_ra_as=round(dra, 3), offline_minus_jpl_dec_as=round(ddec, 3),
                    sep_as=round(math.hypot(dra, ddec), 3),
                )

    out_objs, plot_cache, states_60000 = {}, {}, {}
    ades_w84_rows, exposure_ledger = [], []
    hold_meta_all = meta.get("prospective_holdout_tracks", {})

    # =========================================================================
    # 1. 2015 UH87 (2024_r single-night detections + blind shams + hold-2019!)
    # =========================================================================
    des = "2015 UH87"
    el_m = mpc_fits[des]
    ep_uh = meta["objects"][des]["epochs"]["2024_r"]
    recs = ep_uh["receipts"]
    au = stamps["uh87_2024_stamps_u"]; af = stamps["uh87_2024_stamps_flx"]
    fm_uh = np.array([r["mjd_mid"] for r in recs], dtype=np.float64)
    pr_chk, pd_chk, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], fm_uh, eph.observer_xyz(fm_uh, ["W84"] * len(fm_uh)), eph)
    track_sync_uh = float(np.max(np.hypot(((pr_chk - np.array([r["pra"] for r in recs]) + 180) % 360 - 180) * 3600 * np.cos(np.radians(pd_chk)), (pd_chk - np.array([r["pdec"] for r in recs])) * 3600)))

    pk_uh, smap_uh = measure_decam_peak(au, af, box_as=6.5, center_as=(0.0, 0.0))
    np_uh, smap_uh_np = eval_null_stats(stamps["uh87_2024_ctrl_p"], 6.5)
    nm_uh, smap_uh_nm = eval_null_stats(stamps["uh87_2024_ctrl_m"], 6.5)
    off_uh, smap_uh_off = eval_off_sky_controls(stamps["uh87_2024_off_sky_stamps"])

    by_cal = {}
    for k_i, r in enumerate(recs):
        by_cal.setdefault(r["cal"], []).append(k_i)

    uh_p_items = [{**m, "arr_u": stamps[f"uh87_2024_sham_plant{i}_u"], "arr_flx": stamps[f"uh87_2024_sham_plant{i}_flx"]} for i, m in enumerate(ep_uh["sham_planted_meta"])]
    uh_e_items = [{**m, "arr_u": stamps[f"uh87_2024_sham_empty{i}_u"]} for i, m in enumerate(ep_uh["sham_empty_meta"])]
    uh_gate_ctx = dict(eph=eph, mpc_obs=meta["objects"][des]["mpc_obs"], el_m=el_m, r_g=82.0, m_ref=float(np.mean(fm_uh)), by_cal=by_cal, recs=recs, n_expected=len(recs))
    inj_uh = eval_randomized_blind_shams(uh_p_items, uh_e_items, science_box_as=6.5, seed=101, expected_full_frames=len(recs), orbit_gate_ctx=uh_gate_ctx)
    per_night_uh, promoted_obs_uh, promoted_obs_uh_sig = [], [], []
    best_single_night_idx, best_single_night_snr = None, -1.0
    for cal, idxs in sorted(by_cal.items()):
        pk_n, sm_n = measure_decam_peak(au[idxs], af[idxs], box_as=1.3, center_as=(pk_uh["dra_as"], pk_uh["ddec_as"]), min_frac=0.5)
        recs_n = [recs[i] for i in idxs]
        m_n = float(np.mean([r["mjd_mid"] for r in recs_n]))
        span_hr = (max(r["mjd_mid"] for r in recs_n) - min(r["mjd_mid"] for r in recs_n)) * 24.0
        sol_alt = eph.solar_altitude_deg(m_n, "W84")
        pr_n, pd_n, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m_n]), eph.observer_xyz(np.array([m_n]), ["W84"]), eph)
        ra_n = float(pr_n[0]) + pk_n["dra_as"] / (3600.0 * math.cos(math.radians(float(pd_n[0]))))
        dec_n = float(pd_n[0]) + pk_n["ddec_as"] / 3600.0
        rms_ra, rms_dc = compute_row_astrom_sigma(pk_n["snr"], recs_n, m_n)
        promoted = (pk_n["snr"] >= 4.5 and sol_alt < -18.0)
        n_entry = dict(
            cal=cal, n_frames=len(idxs), mjd_utc=round(m_n, 7), span_hr=round(span_hr, 3),
            solar_alt_deg=round(sol_alt, 2), snr=pk_n["snr"],
            dra_as=pk_n["dra_as"], ddec_as=pk_n["ddec_as"],
            ra_deg=round(ra_n, 6), dec_deg=round(dec_n, 6),
            rmsRA=rms_ra, rmsDec=rms_dc, mag_ab=pk_n["mag_ab"], mag_err=pk_n["mag_err"],
            promoted_to_orbit_and_ades=bool(promoted),
            expnums=[r["expnum"] for r in recs_n],
        )
        per_night_uh.append(n_entry)
        if promoted:
            assert sol_alt < -18.0
            promoted_obs_uh.append([m_n, ra_n, dec_n, pk_n["mag_ab"], "W84"])
            promoted_obs_uh_sig.append([m_n, ra_n, dec_n, pk_n["mag_ab"], "W84", rms_ra])
            row_id = f"W84-UH87-{cal}"
            ades_w84_rows.append(dict(
                row_id=row_id, provID="2015 UH87", trkSub="", stn="W84",
                mjd=m_n, ra=ra_n, dec=dec_n, rmsRA=rms_ra, rmsDec=rms_dc,
                astCat="Gaia3", mag=pk_n["mag_ab"], rmsMag=pk_n["mag_err"], band="r", photCat="PS1",
                notes="K" if len(idxs) > 1 else "",
                remarks=f"Single-night DECam r ({len(idxs)}f, span={span_hr:.2f}h, EXPNUM={','.join(str(r['expnum']) for r in recs_n)}) Gaia DR3 tied",
            ))
            exposure_ledger.append(dict(
                row_id=row_id, provID="2015 UH87", stn="W84", obsTime=mjd_to_iso_utc(m_n),
                solar_alt_deg=round(sol_alt, 2), n_exposures=len(idxs), span_hr=round(span_hr, 3),
                exposures=[dict(file=r["file"], sha256=r["sha256"], expnum=r["expnum"], mjd_mid=r["mjd_mid"], flt=r["flt"], solar_alt_deg=r["solar_alt_deg"], gaia_tie=r["gaia_tie"]) for r in recs_n],
            ))
        if pk_n["snr"] > best_single_night_snr:
            best_single_night_snr = pk_n["snr"]
            best_single_night_idx = (cal, idxs, pk_n, sm_n)

    el_uh_f = fit_from_obs(meta["objects"][des]["mpc_obs"] + promoted_obs_uh, 82.0, eph, n_clones=5000, seed=42)
    for ne in per_night_uh:
        if ne["promoted_to_orbit_and_ades"]:
            pr_f, pd_f, _ = olo.predict_sky_nbody(el_uh_f["r_fit"], el_uh_f["v_fit"], el_uh_f["t_ref"], np.array([ne["mjd_utc"]]), eph.observer_xyz(np.array([ne["mjd_utc"]]), ["W84"]), eph)
            ne["postfit_omc_ra_as"] = round(((ne["ra_deg"] - float(pr_f[0]) + 180.0) % 360.0 - 180.0) * 3600.0 * math.cos(math.radians(ne["dec_deg"])), 3)
            ne["postfit_omc_dec_as"] = round((ne["dec_deg"] - float(pd_f[0])) * 3600.0, 3)

    all_uh_obs = sorted(meta["objects"][des]["mpc_obs"] + promoted_obs_uh, key=lambda x: x[0])
    grps_uh_all = group_oppositions(all_uh_obs)
    loocv_uh_all = {}
    for gi, g in enumerate(grps_uh_all):
        yr_lbl = f"opp_{gi+1}_{mjd_to_iso_utc(g[0][0])[:4]}"
        train_g = [o for gj, og in enumerate(grps_uh_all) if gj != gi for o in og]
        el_tr = fit_from_obs(train_g, 82.0, eph, n_clones=300, seed=42)
        loocv_uh_all[yr_lbl] = eval_group_loocv(el_tr, g, eph)
    grps_uh_mpc = group_oppositions(meta["objects"][des]["mpc_obs"])
    rest_uh_mpc = [o for g in grps_uh_mpc[1:] for o in g]
    el_uh_h15_unconst = fit_from_obs(rest_uh_mpc, 82.0, eph, n_clones=300, seed=42, bound_prior=False)
    el_uh_h15_bound = fit_from_obs(rest_uh_mpc, 82.0, eph, n_clones=300, seed=42, bound_prior=True)
    loocv_uh_h15_comp = dict(
        mpc_rest_unconstrained=eval_group_loocv(el_uh_h15_unconst, grps_uh_mpc[0], eph),
        mpc_rest_bound_competitor=eval_group_loocv(el_uh_h15_bound, grps_uh_mpc[0], eph),
        with_2024_decam=loocv_uh_all[f"opp_1_{mjd_to_iso_utc(grps_uh_all[0][0][0])[:4]}"],
    )
    prosp_uh19 = eval_prospective_holdout_cube(stamps["uh87_hold2019_2024_stamps_u"], hold_meta_all["2015 UH87_hold2019"], (pk_uh["dra_as"], pk_uh["ddec_as"]), 6.5, 12.0)
    prosp_uh19["n_frames_expected"] = hold_meta_all["2015 UH87_hold2019"].get("n_frames_expected", 20)
    prosp_uh19["n_frames_kept"] = hold_meta_all["2015 UH87_hold2019"].get("n_frames_kept", int(len(stamps["uh87_hold2019_2024_stamps_u"])))
    prosp_uh19["dropped_exposures"] = hold_meta_all["2015 UH87_hold2019"].get("dropped_exposures", [])
    prosp_uh15_bnd = None
    if "uh87_hold2015_bnd_2024_stamps_u" in stamps and "2015 UH87_hold2015_bound" in hold_meta_all:
        hm15 = hold_meta_all["2015 UH87_hold2015_bound"]
        pk15_b, _ = measure_decam_peak(stamps["uh87_hold2015_bnd_2024_stamps_u"], None, box_as=12.0, center_as=(0.0, 0.0))
        prosp_uh15_bnd = dict(
            withheld_opp="2015_bound_rival", n_train_mpc=hm15["n_train_mpc"], train_a_au=hm15["train_a_au"],
            track_shift_east_med_as=hm15["shift_east_med_as"], track_shift_north_med_as=hm15["shift_north_med_as"],
            n_frames_kept=hm15["n_frames_kept"], n_frames_expected=hm15["n_frames_expected"],
            wide_box_as=12.0, wide_blind_peak_snr=pk15_b["snr"],
            note="Omitting 2015 shifts even the bound e<=0.98 rival >360\" east in 2024 (outside any narrow or +/-12\" blind box), confirming zero blind recovery on the bound rival track.",
        )
    wt_uh = compute_weight_sensitivity(meta["objects"][des]["mpc_obs"], promoted_obs_uh_sig, 82.0, 61655.0, el_uh_f, eph)

    states_60000[des] = (el_uh_f["r_60000"], el_uh_f["v_60000"])
    r24_uh, _ = olo.nbody_propagate(el_uh_f["r_fit"], el_uh_f["v_fit"], el_uh_f["t_ref"], np.array([promoted_obs_uh[len(promoted_obs_uh)//2][0], 61200.0]), eph)
    uh_sols = [ne["solar_alt_deg"] for ne in per_night_uh if ne["promoted_to_orbit_and_ades"]]
    uh_prom_mjds = [ne["mjd_utc"] for ne in per_night_uh if ne["promoted_to_orbit_and_ades"]]
    out_objs[des] = dict(
        track_sync_max_diff_as=round(track_sync_uh, 6),
        gaia_tie_med_1d_rms_mas=round(float(np.median([0.5 * (r["gaia_tie"]["rms_dra_as"] + r["gaia_tie"]["rms_ddec_as"]) * 1000.0 for r in recs if r.get("gaia_tie")])), 1),
        gaia_tie_med_quad_rms_mas=round(float(np.median([math.hypot(r["gaia_tie"]["rms_dra_as"], r["gaia_tie"]["rms_ddec_as"]) * 1000.0 / math.sqrt(2.0) for r in recs if r.get("gaia_tie")])), 1),
        r_epoch_bary_au=round(float(np.linalg.norm(r24_uh[0])), 3),
        r_2026_bary_au=round(float(np.linalg.norm(r24_uh[1])), 3),
        mpc_n_obs=len(meta["objects"][des]["mpc_obs"]),
        mpc_n_oppositions=len(grps_uh_mpc),
        extended_n_oppositions=len(grps_uh_all),
        n_promoted_2024_single_nights=len(promoted_obs_uh),
        n_promoted_2024_frames=sum(ne["n_frames"] for ne in per_night_uh if ne["promoted_to_orbit_and_ades"]),
        search_span_2024_days=round(float(fm_uh[-1] - fm_uh[0]), 1),
        promoted_2024_arc_span_days=round(float(max(uh_prom_mjds) - min(uh_prom_mjds)), 1),
        promoted_solar_alt_range_deg=[round(min(uh_sols), 2), round(max(uh_sols), 2)],
        arc_span_yr=round((promoted_obs_uh[-1][0] - meta["objects"][des]["mpc_obs"][0][0]) / 365.25, 2),
        decam_2024_r_full_stack=pk_uh,
        per_night_2024_ledger=per_night_uh,
        shifted_nulls=dict(plus_26as=np_uh, minus_26as=nm_uh),
        off_sky_controls=off_uh,
        blind_sham_injections=inj_uh,
        orbit_mpc_only=el_summary(el_m),
        orbit_mpc_plus_decam=el_summary(el_uh_f),
        shrinkage_common_epoch_a_iq68=round(el_m["a_iq68"] / max(el_uh_f["a_iq68"], 1e-9), 2),
        shrinkage_common_epoch_inv_a_std=round(el_m["inv_a_std"] / max(el_uh_f["inv_a_std"], 1e-12), 2),
        shrinkage_common_epoch_q_iq68=round(el_m["q_iq68"] / max(el_uh_f["q_iq68"], 1e-9), 2),
        loocv_all_oppositions=loocv_uh_all,
        loocv_hold2015_competitor_comparison=loocv_uh_h15_comp,
        prospective_holdout_track_tests={"hold2019": prosp_uh19, "hold2015_bound_rival": prosp_uh15_bnd},
        weight_sensitivity_2027_x05=wt_uh,
        prediction_2027_opp=predict_future_ephem_v3(el_uh_f, 61655.0, "X05", eph),
        n_raw_receipts=len(recs),
    )
    worst_uh_null_map = smap_uh_np if np_uh["max_snr"] >= nm_uh["max_snr"] else smap_uh_nm
    plot_cache[des] = dict(
        smap_main=smap_uh, pk_main=pk_uh,
        smap_alt=best_single_night_idx[3],
        alt_lbl=f"Single Night {best_single_night_idx[0]}\n({len(best_single_night_idx[1])}f, S/N={best_single_night_idx[2]['snr']:.2f})",
        smap_off=smap_uh_off, off_meta=off_uh,
        smap_null=worst_uh_null_map,
        null_lbl=f"2024 r (+/-{np_uh['effective_box_halfwidth_as']:.2f}\"):\n+26\"={np_uh['max_snr']:.2f} | -26\"={nm_uh['max_snr']:.2f}",
        el_m=el_m, el_f=el_uh_f, inj_plot=inj_uh,
    )

    # =========================================================================
    # 2. 2016 TP120 (5-opp archival link + 36-day track-velocity likelihood + hold-2020/2019!)
    # =========================================================================
    des = "2016 TP120"
    el_m = mpc_fits[des]
    ep23 = meta["objects"][des]["epochs"]["2023_rzi"]
    recs23 = ep23["receipts"]
    au23 = stamps["tp120_2023_rzi_stamps_u"]; af23 = stamps["tp120_2023_rzi_stamps_flx"]
    fm_tp = np.array([r["mjd_mid"] for r in recs23], dtype=np.float64)
    pr_chk, pd_chk, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], fm_tp, eph.observer_xyz(fm_tp, ["W84"] * len(fm_tp)), eph)
    track_sync_tp = float(np.max(np.hypot(((pr_chk - np.array([r["pra"] for r in recs23]) + 180) % 360 - 180) * 3600 * np.cos(np.radians(pd_chk)), (pd_chk - np.array([r["pdec"] for r in recs23])) * 3600)))

    pk_tp23, smap_tp23 = measure_decam_peak(au23, af23, box_as=4.5, center_as=(0.0, 0.0))
    np_tp23, smap_tp23_np = eval_null_stats(stamps["tp120_2023_rzi_ctrl_p"], 4.5)
    nm_tp23, smap_tp23_nm = eval_null_stats(stamps["tp120_2023_rzi_ctrl_m"], 4.5)
    off_tp23, smap_tp23_off = eval_off_sky_controls(stamps["tp120_2023_rzi_off_sky_stamps"])

    m23_mean = float(np.mean(fm_tp))
    k_ref23 = int(np.argmin(np.abs(fm_tp - m23_mean)))
    ref_rec23 = recs23[k_ref23]
    m23_ref = float(ref_rec23["mjd_mid"])
    sol_alt_tp23 = eph.solar_altitude_deg(m23_ref, "W84")
    assert sol_alt_tp23 < -18.0

    tp_p_items = [{**m, "arr_u": stamps[f"tp120_2023_rzi_sham_plant{i}_u"], "arr_flx": stamps[f"tp120_2023_rzi_sham_plant{i}_flx"]} for i, m in enumerate(ep23["sham_planted_meta"])]
    tp_e_items = [{**m, "arr_u": stamps[f"tp120_2023_rzi_sham_empty{i}_u"]} for i, m in enumerate(ep23["sham_empty_meta"])]
    tp_gate_ctx = dict(eph=eph, mpc_obs=meta["objects"][des]["mpc_obs"], el_m=el_m, r_g=60.0, m_ref=m23_ref)
    inj_tp = eval_randomized_blind_shams(tp_p_items, tp_e_items, science_box_as=4.5, seed=202, expected_full_frames=len(recs23), orbit_gate_ctx=tp_gate_ctx)

    gx_tp, gy_tp = pk_tp23["gx"], pk_tp23["gy"]
    band_sed_tp = {"g": measure_forced_at_pixel(stamps["tp120_2023_g_stamps_u"], stamps["tp120_2023_g_stamps_flx"], gx_tp, gy_tp)}
    for bnd in ("r", "i", "z"):
        idxs = [k for k, r in enumerate(recs23) if r["flt"] == bnd]
        if idxs:
            band_sed_tp[bnd] = measure_forced_at_pixel(au23[idxs], af23[idxs], gx_tp, gy_tp)

    # Chronological splits + 36-day track-velocity profile likelihood & axis-specific span-correlation sigma!
    tp_lik = eval_tp120_36day_likelihood_and_splits(au23, recs23, m23_ref, pk_tp23)
    span_sig_ra = tp_lik["track_rate_centroid_dispersion_as"]["ra"]
    span_sig_dec = tp_lik["track_rate_centroid_dispersion_as"]["dec"]

    pr23, pd23, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m23_ref]), eph.observer_xyz(np.array([m23_ref]), ["W84"]), eph)
    ra23 = float(pr23[0]) + pk_tp23["dra_as"] / (3600.0 * math.cos(math.radians(float(pd23[0]))))
    dec23 = float(pd23[0]) + pk_tp23["ddec_as"] / 3600.0
    rms_ra_tp, rms_dc_tp = compute_row_astrom_sigma(pk_tp23["snr"], recs23, m23_ref, extra_span_sigma_ra_as=span_sig_ra, extra_span_sigma_dec_as=span_sig_dec)
    obs23_tp = [m23_ref, ra23, dec23, band_sed_tp["r"]["mag_ab"], "W84"]
    row_id_tp = "W84-TP120-2023rzi"
    ades_w84_rows.append(dict(
        row_id=row_id_tp, provID="2016 TP120", trkSub="", stn="W84",
        mjd=m23_ref, ra=ra23, dec=dec23, rmsRA=rms_ra_tp, rmsDec=rms_dc_tp,
        astCat="Gaia3", mag=band_sed_tp["r"]["mag_ab"], rmsMag=band_sed_tp["r"]["mag_err"], band="r", photCat="PS1",
        notes="K",
        remarks=f"20-exposure DECam rzi track normal point (36.01d span) eval at night EXPNUM={ref_rec23['expnum']} Gaia DR3 tied",
    ))
    exposure_ledger.append(dict(
        row_id=row_id_tp, provID="2016 TP120", stn="W84", obsTime=mjd_to_iso_utc(m23_ref),
        solar_alt_deg=round(sol_alt_tp23, 2), n_exposures=len(recs23),
        span_days=round(float(fm_tp[-1] - fm_tp[0]), 3),
        reference_expnum=ref_rec23["expnum"],
        normal_point_epoch_note="Evaluated on MPC-only track at contributing night exposure nearest unweighted mean (0.98d before mean); rmsRA/rmsDec includes 36-day velocity-profile dispersion.",
        exposures=[dict(file=r["file"], sha256=r["sha256"], expnum=r["expnum"], mjd_mid=r["mjd_mid"], flt=r["flt"], solar_alt_deg=r["solar_alt_deg"], gaia_tie=r["gaia_tie"]) for r in recs23],
    ))

    el_tp_f = fit_from_obs(meta["objects"][des]["mpc_obs"] + [obs23_tp], 60.0, eph, n_clones=5000, seed=42)

    pk_tp22, _ = measure_decam_peak(stamps["tp120_2022_rzg_stamps_u"], stamps["tp120_2022_rzg_stamps_flx"], box_as=2.5, center_as=(0.0, 0.0))
    np_tp22, _ = eval_null_stats(stamps["tp120_2022_rzg_ctrl_p"], 2.5)
    nm_tp22, _ = eval_null_stats(stamps["tp120_2022_rzg_ctrl_m"], 2.5)
    off_tp22, _ = eval_off_sky_controls(stamps["tp120_2022_rzg_off_sky_stamps"])
    pk_tp15, _ = measure_decam_peak(stamps["tp120_2015_rizg_stamps_u"], stamps["tp120_2015_rizg_stamps_flx"], box_as=2.5, center_as=(0.0, 0.0))
    np_tp15, _ = eval_null_stats(stamps["tp120_2015_rizg_ctrl_p"], 2.5)
    nm_tp15, _ = eval_null_stats(stamps["tp120_2015_rizg_ctrl_m"], 2.5)

    all_tp_obs = sorted(meta["objects"][des]["mpc_obs"] + [obs23_tp], key=lambda x: x[0])
    grps_tp_all = group_oppositions(all_tp_obs)
    grps_tp_mpc = group_oppositions(meta["objects"][des]["mpc_obs"])
    loocv_tp_all = {}
    for gi, g in enumerate(grps_tp_all):
        yr_lbl = f"opp_{gi+1}_{mjd_to_iso_utc(g[0][0])[:4]}"
        train_g = [o for gj, og in enumerate(grps_tp_all) if gj != gi for o in og]
        el_tr = fit_from_obs(train_g, 60.0, eph, n_clones=300, seed=42)
        loocv_tp_all[yr_lbl] = eval_group_loocv(el_tr, g, eph)

    prosp_tp20 = eval_prospective_holdout_cube(stamps["tp120_hold2020_2023_stamps_u"], hold_meta_all["2016 TP120_hold2020"], (pk_tp23["dra_as"], pk_tp23["ddec_as"]), 4.5, 8.5)
    prosp_tp19 = eval_prospective_holdout_cube(stamps["tp120_hold2019_2023_stamps_u"], hold_meta_all["2016 TP120_hold2019"], (pk_tp23["dra_as"], pk_tp23["ddec_as"]), 4.5, 8.5)
    wt_tp = compute_weight_sensitivity(meta["objects"][des]["mpc_obs"], [obs23_tp + [rms_ra_tp]], 60.0, 61715.0, el_tp_f, eph)

    states_60000[des] = (el_tp_f["r_60000"], el_tp_f["v_60000"])
    tp_clone_names = []
    for ci in range(12):
        cname = f"tp120_clone_{ci:02d}"
        states_60000[cname] = (el_tp_f["clones_60000_r"][ci * 100], el_tp_f["clones_60000_v"][ci * 100])
        tp_clone_names.append(cname)

    r23_tp, _ = olo.nbody_propagate(el_tp_f["r_fit"], el_tp_f["v_fit"], el_tp_f["t_ref"], np.array([m23_ref, 61200.0]), eph)
    out_objs[des] = dict(
        track_sync_max_diff_as=round(track_sync_tp, 6),
        gaia_tie_med_1d_rms_mas=round(float(np.median([0.5 * (r["gaia_tie"]["rms_dra_as"] + r["gaia_tie"]["rms_ddec_as"]) * 1000.0 for r in recs23 if r.get("gaia_tie")])), 1),
        r_epoch_bary_au=round(float(np.linalg.norm(r23_tp[0])), 3),
        r_2026_bary_au=round(float(np.linalg.norm(r23_tp[1])), 3),
        mpc_n_obs=len(meta["objects"][des]["mpc_obs"]),
        mpc_n_oppositions=len(grps_tp_mpc),
        extended_n_oppositions=len(grps_tp_all),
        arc_span_yr=round((obs23_tp[0] - meta["objects"][des]["mpc_obs"][0][0]) / 365.25, 2),
        decam_2023_rzi_primary=pk_tp23,
        decam_2023_ref_night_utc=mjd_to_iso_utc(m23_ref),
        decam_2023_ref_solar_alt_deg=round(sol_alt_tp23, 2),
        temporal_split_and_likelihood_2023=tp_lik,
        forced_4band_sed_common_pixel=band_sed_tp,
        secondary_excluded_diagnostics=dict(
            note="Demoted from primary orbit and ADES: 2022_rzg is marginal and shares the same 2022/23 opposition; 2015_rizg has an adverse -26\" control exceeding target S/N.",
            decam_2022_rzg=pk_tp22,
            decam_2022_nulls=dict(plus_26as=np_tp22, minus_26as=nm_tp22),
            decam_2022_off_sky=off_tp22,
            decam_2015_rizg=pk_tp15,
            decam_2015_nulls=dict(plus_26as=np_tp15, minus_26as=nm_tp15),
        ),
        shifted_nulls_2023=dict(plus_26as=np_tp23, minus_26as=nm_tp23),
        off_sky_controls_2023=off_tp23,
        blind_sham_injections=inj_tp,
        orbit_mpc_only=el_summary(el_m),
        orbit_mpc_plus_decam=el_summary(el_tp_f),
        shrinkage_common_epoch_a_iq68=round(el_m["a_iq68"] / max(el_tp_f["a_iq68"], 1e-9), 2),
        shrinkage_common_epoch_inv_a_std=round(el_m["inv_a_std"] / max(el_tp_f["inv_a_std"], 1e-12), 2),
        shrinkage_common_epoch_q_iq68=round(el_m["q_iq68"] / max(el_tp_f["q_iq68"], 1e-9), 2),
        loocv_all_oppositions=loocv_tp_all,
        prospective_holdout_track_tests={"hold2020": prosp_tp20, "hold2019": prosp_tp19},
        weight_sensitivity_2027_x05=wt_tp,
        prediction_2027_opp=predict_future_ephem_v3(el_tp_f, 61715.0, "X05", eph),
        n_raw_receipts=len(recs23) + len(meta["objects"][des]["epochs"]["2023_g"]["receipts"]) + len(meta["objects"][des]["epochs"]["2022_rzg"]["receipts"]) + len(meta["objects"][des]["epochs"]["2015_rizg"]["receipts"]),
    )
    worst_tp_null_map = smap_tp23_nm if nm_tp23["max_snr"] >= np_tp23["max_snr"] else smap_tp23_np
    plot_cache[des] = dict(
        smap_main=smap_tp23, pk_main=pk_tp23,
        smap_alt=snr_map_and_stats(au23[1::2], min_frac=0.35)[0],
        alt_lbl=f"2023_rzi Even Half\n(Odd={pk_tp23['odd_snr']:.2f} / Evn={pk_tp23['evn_snr']:.2f})",
        smap_off=smap_tp23_off, off_meta=off_tp23,
        smap_null=worst_tp_null_map,
        null_lbl=f"2023 rzi: +26\"={np_tp23['max_snr']:.2f} | -26\"={nm_tp23['max_snr']:.2f}\n(2015 excl: {pk_tp15['snr']:.2f} vs -26\"={nm_tp15['max_snr']:.2f})",
        el_m=el_m, el_f=el_tp_f, inj_plot=inj_tp,
    )

    # =========================================================================
    # 3. 2023 PW4 (Single-Pivot Global Reversal, Twilight Veto, Combined 36f Shams & Forced Common-Pixel SED!)
    # =========================================================================
    des = "2023 PW4"
    el_m = mpc_fits[des]
    aur = stamps["pw4_2022_r_stamps_u"]; afr = stamps["pw4_2022_r_stamps_flx"]
    auz = stamps["pw4_2022_z_stamps_u"]; afz = stamps["pw4_2022_z_stamps_flx"]
    aui = stamps["pw4_2022_i_stamps_u"]; afi = stamps["pw4_2022_i_stamps_flx"]
    ep_r = meta["objects"][des]["epochs"]["2022_r"]
    ep_z = meta["objects"][des]["epochs"]["2022_z"]
    ep_i = meta["objects"][des]["epochs"]["2022_i"]
    recs_r, recs_z, recs_i = ep_r["receipts"], ep_z["receipts"], ep_i["receipts"]
    recs_all_pw = recs_z + recs_r + recs_i

    fm_pw = np.array([r["mjd_mid"] for r in recs_all_pw], dtype=np.float64)
    pr_chk, pd_chk, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], fm_pw, eph.observer_xyz(fm_pw, ["W84"] * len(fm_pw)), eph)
    track_sync_pw = float(np.max(np.hypot(((pr_chk - np.array([r["pra"] for r in recs_all_pw]) + 180) % 360 - 180) * 3600 * np.cos(np.radians(pd_chk)), (pd_chk - np.array([r["pdec"] for r in recs_all_pw])) * 3600)))

    pk_pwr, smap_pwr = measure_decam_peak(aur, afr, box_as=3.5, center_as=(0.0, 0.0))
    pk_pwz, smap_pwz = measure_decam_peak(auz, afz, box_as=3.5, center_as=(0.0, 0.0))
    pk_pwi, smap_pwi = measure_decam_peak(aui, afi, box_as=3.5, center_as=(0.0, 0.0))

    all_pw_u = np.concatenate([auz, aur, aui], axis=0)
    pk_pw_36f, smap_pw_36f = measure_decam_peak(all_pw_u, None, box_as=3.5, center_as=(0.0, 0.0))

    # TRUE common-pixel forced 3-band SED at the combined 36f peak pixel (gx, gy)!
    gx_pw, gy_pw = pk_pw_36f["gx"], pk_pw_36f["gy"]
    pw_forced_common_sed = dict(
        r=measure_forced_at_pixel(aur, afr, gx_pw, gy_pw, min_frac=0.40),
        i=measure_forced_at_pixel(aui, afi, gx_pw, gy_pw, min_frac=0.40),
        z=measure_forced_at_pixel(auz, afz, gx_pw, gy_pw, min_frac=0.40),
    )

    # Exact per-exposure twilight audit & dark-only sensitivity (Astra R3 §4.2, §5!)
    pw_sols = np.array([float(eph.solar_altitude_deg(r["mjd_mid"], "W84")) for r in recs_all_pw], dtype=np.float64)
    twilight_sens = dict(
        per_exposure_solar_alt_min_deg=round(float(np.min(pw_sols)), 3),
        per_exposure_solar_alt_max_deg=round(float(np.max(pw_sols)), 3),
        arithmetic_mean_exposure_solar_alt_deg=round(float(np.mean(pw_sols)), 3),
        n_exposures_above_neg40=int(np.sum(pw_sols > -40.0)),
        n_exposures_above_neg20=int(np.sum(pw_sols > -20.0)),
        n_exposures_above_neg18_twilight=int(np.sum(pw_sols > -18.0)),
        cuts={},
    )
    for cut_lbl, thresh in [("all_36f", 0.0), ("dark_lt_neg18", -18.0), ("dark_lt_neg20", -20.0), ("dark_lt_neg26", -26.0), ("dark_lt_neg40", -40.0)]:
        k_sub = np.where(pw_sols < thresh)[0]
        pk_sub, _ = measure_decam_peak(all_pw_u[k_sub], None, box_as=3.5, center_as=(0.0, 0.0))
        twilight_sens["cuts"][cut_lbl] = dict(n_frames=int(len(k_sub)), snr=pk_sub["snr"], lo1_snr=pk_sub["lo1_snr"], gx=pk_sub["gx"], gy=pk_sub["gy"])

    # Disjoint split-half off-year templates A & B
    all_pw_A = np.concatenate([stamps["pw4_2022_z_stamps_u_A"], stamps["pw4_2022_r_stamps_u_A"], stamps["pw4_2022_i_stamps_u_A"]], axis=0)
    all_pw_B = np.concatenate([stamps["pw4_2022_z_stamps_u_B"], stamps["pw4_2022_r_stamps_u_B"], stamps["pw4_2022_i_stamps_u_B"]], axis=0)
    p36_A, _ = measure_decam_peak(all_pw_A, None, box_as=1.0, center_as=(pk_pw_36f["dra_as"], pk_pw_36f["ddec_as"]))
    p36_B, smap_pw36_B = measure_decam_peak(all_pw_B, None, box_as=1.0, center_as=(pk_pw_36f["dra_as"], pk_pw_36f["ddec_as"]))
    split_tmpl = {"combined_36f_zri": dict(tmpl_A_snr=p36_A["snr"], tmpl_B_snr=p36_B["snr"])}
    for bnd, pk_ref in [("r", pk_pwr), ("i", pk_pwi), ("z", pk_pwz)]:
        pA, _ = measure_decam_peak(stamps[f"pw4_2022_{bnd}_stamps_u_A"], None, box_as=1.0, center_as=(pk_ref["dra_as"], pk_ref["ddec_as"]))
        pB, _ = measure_decam_peak(stamps[f"pw4_2022_{bnd}_stamps_u_B"], None, box_as=1.0, center_as=(pk_ref["dra_as"], pk_ref["ddec_as"]))
        split_tmpl[bnd] = dict(tmpl_A_snr=pA["snr"], tmpl_B_snr=pB["snr"])

    # Combined 36f shifted controls, single-pivot global reversal, AND stationary-sky controls!
    all_pw_cp = np.concatenate([stamps["pw4_2022_z_ctrl_p"], stamps["pw4_2022_r_ctrl_p"], stamps["pw4_2022_i_ctrl_p"]], axis=0)
    all_pw_cm = np.concatenate([stamps["pw4_2022_z_ctrl_m"], stamps["pw4_2022_r_ctrl_m"], stamps["pw4_2022_i_ctrl_m"]], axis=0)
    all_pw_rev = np.concatenate([stamps["pw4_2022_z_rev_stamps"], stamps["pw4_2022_r_rev_stamps"], stamps["pw4_2022_i_rev_stamps"]], axis=0)
    all_pw_stat = np.concatenate([stamps["pw4_2022_z_stamps_stat_u"], stamps["pw4_2022_r_stamps_stat_u"], stamps["pw4_2022_i_stamps_stat_u"]], axis=0)
    cp_36, sm_cp36 = eval_null_stats(all_pw_cp, 3.5)
    cm_36, sm_cm36 = eval_null_stats(all_pw_cm, 3.5)
    rev_36, _ = eval_null_stats(all_pw_rev, 3.5)
    stat_36, _ = eval_null_stats(all_pw_stat, 3.5)

    def common_3band_max(sr, si, sz, box_as=3.5):
        half = sr.shape[0] // 2
        b = int(math.ceil(box_as / PIX_DECAM))
        comb = (sr + si + sz) / math.sqrt(3.0)
        sub = comb[half - b:half + b + 1, half - b:half + b + 1]
        py, px = np.unravel_index(np.argmax(sub), sub.shape)
        gy, gx = half - b + int(py), half - b + int(px)
        return round(float(comb[gy, gx]), 3), round(float(sr[gy, gx]), 3), round(float(si[gy, gx]), 3), round(float(sz[gy, gx]), 3)

    cp_r, sm_pr = eval_null_stats(stamps["pw4_2022_r_ctrl_p"], 3.5)
    cm_r, sm_mr = eval_null_stats(stamps["pw4_2022_r_ctrl_m"], 3.5)
    cp_z, sm_pz = eval_null_stats(stamps["pw4_2022_z_ctrl_p"], 3.5)
    cm_z, sm_mz = eval_null_stats(stamps["pw4_2022_z_ctrl_m"], 3.5)
    cp_i, sm_pi = eval_null_stats(stamps["pw4_2022_i_ctrl_p"], 3.5)
    cm_i, sm_mi = eval_null_stats(stamps["pw4_2022_i_ctrl_m"], 3.5)
    _, sm_rv_r = eval_null_stats(stamps["pw4_2022_r_rev_stamps"], 3.5)
    _, sm_rv_i = eval_null_stats(stamps["pw4_2022_i_rev_stamps"], 3.5)
    _, sm_rv_z = eval_null_stats(stamps["pw4_2022_z_rev_stamps"], 3.5)
    s_st_r = snr_map_and_stats(stamps["pw4_2022_r_stamps_stat_u"], min_frac=0.40)[0]
    s_st_i = snr_map_and_stats(stamps["pw4_2022_i_stamps_stat_u"], min_frac=0.40)[0]
    s_st_z = snr_map_and_stats(stamps["pw4_2022_z_stamps_stat_u"], min_frac=0.40)[0]

    pk_stat_z, _ = measure_decam_peak(stamps["pw4_2022_z_stamps_stat_u"], None, box_as=4.5, center_as=(0.0, 0.0))
    pk_stat_r, _ = measure_decam_peak(stamps["pw4_2022_r_stamps_stat_u"], None, box_as=4.5, center_as=(0.0, 0.0))
    pk_stat_i, _ = measure_decam_peak(stamps["pw4_2022_i_stamps_stat_u"], None, box_as=4.5, center_as=(0.0, 0.0))
    m_z_mean = float(np.mean([r["mjd_mid"] for r in recs_z]))
    m_r_mean = float(np.mean([r["mjd_mid"] for r in recs_r]))
    m_i_mean = float(np.mean([r["mjd_mid"] for r in recs_i]))
    pr_zi, pd_zi, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m_z_mean, m_i_mean]), eph.observer_xyz(np.array([m_z_mean, m_i_mean]), ["W84", "W84"]), eph)
    exp_zi_dra = ((float(pr_zi[1]) - float(pr_zi[0]) + 180.0) % 360.0 - 180.0) * 3600.0 * math.cos(math.radians(float(pd_zi[0])))
    exp_zi_ddec = (float(pd_zi[1]) - float(pd_zi[0])) * 3600.0
    obs_zi_dra = pk_stat_i["dra_as"] - pk_stat_z["dra_as"]
    obs_zi_ddec = pk_stat_i["ddec_as"] - pk_stat_z["ddec_as"]

    j_tgt = common_3band_max(smap_pwr, smap_pwi, smap_pwz, 3.5)
    j_p26 = common_3band_max(sm_pr, sm_pi, sm_pz, 3.5)
    j_m26 = common_3band_max(sm_mr, sm_mi, sm_mz, 3.5)
    j_rev = common_3band_max(sm_rv_r, sm_rv_i, sm_rv_z, 3.5)
    j_stat = common_3band_max(s_st_r, s_st_i, s_st_z, 3.5)
    gx_sr, gy_sr = pk_stat_r["gx"], pk_stat_r["gy"]
    st_rp_z, st_rp_r, st_rp_i = float(s_st_z[gy_sr, gx_sr]), float(s_st_r[gy_sr, gx_sr]), float(s_st_i[gy_sr, gx_sr])
    st_rp_j = round((st_rp_r + st_rp_i + st_rp_z) / math.sqrt(3.0), 3)

    off_pwr, smap_pw_off = eval_off_sky_controls(stamps["pw4_2022_r_off_sky_stamps"])
    off_pwz, _ = eval_off_sky_controls(stamps["pw4_2022_z_off_sky_stamps"])
    off_pwi, _ = eval_off_sky_controls(stamps["pw4_2022_i_off_sky_stamps"])

    m_comb_pw = float(np.mean([r["mjd_mid"] for r in recs_all_pw]))
    # COMBINED 36-FRAME (z+r+i) RANDOMIZED BLIND SHAMS matching the exact 36-frame published detection!
    pw_spec = meta["objects"][des]["shared_36f_sham_spec"]
    pw36_p_items, pw36_e_items = [], []
    for sm in pw_spec["planted"]:
        tid = sm["trial"]
        ks = [f"pw4_2022_{b}_sham_plant{tid}_u" for b in ("z", "r", "i")]
        if all(k in stamps for k in ks):
            pw36_p_items.append(dict(
                trial=tid, arr_u=np.concatenate([stamps[k] for k in ks], axis=0),
                arr_flx=stamps[f"pw4_2022_r_sham_plant{tid}_flx"],
                true_dra_as=sm["true_dra_as"], true_ddec_as=sm["true_ddec_as"], true_mag=pw_spec["planted_mags"]["r"],
                n_frames_expected=36, frame_expnums=sm.get("frame_expnums"),
            ))
    for em in pw_spec["empty"]:
        tid = em["trial"]
        ks = [f"pw4_2022_{b}_sham_empty{tid}_u" for b in ("z", "r", "i")]
        if all(k in stamps for k in ks):
            pw36_e_items.append(dict(
                trial=tid, arr_u=np.concatenate([stamps[k] for k in ks], axis=0),
                n_frames_expected=36, frame_expnums=em.get("frame_expnums"),
            ))
    pw_gate_ctx = dict(eph=eph, mpc_obs=meta["objects"][des]["mpc_obs"], el_m=el_m, r_g=75.0, m_ref=m_comb_pw)
    inj_pw_36f = eval_randomized_blind_shams(pw36_p_items, pw36_e_items, science_box_as=3.5, seed=303, expected_full_frames=36, orbit_gate_ctx=pw_gate_ctx)

    # Also keep single-band r-only blind shams for diagnostic transparency
    pwr_p_items = [{**m, "arr_u": stamps[f"pw4_2022_r_sham_plant{m['trial']}_u"], "arr_flx": stamps[f"pw4_2022_r_sham_plant{m['trial']}_flx"]} for m in ep_r["sham_planted_meta"]]
    pwr_e_items = [{**m, "arr_u": stamps[f"pw4_2022_r_sham_empty{m['trial']}_u"]} for m in ep_r["sham_empty_meta"]]
    inj_pw_r = eval_randomized_blind_shams(pwr_p_items, pwr_e_items, science_box_as=3.5, seed=304, expected_full_frames=len(recs_r))

    span_all_pw = (max(r["mjd_mid"] for r in recs_all_pw) - min(r["mjd_mid"] for r in recs_all_pw)) * 24.0
    sol_pw = eph.solar_altitude_deg(m_comb_pw, "W84")
    assert sol_pw < -18.0
    prc_pw, pdc_pw, _ = olo.predict_sky_nbody(el_m["r_fit"], el_m["v_fit"], el_m["t_ref"], np.array([m_comb_pw]), eph.observer_xyz(np.array([m_comb_pw]), ["W84"]), eph)
    ra_pw_c = float(prc_pw[0]) + pk_pw_36f["dra_as"] / (3600.0 * math.cos(math.radians(float(pdc_pw[0]))))
    dec_pw_c = float(pdc_pw[0]) + pk_pw_36f["ddec_as"] / 3600.0
    rms_ra_pw, rms_dc_pw = compute_row_astrom_sigma(pk_pw_36f["snr"], recs_all_pw, m_comb_pw)
    r_forced_pw = pw_forced_common_sed["r"]
    sub_obs_pw = [[m_comb_pw, ra_pw_c, dec_pw_c, r_forced_pw["mag_ab"], "W84"]]
    row_id_pw = "W84-PW4-20220705-36f"
    ades_w84_rows.append(dict(
        row_id=row_id_pw, provID="2023 PW4", trkSub="", stn="W84",
        mjd=m_comb_pw, ra=ra_pw_c, dec=dec_pw_c, rmsRA=rms_ra_pw, rmsDec=rms_dc_pw,
        astCat="Gaia3", mag=r_forced_pw["mag_ab"], rmsMag=r_forced_pw["mag_err"], band="r", photCat="PS1",
        notes="K",
        remarks=f"Same-night sequential DECam 2022-07-05 36f PSF-matched z+r+i stack (span={span_all_pw:.2f}h) with common-pixel r mag; Gaia DR3 tied",
    ))
    exposure_ledger.append(dict(
        row_id=row_id_pw, provID="2023 PW4", stn="W84", obsTime=mjd_to_iso_utc(m_comb_pw),
        solar_alt_deg=round(sol_pw, 2),
        per_exposure_solar_alt_range_deg=[twilight_sens["per_exposure_solar_alt_min_deg"], twilight_sens["per_exposure_solar_alt_max_deg"]],
        n_exposures=len(recs_all_pw), n_astronomical_twilight_gt_neg18=twilight_sens["n_exposures_above_neg18_twilight"],
        span_hr=round(span_all_pw, 3),
        exposures=[dict(file=r["file"], sha256=r["sha256"], expnum=r["expnum"], mjd_mid=r["mjd_mid"], flt=r["flt"], solar_alt_deg=r["solar_alt_deg"], gaia_tie=r["gaia_tie"]) for r in recs_all_pw],
    ))

    el_pw_f = fit_from_obs(meta["objects"][des]["mpc_obs"] + sub_obs_pw, 75.0, eph, n_clones=5000, seed=42)
    all_pw_obs = sorted(meta["objects"][des]["mpc_obs"] + sub_obs_pw, key=lambda x: x[0])
    grps_pw_all = group_oppositions(all_pw_obs)
    grps_pw_mpc = group_oppositions(meta["objects"][des]["mpc_obs"])
    loocv_pw_all = {}
    for gi, g in enumerate(grps_pw_all):
        yr_lbl = f"opp_{gi+1}_{mjd_to_iso_utc(g[0][0])[:4]}"
        train_g = [o for gj, og in enumerate(grps_pw_all) if gj != gi for o in og]
        el_tr = fit_from_obs(train_g, 75.0, eph, n_clones=300, seed=42, bound_prior=False)
        loocv_pw_all[yr_lbl] = eval_group_loocv(el_tr, g, eph)
    wt_pw = compute_weight_sensitivity(meta["objects"][des]["mpc_obs"], [sub_obs_pw[0] + [rms_ra_pw]], 75.0, 61640.0, el_pw_f, eph)

    states_60000[des] = (el_pw_f["r_60000"], el_pw_f["v_60000"])
    r22_pw, _ = olo.nbody_propagate(el_pw_f["r_fit"], el_pw_f["v_fit"], el_pw_f["t_ref"], np.array([m_r_mean, 61200.0]), eph)
    out_objs[des] = dict(
        track_sync_max_diff_as=round(track_sync_pw, 6),
        gaia_tie_med_1d_rms_mas=round(float(np.median([0.5 * (r["gaia_tie"]["rms_dra_as"] + r["gaia_tie"]["rms_ddec_as"]) * 1000.0 for r in recs_all_pw if r.get("gaia_tie")])), 1),
        station_269_included=True,
        r_epoch_bary_au=round(float(np.linalg.norm(r22_pw[0])), 3),
        r_2026_bary_au=round(float(np.linalg.norm(r22_pw[1])), 3),
        mpc_n_obs=len(meta["objects"][des]["mpc_obs"]),
        mpc_n_oppositions=len(grps_pw_mpc),
        extended_n_oppositions=len(grps_pw_all),
        arc_span_yr=round((meta["objects"][des]["mpc_obs"][-1][0] - sub_obs_pw[0][0]) / 365.25, 2),
        cadence_note=f"Same-night sequential 2022-07-05 UT (07:00-10:31 UT; overlapping z/r/i sequences; {len(recs_all_pw) - twilight_sens['n_exposures_above_neg18_twilight']}/{len(recs_all_pw)} frames darker than -18 deg and {twilight_sens['n_exposures_above_neg18_twilight']}/{len(recs_all_pw)} in astronomical twilight -18 to {twilight_sens['per_exposure_solar_alt_max_deg']:.2f} deg; single combined 36f anchor).",
        mean_epoch_solar_alt_deg=round(sol_pw, 2),
        arithmetic_mean_exposure_solar_alt_deg=twilight_sens["arithmetic_mean_exposure_solar_alt_deg"],
        global_pivot_meta=meta["objects"][des].get("fixed_sky_and_global_rev_pivot"),
        twilight_sensitivity_2022=twilight_sens,
        prospective_2024only_family=hold_meta_all.get("2023 PW4_2024only_family"),
        decam_2022_psf_matched_36f_zri=pk_pw_36f,
        decam_2022_psf_matched_r=pk_pwr, decam_2022_psf_matched_i=pk_pwi, decam_2022_psf_matched_z=pk_pwz,
        split_half_template_verification=split_tmpl,
        combined_36f_controls=dict(
            ctrl_plus_26as=cp_36, ctrl_minus_26as=cm_36,
            global_single_pivot_reversal_36f=rev_36,
            stationary_fixed_sky_36f=stat_36,
        ),
        common_location_3band_joint=dict(
            target_moving=dict(joint=j_tgt[0], r=j_tgt[1], i=j_tgt[2], z=j_tgt[3]),
            ctrl_plus_26as=dict(joint=j_p26[0], r=j_p26[1], i=j_p26[2], z=j_p26[3]),
            ctrl_minus_26as=dict(joint=j_m26[0], r=j_m26[1], i=j_m26[2], z=j_m26[3]),
            global_single_pivot_reversed=dict(joint=j_rev[0], r=j_rev[1], i=j_rev[2], z=j_rev[3]),
            stationary_fixed_sky_box_max=dict(joint=j_stat[0], r=j_stat[1], i=j_stat[2], z=j_stat[3]),
            stationary_fixed_sky_at_r_peak=dict(joint=st_rp_j, r=round(st_rp_r, 3), i=round(st_rp_i, 3), z=round(st_rp_z, 3)),
        ),
        intranight_motion_z_to_i=dict(
            dt_hr=round((m_i_mean - m_z_mean) * 24.0, 3),
            expected_tno_dra_as=round(exp_zi_dra, 3), expected_tno_ddec_as=round(exp_zi_ddec, 3),
            expected_tno_sep_as=round(math.hypot(exp_zi_dra, exp_zi_ddec), 3),
            measured_fixed_sky_dra_as=round(obs_zi_dra, 3), measured_fixed_sky_ddec_as=round(obs_zi_ddec, 3),
            measured_fixed_sky_sep_as=round(math.hypot(obs_zi_dra, obs_zi_ddec), 3),
            residual_moving_model_as=round(math.hypot(obs_zi_dra - exp_zi_dra, obs_zi_ddec - exp_zi_ddec), 3),
            residual_stationary_model_as=round(math.hypot(obs_zi_dra, obs_zi_ddec), 3),
        ),
        band_forced_common_pixel_2022=pw_forced_common_sed,
        band_independent_peak_2022=dict(
            r=dict(n=pk_pwr["n_frames"], snr=pk_pwr["snr"], mag_ab=pk_pwr["mag_ab"], mag_err=pk_pwr["mag_err"]),
            i=dict(n=pk_pwi["n_frames"], snr=pk_pwi["snr"], mag_ab=pk_pwi["mag_ab"], mag_err=pk_pwi["mag_err"]),
            z=dict(n=pk_pwz["n_frames"], snr=pk_pwz["snr"], mag_ab=pk_pwz["mag_ab"], mag_err=pk_pwz["mag_err"]),
        ),
        shifted_psf_matched_nulls=dict(
            combined_36f_plus_26as=cp_36, combined_36f_minus_26as=cm_36,
            r_plus_26as=cp_r, r_minus_26as=cm_r, z_plus_26as=cp_z, z_minus_26as=cm_z, i_plus_26as=cp_i, i_minus_26as=cm_i,
        ),
        off_year_static_sky=dict(r=off_pwr, z=off_pwz, i=off_pwi),
        blind_sham_injections=inj_pw_36f,
        blind_sham_injections_r_only=inj_pw_r,
        orbit_mpc_only=el_summary(el_m),
        orbit_mpc_plus_decam=el_summary(el_pw_f),
        shrinkage_common_epoch_a_iq68=round(el_m["a_iq68"] / max(el_pw_f["a_iq68"], 1e-9), 2),
        shrinkage_common_epoch_inv_a_std=round(el_m["inv_a_std"] / max(el_pw_f["inv_a_std"], 1e-12), 2),
        shrinkage_common_epoch_q_iq68=round(el_m["q_iq68"] / max(el_pw_f["q_iq68"], 1e-9), 2),
        loocv_all_oppositions=loocv_pw_all,
        weight_sensitivity_2027_x05=wt_pw,
        prediction_2027_opp=predict_future_ephem_v3(el_pw_f, 61640.0, "X05", eph),
        n_raw_receipts=len(recs_all_pw),
        n_offyear_template_ccds=off_pwr["n"] + off_pwz["n"] + off_pwi["n"],
    )
    worst_pw_null_map = sm_cm36 if cm_36["max_snr"] >= cp_36["max_snr"] else sm_cp36
    plot_cache[des] = dict(
        smap_main=smap_pw_36f, pk_main=pk_pw_36f,
        smap_alt=smap_pw36_B,
        alt_lbl=f"Disjoint Tmpl-B (36f)\n(A={p36_A['snr']:.2f} / B={p36_B['snr']:.2f})\nGlobal rev 36f={rev_36['max_snr']:.2f}",
        smap_off=smap_pw_off, off_meta=off_pwr,
        smap_null=worst_pw_null_map,
        null_lbl=f"Combined 36f zri:\n+26\"={cp_36['max_snr']:.2f} | -26\"={cm_36['max_snr']:.2f}\n(r -26\"={cm_r['max_snr']:.2f})",
        el_m=el_m, el_f=el_pw_f, inj_plot=inj_pw_36f,
    )

    # =========================================================================
    # 4. COM-CENTERED 50-KYR SECULAR DYNAMICS AT 10-YEAR CADENCE (5,001 SAMPLES!)
    # =========================================================================
    dyn = olo.integrate_secular_batch(states_60000, eph, duration_yr=50000.0, n_samples=5001, rtol=3e-10, atol=2e-12)
    for k in ("2015 UH87", "2016 TP120", "2023 PW4"):
        out_objs[k]["secular_50kyr_sampled_com_centered"] = dyn["objects"][k]
    tp_clone_qmins = [dyn["objects"][c]["q_min_sampled"] for c in tp_clone_names]
    tp_clone_qmaxs = [dyn["objects"][c]["q_max_sampled"] for c in tp_clone_names]
    tp_clone_qlt40 = sum(dyn["objects"][c]["n_samples_q_lt_40"] for c in tp_clone_names)
    out_objs["2016 TP120"]["secular_50kyr_sampled_12clone_ensemble"] = dict(
        n_clones=12,
        sample_cadence_yr=dyn["sample_cadence_yr"],
        q_min_sampled_across_all_clones=round(min(tp_clone_qmins), 4),
        q_max_sampled_across_all_clones=round(max(tp_clone_qmaxs), 4),
        total_samples_q_lt_40_across_all_clones=int(tp_clone_qlt40),
        total_samples_evaluated=int(12 * dyn["n_samples"]),
        caveat="Short-term 50-kyr 10-yr-cadence sampled diagnostic under 5-body dynamics; not a continuous lower bound or multi-Gyr detached dynamical classification.",
    )

    return dict(
        horizons_historical_w84_crosscheck=horizons_hist_chk,
        horizons_2027_x05_mpc_arc_crosscheck=horizons_2027_chk,
        secular_integration_meta=dict(
            duration_yr=dyn["duration_yr"], n_samples=dyn["n_samples"], sample_cadence_yr=dyn["sample_cadence_yr"],
            rtol=dyn["rtol"], atol=dyn["atol"], nfev=dyn["nfev"],
            com_frame_subtracted=dyn["com_frame_subtracted"],
            five_body_com_drift_au=dyn["five_body_com_drift_au"],
            max_rel_energy_drift=dyn["max_rel_energy_drift"],
        ),
        objects=out_objs,
    ), plot_cache, dyn, tp_clone_names, ades_w84_rows, exposure_ledger


def dedup_global_cands(cands, sep_as=3.0):
    uniq = []
    for h in sorted(cands, key=lambda x: -(x["gpu_snr1"] + x["gpu_snr2"])):
        if any(
            math.hypot((h["ra1"] - u["ra1"]) * math.cos(math.radians(h["dec1"])), h["dec1"] - u["dec1"]) * 3600.0 < sep_as
            for u in uniq
        ):
            continue
        uniq.append(h)
    return uniq


def run_unified_selection_pipeline(pre_dedup_records, eph, sep_as=3.0, r_thresh_au=100.0):
    """Single shared selection-order executable applied IDENTICALLY to unplanted FWD,
    unplanted REV, and planted INJ catalogs (Astra R3 §8.3):
      Step 1: Stage-2 moving-coadd & cross-epoch blank gate (N1>=5.0, N2>=4.5, |N2@N1|<3.0, |N1@N2|<3.0)
      Step 2: Global 16-patch 3.0" deduplication ranked by -(gpu_snr1 + gpu_snr2)
      Step 3: Exact circular-orbit distance solver & symmetric classifier (r_prograde >= r_thresh_au)."""
    s2_pass = [
        c for c in pre_dedup_records
        if c["cutout_n1"]["snr"] >= 5.0
        and c["cutout_n2"]["snr"] >= 4.5
        and abs(c["cross_n2_at_n1"]["snr_center"]) < 3.0
        and abs(c["cross_n1_at_n2"]["snr_center"]) < 3.0
    ]
    deduped = dedup_global_cands(s2_pass, sep_as=sep_as)
    classified = []
    for c in deduped:
        cg = olo.solve_circular_orbit_distance(c["mjd1_mid_utc"], c["ra1"], c["dec1"], c["mjd2_mid_utc"], c["ra2"], c["dec2"], "T09", eph)
        dc = olo.classify_ultradistant_circular(cg, r_thresh_au=r_thresh_au)
        classified.append(dict(cand=c, circ_geo=cg, dist_cls=dc))
    return s2_pass, deduped, classified


def _verify_unified_selection_tie_regression(eph):
    """Regression test (Astra R3 §8.3): verify that a higher-GPU-score Stage-2-failing neighbor
    within 1.5\" does NOT suppress a valid Stage-2-passing detection under run_unified_selection_pipeline."""
    syn_fail = dict(
        ra1=150.30000, dec1=2.20000, ra2=150.28100, dec2=2.20000,
        mjd1_mid_utc=56743.3559499, mjd2_mid_utc=56744.4889535,
        gpu_snr1=15.0, gpu_snr2=10.0,
        cutout_n1={"snr": 2.1}, cutout_n2={"snr": 6.0},
        cross_n2_at_n1={"snr_center": 0.1}, cross_n1_at_n2={"snr_center": 0.1},
    )
    syn_pass = dict(
        ra1=150.30040, dec1=2.20000, ra2=150.28140, dec2=2.20000,
        mjd1_mid_utc=56743.3559499, mjd2_mid_utc=56744.4889535,
        gpu_snr1=11.0, gpu_snr2=7.0,
        cutout_n1={"snr": 10.5}, cutout_n2={"snr": 6.2},
        cross_n2_at_n1={"snr_center": 0.2}, cross_n1_at_n2={"snr_center": -0.3},
    )
    _, deduped, _ = run_unified_selection_pipeline([syn_fail, syn_pass], eph, sep_as=3.0)
    assert len(deduped) == 1 and abs(deduped[0]["ra1"] - syn_pass["ra1"]) < 1e-9, "Unified selection tie regression FAILED!"
    return True


def solve_beta_mixture_sigma95_exact(patch_areas, k_p, n_p):
    """Exact deterministic Laplace-transform root of the idealized homogeneous Beta(k_tot, n_tot - k_tot + 1)
    mixing model: 1F1(k_tot, n_tot + 1, -s * Sigma) = 0.05, cross-checked against 160-node Gauss-Jacobi
    quadrature to < 1e-8 (Astra R3 §8.4). Explicitly NOT a general frequentist population-coverage guarantee
    under unequal patch efficiencies or patch-correlated seeing."""
    k_tot = int(round(float(np.sum(k_p))))
    n_tot = int(round(float(np.sum(n_p))))
    if k_tot <= 0 or n_tot <= 0:
        return None, None
    a_eff = float(np.sum(patch_areas * (k_p / np.maximum(n_p, 1.0))))
    if a_eff <= 0.0:
        return None, None
    s = a_eff / (k_tot / n_tot)
    alpha = float(k_tot)
    beta_p = float(n_tot - k_tot + 1)

    def f_hyp(sig):
        return float(hyp1f1(alpha, alpha + beta_p, -s * sig)) - 0.05

    hi = max(100.0, 40.0 * n_tot / max(a_eff, 1e-6))
    while f_hyp(hi) > 0.0:
        hi *= 2.0
    sig_hyp = float(brentq(f_hyp, 0.0, hi, xtol=1e-12, rtol=1e-12))

    # Independent deterministic cross-check via 160-node Gauss-Jacobi quadrature on u = 2p - 1 in [-1, 1]
    nodes, weights = roots_jacobi(160, beta_p - 1.0, alpha - 1.0)
    p_nodes = 0.5 * (nodes + 1.0)
    w_norm = weights / float(np.sum(weights))
    p0_gj = float(np.sum(w_norm * np.exp(-sig_hyp * s * p_nodes)))
    assert abs(p0_gj - 0.05) < 1e-7, f"Gauss-Jacobi cross-check drift: {p0_gj}"
    return round(sig_hyp, 2), round(abs(p0_gj - 0.05), 10)


def run_pillar1(eph, p1_json_path, p1_stamps_path):
    """100% UNIFIED-ORDER OFFLINE SELECTION, ID CROSSWALK AUDIT, AND TRUTH-LAST MATCHING (v4)."""
    p1 = json.load(open(p1_json_path, "r", encoding="utf-8"))
    st = np.load(p1_stamps_path)

    # 0. Verify close-neighbor tie regression test AND canonical HSC ID crosswalk uniqueness (§7.1, §8.3)
    tie_reg_ok = _verify_unified_selection_tie_regression(eph)
    cw_entries = p1["hsc_id_crosswalk"]["entries"]
    cw_ids = [e["canonical_id"] for e in cw_entries]
    assert len(cw_ids) == len(set(cw_ids)), "Duplicate canonical HSC ID in crosswalk!"
    pre_fwd_ids = [c["cand_id"] for c in p1["pre_dedup_real_fwd"]]
    disc_ids = [d["cand_id"] for d in p1["discoveries"]]
    assert pre_fwd_ids == disc_ids, f"ID mismatch between pre_dedup_real_fwd ({pre_fwd_ids}) and discoveries ({disc_ids})!"
    for c_pre, d_rec in zip(p1["pre_dedup_real_fwd"], p1["discoveries"]):
        assert abs(c_pre["ra1"] - d_rec["ra1"]) < 1e-5 and abs(c_pre["dec1"] - d_rec["dec1"]) < 1e-5, f"Coordinate mismatch on {c_pre['cand_id']}!"

    # 1. Run ONE IDENTICAL unified selection pipeline on pre_dedup_real_fwd AND pre_dedup_real_rev!
    _, fwd_dedup_chk, _ = run_unified_selection_pipeline(p1["pre_dedup_real_fwd"], eph, sep_as=3.0, r_thresh_au=100.0)
    _, rev_dedup_chk, _ = run_unified_selection_pipeline(p1["pre_dedup_real_rev"], eph, sep_as=3.0, r_thresh_au=100.0)
    fwd_pass_ids = {c["cand_id"] for c in fwd_dedup_chk}
    rev_pass_ids = {c["cand_id"] for c in rev_dedup_chk}

    def evaluate_stamp_item(d):
        cid = d["cand_id"]
        key_p = cid.lower().replace("-", "_")
        m_n1, sm_n1 = measure_hsc_stamp(st[f"{key_p}_n1_mov"])
        m_h1, sm_h1 = measure_hsc_stamp(st[f"{key_p}_n1_h1"], box_px=2)
        m_h2, sm_h2 = measure_hsc_stamp(st[f"{key_p}_n1_h2"], box_px=2)
        m_st, sm_st = measure_hsc_stamp(st[f"{key_p}_n1_stat"], box_px=2)
        m_op, sm_op = measure_hsc_stamp(st[f"{key_p}_n1_opp"], box_px=2)
        m_n2, sm_n2 = measure_hsc_stamp(st[f"{key_p}_n2_mov"])
        m_n2n1, sm_n2n1 = measure_hsc_stamp(st[f"{key_p}_n2_at_n1"], box_px=2)
        m_n1n2, sm_n1n2 = measure_hsc_stamp(st[f"{key_p}_n1_at_n2"], box_px=2)
        passes_s2 = bool(m_n1["snr"] >= 5.0 and m_n2["snr"] >= 4.5 and abs(m_n2n1["snr_center"]) < 3.0 and abs(m_n1n2["snr_center"]) < 3.0)
        circ_geo = olo.solve_circular_orbit_distance(d["mjd1_mid_utc"], d["ra1"], d["dec1"], d["mjd2_mid_utc"], d["ra2"], d["dec2"], "T09", eph)
        dist_cls = olo.classify_ultradistant_circular(circ_geo, r_thresh_au=100.0)
        sol1 = eph.solar_altitude_deg(d["mjd1_mid_utc"], "T09")
        sol2 = eph.solar_altitude_deg(d["mjd2_mid_utc"], "T09")
        psf1 = d.get("local_stellar_psf_n1", {}).get("fwhm_geom_as", 0.70)
        psf2 = d.get("local_stellar_psf_n2", {}).get("fwhm_geom_as", 0.90)
        g1 = d.get("gaia_tie_n1", {}); g2 = d.get("gaia_tie_n2", {})
        m1_g = (d.get("morph_n1") or {}).get("fwhm_geom_as") or psf1
        m2_g = (d.get("morph_n2") or {}).get("fwhm_geom_as") or psf2
        w1 = max(psf1, min(m1_g, 2.0)); w2 = max(psf2, min(m2_g, 2.0))
        sig1_ra = round(max(0.05, math.hypot(1.414 * w1 / (2.355 * max(m_n1["snr"], 1.5)), max(g1.get("rms_dra_as", 0.04), 0.03))), 2)
        sig1_dc = round(max(0.05, math.hypot(1.414 * w1 / (2.355 * max(m_n1["snr"], 1.5)), max(g1.get("rms_ddec_as", 0.04), 0.03))), 2)
        sig2_ra = round(max(0.06, math.hypot(1.414 * w2 / (2.355 * max(m_n2["snr"], 1.5)), max(g2.get("rms_dra_as", 0.05), 0.04))), 2)
        sig2_dc = round(max(0.06, math.hypot(1.414 * w2 / (2.355 * max(m_n2["snr"], 1.5)), max(g2.get("rms_ddec_as", 0.05), 0.04))), 2)
        # Include exact per-pixel contributing-visit support & Stage-1 inverse-variance weight summary from NPZ if present!
        sup_sum = d.get("support_map_summary")
        if f"{key_p}_n1_n_contrib" in st:
            nc1 = st[f"{key_p}_n1_n_contrib"]; nc2 = st[f"{key_p}_n2_n_contrib"]
            iv1 = st[f"{key_p}_n1_sum_invvar"]; iv2 = st[f"{key_p}_n2_sum_invvar"]
            sup_sum = dict(
                n1_center_n_contrib=int(nc1[25, 25]),
                n1_5x5_min_max_contrib=[int(nc1[23:28, 23:28].min()), int(nc1[23:28, 23:28].max())],
                n1_center_sum_invvar=round(float(iv1[25, 25]), 3),
                n2_center_n_contrib=int(nc2[25, 25]),
                n2_5x5_min_max_contrib=[int(nc2[23:28, 23:28].min()), int(nc2[23:28, 23:28].max())],
                n2_center_sum_invvar=round(float(iv2[25, 25]), 3),
            )
        rec = dict(
            cand_id=cid, raw_checkpoint_key=d.get("raw_checkpoint_key"), patch=d["patch"],
            mjd1_mid_utc=d["mjd1_mid_utc"], mjd1_valid_mean_utc=d["mjd1_valid_mean_utc"],
            mjd1_span_hr=d["mjd1_span_hr"], n1_usable_visits=d["n1_usable_visits"],
            solar_alt_n1_deg=round(sol1, 2), ra1=d["ra1"], dec1=d["dec1"],
            mjd2_mid_utc=d["mjd2_mid_utc"], mjd2_valid_mean_utc=d["mjd2_valid_mean_utc"],
            mjd2_span_hr=d["mjd2_span_hr"], n2_usable_visits=d["n2_usable_visits"],
            solar_alt_n2_deg=round(sol2, 2), ra2=d["ra2"], dec2=d["dec2"],
            rmsRA_n1=sig1_ra, rmsDec_n1=sig1_dc, rmsRA_n2=sig2_ra, rmsDec_n2=sig2_dc,
            centroid_shift_n1_as=d.get("centroid_shift_n1_as"), centroid_shift_n2_as=d.get("centroid_shift_n2_as"),
            circular_geometry=circ_geo,
            ultradistant_class=dist_cls,
            gpu_snr1=d["gpu_snr1"], gpu_snr1_stat=d["gpu_snr1_stat"], gpu_snr1_opp=d["gpu_snr1_opp"],
            gpu_snr2=d["gpu_snr2"], gpu_snr2_lo1=d["gpu_snr2_lo1"], stage2_n2_lo1=d.get("stage2_n2_lo1"),
            offline_n1=m_n1, offline_h1=m_h1, offline_h2=m_h2, offline_stat=m_st, offline_opp=m_op, offline_n2=m_n2,
            offline_n2_h1=d.get("cutout_n2_h1"), offline_n2_h2=d.get("cutout_n2_h2"),
            cross_n2_at_n1=m_n2n1, cross_n1_at_n2=m_n1n2,
            morph_n1=d.get("morph_n1"), morph_n2=d.get("morph_n2"),
            local_stellar_psf_n1=d.get("local_stellar_psf_n1"), local_stellar_psf_n2=d.get("local_stellar_psf_n2"),
            gaia_tie_n1=g1, gaia_tie_n2=g2,
            support_map_summary=sup_sum,
            mask_bits_initial_n1=d.get("mask_bits_initial_n1"), mask_bits_initial_n2=d.get("mask_bits_initial_n2"),
            mask_bits_refined_n1=d.get("mask_bits_refined_n1"), mask_bits_refined_n2=d.get("mask_bits_refined_n2"),
            skybot_both_nights=d.get("skybot_both_nights"),
            n1_visit_membership=d.get("n1_visit_membership"), n2_visit_membership=d.get("n2_visit_membership"),
            passes_stage2_gate=passes_s2,
        )
        sp = dict(n1=sm_n1, h1=sm_h1, h2=sm_h2, stat=sm_st, opp=sm_op, n2=sm_n2, n2n1=sm_n2n1, n1n2=sm_n1n2, rec=rec)
        return rec, passes_s2, sp

    disc_verified, disc_rejected, rev_verified, rev_rejected = [], [], [], []
    disc_stamps, rev_stamps = {}, {}
    ades_t09_rows, t09_ledger = [], []

    for d in p1["discoveries"]:
        rec, ok, sp = evaluate_stamp_item(d)
        assert ok == (rec["cand_id"] in fwd_pass_ids), f"Unified pipeline mismatch on FWD {rec['cand_id']}!"
        if ok:
            assert rec["solar_alt_n1_deg"] < -18.0 and rec["solar_alt_n2_deg"] < -18.0
            disc_verified.append(rec)
            disc_stamps[rec["cand_id"]] = sp
            trk = rec["cand_id"].replace("HSC-", "").replace("-", "")[:7]
            for ni, (m_u, mv_u, ra_u, dec_u, sr_u, sd_u, m_obj, nv_u, sp_u, sa_u, vmem) in enumerate([
                (rec["mjd1_mid_utc"], rec["mjd1_valid_mean_utc"], rec["ra1"], rec["dec1"], rec["rmsRA_n1"], rec["rmsDec_n1"], rec["offline_n1"], rec["n1_usable_visits"], rec["mjd1_span_hr"], rec["solar_alt_n1_deg"], rec["n1_visit_membership"]),
                (rec["mjd2_mid_utc"], rec["mjd2_valid_mean_utc"], rec["ra2"], rec["dec2"], rec["rmsRA_n2"], rec["rmsDec_n2"], rec["offline_n2"], rec["n2_usable_visits"], rec["mjd2_span_hr"], rec["solar_alt_n2_deg"], rec["n2_visit_membership"]),
            ], start=1):
                rid = f"T09-{trk}-N{ni}"
                ades_t09_rows.append(dict(
                    row_id=rid, provID="", trkSub=trk, stn="T09",
                    mjd=m_u, ra=ra_u, dec=dec_u, rmsRA=sr_u, rmsDec=sd_u,
                    astCat="PS1", mag=m_obj["mag_ab"], rmsMag=m_obj["mag_err"], band="i", photCat="PS1",
                    notes="K",
                    remarks=f"Subaru HSC-SSP PDR3 Tract 9813 patch {rec['patch']} N{ni} ({nv_u} usable warps, span={sp_u:.2f}h, TAI-35s UTC)",
                ))
                t09_ledger.append(dict(
                    row_id=rid, trkSub=trk, cand_id=rec["cand_id"], stn="T09", patch=rec["patch"],
                    night=ni, obsTime_midrange_utc=mjd_to_iso_utc(m_u),
                    obsTime_valid_mean_utc=mjd_to_iso_utc(mv_u),
                    valid_mean_minus_midrange_sec=round((mv_u - m_u) * 86400.0, 2),
                    epoch_convention="Night UTC midrange at which moving shift-and-stack trajectory is evaluated; equal-weight nanmedian stack across usable visits; per-pixel contributing-visit counts and Stage-1 inverse-variance weights archived in pillar1_cosmos_stamps.npz.",
                    solar_alt_deg=sa_u, n_total_visits=len(vmem) if vmem else 0,
                    n_usable_visits=nv_u, span_hr=sp_u,
                    support_map_summary=rec.get("support_map_summary"),
                    visits=vmem,
                ))
        else:
            disc_rejected.append(rec)

    for d in p1["rev_null_forensics"]:
        rec, ok, sp = evaluate_stamp_item(d)
        assert ok == (rec["cand_id"] in rev_pass_ids), f"Unified pipeline mismatch on REV {rec['cand_id']}!"
        if ok:
            rev_verified.append(rec)
        else:
            rev_rejected.append(rec)
            rev_stamps[rec["cand_id"]] = sp

    # 2. Run the EXACT SAME run_unified_selection_pipeline on pre_dedup_planted_inj -> MATCH TRUTH LAST!
    inj_s2_pass, inj_global_dedup, inj_all_classified = run_unified_selection_pipeline(p1["pre_dedup_planted_inj"], eph, sep_as=3.0, r_thresh_au=100.0)
    inj_classified = []
    for item in inj_all_classified:
        c = item["cand"]
        is_real_sky = any(
            math.hypot((c["ra1"] - rd["ra1"]) * math.cos(math.radians(rd["dec1"])), c["dec1"] - rd["dec1"]) * 3600.0 < 3.0
            and math.hypot((c["ra2"] - rd["ra2"]) * math.cos(math.radians(rd["dec2"])), c["dec2"] - rd["dec2"]) * 3600.0 < 3.0
            for rd in disc_verified
        )
        if is_real_sky:
            continue
        inj_classified.append({**item, "matched_tid": None})

    # MATCH TRUTH LAST! Greedy 1-to-1 matching within 10 px (1.68") N1 and 12 px (2.02") N2!
    truth_trials = p1["global_720_truth_trials"]
    max_i_orb = max(t["i_orb_deg"] for t in truth_trials)
    n_i_gt35 = sum(1 for t in truth_trials if t["i_orb_deg"] > 35.0)
    assert n_i_gt35 == 0, f"Found {n_i_gt35} trials exceeding i_orb = 35.0 deg!"

    scored_trials = []
    used_det_idx = set()
    for tr in truth_trials:
        cosd1 = math.cos(math.radians(tr["dec1_true"]))
        cosd2 = math.cos(math.radians(tr["dec2_true"]))
        best_j, best_sep = None, 1e9
        for j, det in enumerate(inj_classified):
            if j in used_det_idx:
                continue
            c = det["cand"]
            s1 = math.hypot(((c["ra1"] - tr["ra1_true"] + 180.0) % 360.0 - 180.0) * cosd1, c["dec1"] - tr["dec1_true"]) * 3600.0
            s2 = math.hypot(((c["ra2"] - tr["ra2_true"] + 180.0) % 360.0 - 180.0) * cosd2, c["dec2"] - tr["dec2_true"]) * 3600.0
            if s1 < 10.0 * PIX_HSC and s2 < 12.0 * PIX_HSC and (s1 + s2) < best_sep:
                best_sep = s1 + s2; best_j = j
        if best_j is not None:
            used_det_idx.add(best_j)
            det = inj_classified[best_j]
            det["matched_tid"] = tr["trial_id"]
            c = det["cand"]; dc = det["dist_cls"]
            scored_trials.append(dict(
                trial_id=tr["trial_id"], owned_patch=tr["owned_patch"], detected_patch=c["patch"],
                regime=tr["regime"], mag=tr["mag"], r_true_au=tr["r_true_au"], i_orb_deg=tr["i_orb_deg"],
                stage2_detected=True,
                r_prograde_meas_au=dc["r_prograde_au"], r_retrograde_meas_au=dc["r_retrograde_au"],
                class_label=dc["label"],
                classified_ultradistant_ge100=bool(dc["is_ultradistant"]),
                seam_rescued=bool(c["patch"] != tr["owned_patch"]),
            ))
        else:
            scored_trials.append(dict(
                trial_id=tr["trial_id"], owned_patch=tr["owned_patch"], detected_patch=None,
                regime=tr["regime"], mag=tr["mag"], r_true_au=tr["r_true_au"], i_orb_deg=tr["i_orb_deg"],
                stage2_detected=False, r_prograde_meas_au=None, r_retrograde_meas_au=None,
                class_label="not_detected", classified_ultradistant_ge100=False, seam_rescued=False,
            ))

    # Archive detailed diagnostics of ALL unmatched planted-catalog detections (§8.3!)
    unmatched_inj_diagnostics = []
    for j, det in enumerate(inj_classified):
        if j not in used_det_idx:
            c = det["cand"]; dc = det["dist_cls"]
            unmatched_inj_diagnostics.append(dict(
                patch=c["patch"], ra1=c["ra1"], dec1=c["dec1"], ra2=c["ra2"], dec2=c["dec2"],
                n1_snr=c["cutout_n1"]["snr"], n2_snr=c["cutout_n2"]["snr"],
                class_label=dc["label"], r_prograde_meas_au=dc["r_prograde_au"], r_retrograde_meas_au=dc["r_retrograde_au"],
                note="Planted-field detection outside 10/12 px truth tolerance (earns 0 recovery credit; logged as potential planted-field contamination diagnostic without altering unplanted 0/16 count).",
            ))
    n_unmatched_inj_fps = len(unmatched_inj_diagnostics)

    # Exact measurement-to-classification leakage matrix across all 3 true distance bins!
    leakage_matrix = {}
    for reg in ("r_45_100", "r_100_160", "r_160_270"):
        sub_r = [t for t in scored_trials if t["regime"] == reg]
        leakage_matrix[reg] = dict(
            n_trials=len(sub_r),
            n_stage2_detected=sum(1 for t in sub_r if t["stage2_detected"]),
            n_classified_ultradistant_ge100=sum(1 for t in sub_r if t["classified_ultradistant_ge100"]),
            n_classified_near_prograde_lt100=sum(1 for t in sub_r if t["class_label"] in ("near_prograde", "near_prograde_ambig_retro")),
            n_classified_retro_or_no_root=sum(1 for t in sub_r if t["class_label"] in ("retrograde_only_ge_thresh", "retrograde_only_lt_thresh", "no_circular_root")),
            n_seam_rescued=sum(1 for t in sub_r if t["seam_rescued"]),
        )

    ps = p1["patch_summaries"]
    patch_list = [x["patch"] for x in ps]
    px_area_deg2 = (PIX_HSC / 3600.0) ** 2
    patch_areas = np.array([int(x["owned_unique_pixels"]) * px_area_deg2 for x in ps], dtype=np.float64)
    area_unique_exact = float(np.sum(patch_areas))
    mags_s = ["25.5", "26.2", "26.8"]

    obs_ultradist_fwd = sum(1 for d in disc_verified if d["ultradistant_class"]["is_ultradistant"])
    obs_ultradist_rev = sum(1 for d in rev_verified if d["ultradistant_class"]["is_ultradistant"])
    obs_near_prograde_lt100_fwd = sum(1 for d in disc_verified if d["ultradistant_class"]["label"] in ("near_prograde", "near_prograde_ambig_retro"))
    obs_prograde_in_45_100_fwd = sum(
        1 for d in disc_verified
        if d["ultradistant_class"]["r_prograde_au"] is not None and 45.0 <= d["ultradistant_class"]["r_prograde_au"] < 100.0
    )

    rng = np.random.default_rng(42)
    boot_idx = rng.integers(0, len(patch_list), size=(2000, len(patch_list)))

    unified_by_regime = {}
    for reg in ("r_45_100", "r_100_160", "r_160_270"):
        is_zero_bin = (reg in ("r_100_160", "r_160_270")) and (obs_ultradist_fwd == 0)
        unified_by_regime[reg] = {}
        for ms in mags_s:
            mf = float(ms)
            sub = [t for t in scored_trials if t["regime"] == reg and abs(float(t["mag"]) - mf) < 1e-4]
            n_tot = len(sub)
            # Explicit class membership (NEVER by negation, so no_circular_root/retrograde_only never enter near bin!)
            if reg in ("r_100_160", "r_160_270"):
                pass_fn = lambda t: t["classified_ultradistant_ge100"]
            else:
                pass_fn = lambda t: t["class_label"] in ("near_prograde", "near_prograde_ambig_retro")

            n_s2_det = sum(1 for t in sub if t["stage2_detected"])
            n_matched = sum(1 for t in sub if pass_fn(t))
            c_matched = n_matched / max(n_tot, 1)
            cp68_lo, cp68_hi = clopper_pearson(n_matched, n_tot, alpha=0.31731050786291415)
            cp95_lo, cp95_hi = clopper_pearson(n_matched, n_tot, alpha=0.05)

            k_p = np.array([sum(1 for t in sub if t["owned_patch"] == p and pass_fn(t)) for p in patch_list], dtype=np.float64)
            n_p = np.array([sum(1 for t in sub if t["owned_patch"] == p) for p in patch_list], dtype=np.float64)
            a_eff = float(np.sum(patch_areas * (k_p / np.maximum(n_p, 1.0))))
            a_eff_cp68_lo = area_unique_exact * cp68_lo
            a_eff_cp68_hi = area_unique_exact * cp68_hi
            ref_sens = 2.995732 / a_eff if a_eff > 0 else None
            sig_cp68_lo = 2.995732 / a_eff_cp68_hi if a_eff_cp68_hi > 0 else None
            sig_cp68_hi = 2.995732 / a_eff_cp68_lo if a_eff_cp68_lo > 0 else None

            # RETAIN ALL 2,000 BOOTSTRAP RESAMPLES (including zero-exposure draws as +inf; Astra R3 §8.4!)
            b_aeff = np.sum(patch_areas[boot_idx] * (k_p[boot_idx] / np.maximum(n_p[boot_idx], 1.0)), axis=1)
            n_zero_b = int(np.sum(b_aeff <= 1e-12))
            b_sig_all = np.where(b_aeff > 1e-12, 2.995732 / np.maximum(b_aeff, 1e-30), np.inf)
            b_sig_sorted = np.sort(b_sig_all)

            def _safe_inf_percentile(sorted_arr, q_pct):
                pos = (q_pct / 100.0) * (len(sorted_arr) - 1)
                lo_i = int(math.floor(pos)); hi_i = int(math.ceil(pos))
                v_lo, v_hi = float(sorted_arr[lo_i]), float(sorted_arr[hi_i])
                if not (math.isfinite(v_lo) and math.isfinite(v_hi)):
                    return None
                return round(v_lo + (pos - lo_i) * (v_hi - v_lo), 2)

            p16_val = _safe_inf_percentile(b_sig_sorted, 16.0)
            p84_val = _safe_inf_percentile(b_sig_sorted, 84.0)

            sig_beta_exact, gj_err = solve_beta_mixture_sigma95_exact(patch_areas, k_p, n_p) if (is_zero_bin and a_eff > 0) else (None, None)

            unified_by_regime[reg][ms] = dict(
                n_trials=n_tot,
                n_stage2_detected=n_s2_det,
                n_matched_end_to_end=n_matched,
                comp_matched_end_to_end=round(c_matched, 4),
                cp68_comp_lo=round(cp68_lo, 4), cp68_comp_hi=round(cp68_hi, 4),
                cp95_comp_lo=round(cp95_lo, 4), cp95_comp_hi=round(cp95_hi, 4),
                a_eff_deg2=round(a_eff, 6),
                observed_ultradistant_ge100_count=0 if is_zero_bin else None,
                observed_prograde_lt100_count=None if is_zero_bin else obs_near_prograde_lt100_fwd,
                observed_prograde_in_45_100_count=None if is_zero_bin else obs_prograde_in_45_100_fwd,
                is_verified_zero_count_bin=bool(is_zero_bin),
                sigma95_conditional_measured_deg2=round(ref_sens, 2) if (is_zero_bin and ref_sens is not None) else None,
                sigma95_beta_mixture_homogeneous_model_deg2=sig_beta_exact,
                beta_mixture_gauss_jacobi_residual=gj_err,
                beta_mixture_scope_note="Deterministic exact 1F1(k, n+1, -s*Sigma)=0.05 root under idealized homogeneous Beta(k, n-k+1) calibration; NOT a general frequentist population-coverage guarantee under patch-correlated seeing.",
                reference_hypothetical_zero_sens_deg2=round(ref_sens, 2) if ref_sens is not None else None,
                cp68_sens_lo=round(sig_cp68_lo, 2) if sig_cp68_lo is not None else None,
                cp68_sens_hi=round(sig_cp68_hi, 2) if sig_cp68_hi is not None else None,
                boot_sens_p16=p16_val,
                boot_sens_p84=p84_val,
                boot_sens_p16_unconstrained=bool(p16_val is None),
                boot_sens_p84_unconstrained=bool(p84_val is None),
                boot_n_positive_draws=int(2000 - n_zero_b),
                boot_n_zero_exposure_draws=n_zero_b,
            )

    out_p1 = dict(
        survey=p1["survey"],
        n_patches=len(ps),
        unique_geometric_union_pixels=p1["unique_geometric_union_pixels"],
        unique_geometric_union_flat_deg2=round(area_unique_exact, 9),
        unique_geometric_union_tan_deg2=p1["unique_geometric_union_tan_deg2"],
        nominal_overlapping_gross_deg2=p1["nominal_overlapping_gross_deg2"],
        tai_utc_correction_applied_sec=p1["tai_utc_correction_applied_sec"],
        inclination_prior_description=p1["inclination_prior_description"],
        max_injected_i_orb_deg=round(max_i_orb, 4),
        n_injected_i_orb_gt_35=int(n_i_gt35),
        psf_planting_description=p1["psf_planting_description"],
        precision_note=p1["precision_note"],
        decision_rule=p1["decision_rule"],
        unified_selection_tie_regression_passed=bool(tie_reg_ok),
        hsc_id_crosswalk=p1["hsc_id_crosswalk"],
        insertion_geometry_audit=p1["insertion_geometry_audit"],
        pre_dedup_counts=dict(
            real_fwd_stage1_ratio=len(p1["pre_dedup_real_fwd"]),
            real_rev_stage1_ratio=len(p1["pre_dedup_real_rev"]),
            planted_inj_stage1_ratio=len(p1["pre_dedup_planted_inj"]),
            planted_inj_stage2_pass_pre_dedup=len(inj_s2_pass),
            planted_inj_global_dedup_excl_real=len(inj_classified),
            unmatched_planted_detections=int(n_unmatched_inj_fps),
        ),
        unmatched_planted_diagnostics=unmatched_inj_diagnostics,
        fwd_total=len(disc_verified),
        rev_null_total=len(rev_verified),
        ultradistant_r_ge_100au_fwd=int(obs_ultradist_fwd),
        ultradistant_r_ge_100au_rev=int(obs_ultradist_rev),
        near_prograde_lt_100au_fwd=int(obs_near_prograde_lt100_fwd),
        prograde_in_45_100au_fwd=int(obs_prograde_in_45_100_fwd),
        discoveries=disc_verified,
        rejected_stage1_masked_artifacts_fwd=disc_rejected,
        rejected_stage1_masked_artifacts_rev=rev_rejected,
        ultra_watch_forensics=p1.get("ultra_watch_forensics", []),
        n_ultra_watch_entries=len(p1.get("ultra_watch_forensics", [])),
        measurement_to_classification_leakage=leakage_matrix,
        unified_matched_selection_by_regime=unified_by_regime,
        total_unified_blind_injections=len(truth_trials),
        patch_summaries=ps,
    )
    return out_p1, disc_stamps, rev_stamps, ades_t09_rows, t09_ledger


def write_ades_psv_v3(rows, context_cfg, out_path, xsd_path):
    """Write single-telescope ADES 2017 PSV and validate strictly against official submit_v2017.xsd (0 errors!)."""
    lines = [
        "# version=2017",
        "# observatory",
        f"! mpcCode {context_cfg['mpcCode']}",
        f"! name {context_cfg['obsName']}",
        "# submitter",
        "! name D. Jimenez Alba",
        "# observers",
        f"! name {context_cfg['observers']}",
        "# measurers",
        "! name D. Jimenez Alba (Claudestronomy 2 Offline Pipeline v4)",
        "# telescope",
        "! design Reflector",
        f"! aperture {context_cfg['aperture']}",
        "! detector CCD",
        "provID     |trkSub |mode|stn|obsTime                |ra        |dec       |rmsRA|rmsDec|astCat|mag   |rmsMag|band|photCat|notes|remarks",
    ]
    for r in rows:
        has_mag = r["mag"] is not None
        ms = f"{r['mag']:6.2f}" if has_mag else "      "
        es = f"{r['rmsMag']:6.2f}" if (has_mag and r["rmsMag"] is not None) else "      "
        bd = f"{r['band']:4s}" if has_mag else "    "
        pc = f"{r['photCat']:7s}" if has_mag else "       "
        rem = str(r.get("remarks", "")).replace("|", "/")[:295]
        lines.append(
            f"{r['provID']:11s}|{r['trkSub']:7s}|CCD |{r['stn']:3s}|{mjd_to_iso_utc(r['mjd']):23s}|"
            f"{r['ra']:10.6f}|{r['dec']:+10.6f}|{r['rmsRA']:5.2f}|{r['rmsDec']:6.2f}|{r['astCat']:6s}|"
            f"{ms}|{es}|{bd}|{pc}|{r['notes']:5s}|{rem}"
        )
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    v_res = av.validate_ades_psv(out_path, xsd_path)
    if not v_res["valid"] or v_res["n_errors"] != 0:
        raise AssertionError(f"ADES 2017 XSD validation FAILED for {out_path}: {v_res['errors'][:5]}")
    return v_res


def plot_fig1_pillar2_stamps(p2, pcache, out_path):
    objs = ["2015 UH87", "2016 TP120", "2023 PW4"]
    fig, axes = plt.subplots(3, 5, figsize=(16.2, 9.6), dpi=300)
    col_titles = [
        "Primary DECam Stack",
        "Split-Half / Single-Night Check",
        "Off-Epoch Static Sky Control",
        "Worst Matched Shifted Control (+/-26\")",
        "Randomized Blind Shams (Ident. Vet)",
    ]
    for c, ct in enumerate(col_titles):
        axes[0, c].set_title(ct, fontsize=9.4, fontweight="bold", pad=8)

    ext = [10.5, -10.5, -10.5, 10.5]
    for r_i, des in enumerate(objs):
        pc = pcache[des]
        obj = p2["objects"][des]
        pk = pc["pk_main"]
        ax = axes[r_i, 0]
        ax.imshow(pc["smap_main"], origin="lower", cmap="magma", vmin=-2.0, vmax=max(6.5, pk["snr"] * 0.95), extent=ext)
        ax.plot(pk["dra_as"], pk["ddec_as"], "+", color="#76E5FC", ms=10, mew=1.4)
        ax.set_ylabel(f"{des}\n(r_bary={obj['r_epoch_bary_au']:.1f} AU)\ndDec (arcsec)", fontweight="bold")
        ax.text(0.04, 0.95, f"SNR={pk['snr']:.2f} (LO1={pk['lo1_snr']:.2f})\n{pk['n_pos']}/{pk['n_frames']} pos", transform=ax.transAxes, va="top", ha="left", color="white", fontsize=7.6, bbox=dict(fc="#000000", alpha=0.68, pad=2, lw=0))

        ax = axes[r_i, 1]
        ax.imshow(pc["smap_alt"], origin="lower", cmap="magma", vmin=-2.0, vmax=6.5, extent=ext)
        ax.plot(pk["dra_as"], pk["ddec_as"], "+", color="#76E5FC", ms=8, mew=1.1, alpha=0.75)
        ax.text(0.04, 0.95, pc["alt_lbl"], transform=ax.transAxes, va="top", ha="left", color="white", fontsize=7.3, bbox=dict(fc="#000000", alpha=0.68, pad=2, lw=0))

        ax = axes[r_i, 2]
        ax.imshow(pc["smap_off"], origin="lower", cmap="magma", vmin=-2.0, vmax=6.5, extent=ext)
        ax.plot(0, 0, "+", color="#76E5FC", ms=9, mew=1.1)
        om = pc["off_meta"]
        off_sub_s = " (r subset)" if des == "2023 PW4" else ""
        ax.text(0.04, 0.95, f"n={om['n']} off-sky{off_sub_s}\ncenter S/N={om['stack_center_snr']:+.2f}", transform=ax.transAxes, va="top", ha="left", color="white", fontsize=7.4, bbox=dict(fc="#000000", alpha=0.68, pad=2, lw=0))

        ax = axes[r_i, 3]
        ax.imshow(pc["smap_null"], origin="lower", cmap="magma", vmin=-2.0, vmax=6.5, extent=ext)
        ax.text(0.04, 0.95, pc["null_lbl"], transform=ax.transAxes, va="top", ha="left", color="white", fontsize=7.0, bbox=dict(fc="#000000", alpha=0.72, pad=2, lw=0))

        ax = axes[r_i, 4]
        inj = pc["inj_plot"]
        ok_t = [t for t in inj["planted_trials"] if t["recovered_identical_vet"]]
        fl_t = [t for t in inj["planted_trials"] if not t["recovered_identical_vet"]]
        if ok_t:
            ax.scatter([t["rad_err_as"] for t in ok_t], [t["meas_snr"] for t in ok_t], c="#1B7837", s=22, alpha=0.88, edgecolors="k", lw=0.4, label=f"Planted vetted ({len(ok_t)}/{inj['n_planted']}, {inj['n_planted_complete_frames']}/{inj['n_planted']} full)")
        if fl_t:
            # Slightly repel near-coincident failed crosses for visual legibility while preserving data scale
            fx = [t["rad_err_as"] for t in fl_t]
            fy = [t["meas_snr"] for t in fl_t]
            ax.scatter(fx, fy, c="#D73027", marker="x", s=22, lw=1.15, alpha=0.90, label=f"Missed/unvetted ({len(fl_t)}/{inj['n_planted']})")
        if inj["empty_sham_max_snr"] is not None:
            ax.axhspan(
                0.0, inj["empty_sham_max_snr"], color="#888888", alpha=0.14,
                label=f"Empty max={inj['empty_sham_max_snr']:.2f} ({inj['empty_sham_fp_identical_vet']}/{inj['n_empty_shams']} img, {inj['empty_sham_fp_end_to_end_orbit']}/{inj['n_empty_shams']} orb)",
            )
        ax.axhline(4.5, color="#444444", ls="--", lw=0.9)
        ax.axvline(0.8, color="#444444", ls=":", lw=0.9)
        all_errs = [t["rad_err_as"] for t in inj["planted_trials"]]
        all_snrs = [t["meas_snr"] for t in inj["planted_trials"]]
        ax.set_xlim(0.0, max(1.15, min(6.5, max(all_errs) * 1.15 if all_errs else 1.2)))
        ax.set_ylim(min(2.2, min(all_snrs) - 0.6 if all_snrs else 2.2), max(15.2, max(all_snrs) + 2.5 if all_snrs else 15.2))
        ax.set_ylabel("Blind Peak SNR")
        ax.grid(alpha=0.25)
        ax.legend(loc="upper right", fontsize=6.1, frameon=True, framealpha=0.92)
        if r_i == 2:
            ax.set_xlabel("Radial Astrometric Error (arcsec)")
        for c_i in range(4):
            axes[r_i, c_i].set_xlim(10.5, -10.5)
            axes[r_i, c_i].set_ylim(-10.5, 10.5)
            if r_i == 2:
                axes[r_i, c_i].set_xlabel("dRA (arcsec, E left)")

    fig.suptitle("Pillar 2 (v4): Gaia DR3-Tied DECam Locks, Matched Controls, and Complete-Frame Randomized Blind Shams", fontsize=11.5, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    fig.savefig(out_path, dpi=300, metadata=PNG_META)
    plt.close(fig)


def plot_fig2_pillar2_orbits(p2, pcache, dyn, tp_clone_names, out_path):
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 10.0), dpi=300)
    colors = {"2015 UH87": "#1F77B4", "2016 TP120": "#D95F02", "2023 PW4": "#2CA02C"}

    # (a) Common-epoch MJD 60000 5,000-clone posterior shrinkage (EXACT visible counts + ZERO legend overlap!)
    ax = axes[0, 0]
    pw_vis_cnt = 0
    plotted_pts = []
    for des in ["2015 UH87", "2016 TP120", "2023 PW4"]:
        el_m = pcache[des]["el_m"]; el_f = pcache[des]["el_f"]
        am, qm = el_m["clone_a"][::5], el_m["clone_q"][::5]
        af, qf = el_f["clone_a"][::5], el_f["clone_q"][::5]
        m_vis = (am >= 50) & (am <= 245) & (qm >= 32.5) & (qm <= 45.2)
        if des == "2023 PW4":
            pw_vis_cnt = int(np.sum(m_vis))
        ax.scatter(am[m_vis], qm[m_vis], s=6.5, alpha=0.20, color=colors[des], label=f"{des} MPC (68% hw={0.5*el_m['a_iq68']:.1f} AU)")
        ax.scatter(af, qf, s=10.5, alpha=0.82, color=colors[des], edgecolors="k", lw=0.20, label=f"{des} +DECam (68% hw={0.5*el_f['a_iq68']:.2f} AU)")
        for xv, yv in zip(am[m_vis], qm[m_vis]):
            plotted_pts.append((float(xv), float(yv)))
        for xv, yv in zip(af, qf):
            plotted_pts.append((float(xv), float(yv)))
    ax.axhline(40.0, color="#666666", ls="--", lw=1.0, label="Reference threshold q = 40 AU")
    pw_m = pcache["2023 PW4"]["el_m"]
    n_pw_unb = pw_m["n_unbound_clones"]
    n_pw_off = int(np.sum((pw_m["clone_a"] > 245.0) | (pw_m["clone_a"] < 50.0) | (pw_m["clone_q"] < 32.5) | (pw_m["clone_q"] > 45.2)))
    ax.text(
        0.02, 0.03,
        f"Common-epoch MJD 60000 (5,000 draws; every 5th sampled)\nPW4 MPC: {pw_vis_cnt} visible, {pw_m['n_bound_clones']}/5000 bound ({n_pw_unb} unbound);\n{n_pw_off} bound draws outside [50,245]x[32.5,45.2] AU",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=6.6, color="#333333",
        bbox=dict(fc="#FFFFFF", alpha=0.95, pad=2.5, ec="#CCCCCC"),
    )
    ax.set_xlim(50, 245); ax.set_ylim(32.5, 45.2)
    ax.set_xlabel("Common-Epoch (MJD 60000) Barycentric Semi-Major Axis a (AU)")
    ax.set_ylabel("Common-Epoch Perihelion Distance q (AU)")
    ax.set_title("(a) 5-Body N-Body Common-Epoch 5,000-Clone Shrinkage", fontweight="bold")
    ax.grid(alpha=0.25)
    # Place legend in completely empty upper band (q in [41.3, 45.2], ZERO TP120 points!)
    leg_a = ax.legend(loc="upper right", ncol=2, fontsize=6.0, framealpha=0.95, columnspacing=0.8, handletextpad=0.35)

    # (b) ALL 12 LOO-CV opposition groups + UH87 hold-2015 bound competitor (13 complete bars, zero omitted!)
    ax = axes[0, 1]
    uh_h15 = p2["objects"]["2015 UH87"]["loocv_hold2015_competitor_comparison"]
    entries = [("UH87\nH15\n(Bnd)", uh_h15["mpc_rest_bound_competitor"]["group_rms_as"], "#A6CEE3")]
    short_map = {"2015 UH87": ("UH87", "#1F77B4"), "2016 TP120": ("TP120", "#D95F02"), "2023 PW4": ("PW4", "#2CA02C")}
    for des in ("2015 UH87", "2016 TP120", "2023 PW4"):
        sh, col = short_map[des]
        for gk, gv in p2["objects"][des]["loocv_all_oppositions"].items():
            yr = gk.split("_")[-1][2:]
            entries.append((f"{sh}\nH{yr}\n({gv['n_rows']})", gv["group_rms_as"], col))
    labels = [e[0] for e in entries]; vals = [e[1] for e in entries]; bar_c = [e[2] for e in entries]
    x_pos = np.arange(len(labels))
    bars = ax.bar(x_pos, vals, color=bar_c, edgecolor="k", lw=0.5)
    ax.set_yscale("log")
    ax.set_ylim(0.05, max(vals) * 3.2)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2.0, v * 1.15, f"{v:.2f}\"", ha="center", va="bottom", fontsize=6.1, fontweight="bold")
    ax.set_xticks(x_pos); ax.set_xticklabels(labels, fontsize=6.0)
    ax.set_ylabel("Full Held-Out Group RMS (arcsec, log)")
    ax.set_title("(b) Complete Post-Selection LOO-CV (All 12 Groups + Bound Rival)", fontweight="bold")
    ax.grid(axis="y", alpha=0.25)

    # (c) 50-kyr SAMPLED (10-yr Cadence) COM-Centered q(t) + 12-Clone TP120 Envelope!
    ax = axes[1, 0]
    t_kyr = np.array(dyn["t_yr_plot"]) / 1000.0
    c_mat = np.array([dyn["objects"][c]["q_series_plot"] for c in tp_clone_names], dtype=np.float64)
    tp12c = p2["objects"]["2016 TP120"]["secular_50kyr_sampled_12clone_ensemble"]
    ax.fill_between(t_kyr, np.min(c_mat, axis=0), np.max(c_mat, axis=0), color=colors["2016 TP120"], alpha=0.25,
                    label=f"TP120 12-clone sampled [{tp12c['q_min_sampled_across_all_clones']:.3f}, {tp12c['q_max_sampled_across_all_clones']:.3f}]")
    for des in ["2015 UH87", "2016 TP120", "2023 PW4"]:
        d_o = dyn["objects"][des]
        ax.plot(t_kyr, d_o["q_series_plot"], color=colors[des], lw=1.75,
                label=f"{des}: sampled q=[{d_o['q_min_sampled']:.3f}, {d_o['q_max_sampled']:.3f}] AU")
    ax.axhline(30.1, color="#444444", ls=":", lw=1.0, label="Neptune a = 30.1 AU")
    ax.axhline(40.0, color="#888888", ls="--", lw=0.9, label="Diagnostic threshold q = 40.0 AU")
    ax.set_xlim(0, 50.0); ax.set_ylim(29.2, 42.5)
    ax.set_xlabel(f"Integration Time (kyr, 501 plotted pts from {dyn['n_samples']:,} 10-yr COM-centered DOP853 samples)")
    ax.set_ylabel("5-Body COM-Centered Sampled q(t) (AU)")
    ax.set_title(f"(c) 50-kyr Sampled (10-yr Cadence) q(t) (max |dE/E0|={dyn['max_rel_energy_drift']:.1e})", fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=6.6, framealpha=0.94)

    # (d) TRUE Common-Pixel Forced Multi-Band Photometry for BOTH TP120 AND PW4 (widened y-axis + dodged z!)
    ax = axes[1, 1]
    wav = {"g": 477.0, "r": 623.0, "i": 762.0, "z": 913.0}
    sed_tp = p2["objects"]["2016 TP120"]["forced_4band_sed_common_pixel"]
    b_tp = [b for b in ("g", "r", "i", "z") if sed_tp.get(b, {}).get("mag_ab") is not None]
    x_tp = [wav[b] - (7.0 if b == "z" else 0.0) for b in b_tp]
    ax.errorbar(x_tp, [sed_tp[b]["mag_ab"] for b in b_tp], yerr=[sed_tp[b]["mag_err"] for b in b_tp],
                fmt="o-", color=colors["2016 TP120"], lw=1.7, ms=6, capsize=3, label="2016 TP120 (common-pixel forced g,r,i[1f],z)")
    if "i" in b_tp:
        ax.annotate("n=1 frame\n(noisy)", xy=(wav["i"], sed_tp["i"]["mag_ab"]), xytext=(wav["i"] + 16, sed_tp["i"]["mag_ab"] - 0.52),
                    fontsize=6.9, color=colors["2016 TP120"], arrowprops=dict(arrowstyle="->", color=colors["2016 TP120"], lw=0.8))
    sed_pw = p2["objects"]["2023 PW4"]["band_forced_common_pixel_2022"]
    b_pw = [b for b in ("r", "i", "z") if sed_pw.get(b, {}).get("mag_ab") is not None]
    x_pw = [wav[b] + (7.0 if b == "z" else 0.0) for b in b_pw]
    ax.errorbar(x_pw, [sed_pw[b]["mag_ab"] for b in b_pw], yerr=[sed_pw[b]["mag_err"] for b in b_pw],
                fmt="s-", color=colors["2023 PW4"], lw=1.7, ms=6, capsize=3, label="2023 PW4 (common-pixel forced r,i,z)")
    u24 = p2["objects"]["2015 UH87"]["decam_2024_r_full_stack"]
    ax.errorbar([wav["r"]], [u24["mag_ab"]], yerr=[u24["mag_err"]], fmt="^", color=colors["2015 UH87"], ms=7, capsize=3, label=f"2015 UH87 (2024 r={u24['mag_ab']:.2f})")
    ax.invert_yaxis()
    ax.set_xlim(430, 960); ax.set_ylim(25.95, 21.8)
    ax.set_xticks([477, 623, 762, 913]); ax.set_xticklabels(["g (477nm)", "r (623nm)", "i (762nm)", "z (913nm)"])
    ax.set_xlabel("DECam Filter Effective Wavelength (z slightly offset for visibility)")
    ax.set_ylabel("Empirical PS1-Calibrated AB Magnitude")
    ax.set_title("(d) Common-Pixel Forced Multi-Band Empirical PS1 Photometry", fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", fontsize=6.9, framealpha=0.94)

    fig.suptitle("Pillar 2 (v4): Common-Epoch Orbits, Complete 12-Group LOO-CV, 10-yr Sampled Dynamics, and Common-Pixel SEDs", fontsize=11.4, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])

    # Programmatic assertion: ZERO plotted marker centers inside Panel (a) legend bbox!
    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    leg_bb = leg_a.get_window_extent(ren)
    n_hit = 0
    for px_d, py_d in plotted_pts:
        xd, yd = axes[0, 0].transData.transform((px_d, py_d))
        if leg_bb.contains(xd, yd):
            n_hit += 1
    assert n_hit == 0, f"Fig 2a legend overlaps {n_hit} plotted marker centers!"

    fig.savefig(out_path, dpi=300, metadata=PNG_META)
    plt.close(fig)


def plot_fig3_pillar1_candidates(p1, disc_stamps, rev_stamps, out_path):
    """Display all 4 retained FWD candidates PLUS symmetrically archived rejected control REV-NULL-01!"""
    rows_spec = [(d["cand_id"], disc_stamps[d["cand_id"]], False) for d in p1["discoveries"]]
    if p1["rejected_stage1_masked_artifacts_rev"]:
        rc = p1["rejected_stage1_masked_artifacts_rev"][0]
        if rc["cand_id"] in rev_stamps:
            rows_spec.append((rc["cand_id"], rev_stamps[rc["cand_id"]], True))

    n_row = max(1, len(rows_spec))
    cols = [
        ("n1", "N1 Moving (30w)"), ("h1", "N1 Half-1"), ("h2", "N1 Half-2"),
        ("stat", "N1 Static (v=0)"), ("opp", "N1 Reversed (-v)"),
        ("n2", "N2 Moving (8w)"), ("n2n1", "N2@N1 Blank"), ("n1n2", "N1@N2 Blank"),
    ]
    n_col = len(cols)
    fig, axes = plt.subplots(n_row, n_col, figsize=(2.05 * n_col, 2.25 * n_row + 1.05), dpi=300, squeeze=False)
    for c_i, (_, t_lbl) in enumerate(cols):
        axes[0, c_i].set_title(t_lbl, fontsize=8.8, fontweight="bold", pad=6)
    ext = [4.2, -4.2, -4.2, 4.2]

    for r_i, (cid, ds, is_rev) in enumerate(rows_spec):
        rec = ds["rec"]
        cg = rec["circular_geometry"]
        m1 = rec.get("morph_n1"); m2 = rec.get("morph_n2")
        p1s = rec.get("local_stellar_psf_n1", {}).get("fwhm_geom_as", 0.0)
        p2s = rec.get("local_stellar_psf_n2", {}).get("fwhm_geom_as", 0.0)
        for c_i, (k_col, _) in enumerate(cols):
            ax = axes[r_i, c_i]
            img = ds[k_col]
            vmax = max(6.5, rec["offline_n1"]["snr"] * 0.9) if k_col == "n1" else 6.5
            ax.imshow(img, origin="lower", cmap="magma", vmin=-2.0, vmax=vmax, extent=ext)
            ax.plot(0, 0, "+", color="#76E5FC", ms=7, mew=1.0)
            ax.set_xlim(4.2, -4.2); ax.set_ylim(-4.2, 4.2)
            if is_rev:
                for spn in ax.spines.values():
                    spn.set_edgecolor("#C0392B"); spn.set_linewidth(1.4)
            if c_i == 0:
                if is_rev:
                    ax.set_ylabel(f"{cid} (p={rec['patch']})\n[REJECTED REV CTRL]\n(arcsec)", fontsize=7.3, fontweight="bold", color="#A93226")
                    lbl = f"N1={rec['offline_n1']['snr']:.2f} (<5.0 FAIL)\nGPU S1={rec['gpu_snr1']:.1f}"
                else:
                    ax.set_ylabel(
                        f"{cid} (p={rec['patch']})\nr_circ={cg['r_circular_prograde_au']:.1f} / {cg['r_circular_retrograde_au']:.1f} AU\n(pro / retro branches)",
                        fontsize=7.3, fontweight="bold",
                    )
                    ms_s = f"{rec['offline_n1']['mag_ab']:.2f}" if rec["offline_n1"]["mag_ab"] is not None else "N/A"
                    f1_s = f"{m1['fwhm_minor_as']:.2f}x{m1['fwhm_major_as']:.2f}\"" if m1 else "N/A"
                    lbl = f"S/N={rec['offline_n1']['snr']:.1f}, i={ms_s}\nFWHM={f1_s} (star {p1s:.2f}\")"
            elif c_i == 1:
                lbl = f"H1={rec['offline_h1']['snr']:.1f}"
            elif c_i == 2:
                lbl = f"H2={rec['offline_h2']['snr']:.1f}"
            elif c_i == 3:
                lbl = f"v=0: {rec['offline_stat']['snr_center']:+.1f}"
            elif c_i == 4:
                lbl = f"-v: {rec['offline_opp']['snr_center']:+.1f}"
            elif c_i == 5:
                f2_s = f"{m2['fwhm_minor_as']:.2f}x{m2['fwhm_major_as']:.2f}\"" if m2 else "N/A"
                f_lo = rec["stage2_n2_lo1"] if rec["stage2_n2_lo1"] is not None else 0.0
                lbl = f"S2={rec['offline_n2']['snr']:.1f} (S2LO1={f_lo:.1f})\nGPU_LO1={rec['gpu_snr2_lo1']:.1f}\nFWHM={f2_s} (star {p2s:.2f}\")"
            elif c_i == 6:
                lbl = f"N2@N1={rec['cross_n2_at_n1']['snr_center']:+.2f}"
            else:
                lbl = f"N1@N2={rec['cross_n1_at_n2']['snr_center']:+.2f}"
            ax.text(0.03, 0.96, lbl, transform=ax.transAxes, va="top", ha="left", color="white", fontsize=6.2, bbox=dict(fc="#000000", alpha=0.70, pad=1.6, lw=0))
            if r_i == n_row - 1:
                ax.set_xlabel("dRA (arcsec)", fontsize=7.5)
            else:
                ax.set_xticklabels([])
            if c_i > 0:
                ax.set_yticklabels([])
    fig.suptitle(
        f"Pillar 1 (v4): Subaru 8.2m HSC COSMOS 2014 Candidates (FWD={p1['fwd_total']} vs REV_NULL={p1['rev_null_total']}) + Rejected Control REV-NULL-01",
        fontsize=10.6, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.965])
    fig.savefig(out_path, dpi=300, metadata=PNG_META)
    plt.close(fig)


def plot_fig4_pillar1_limits(p1, out_path):
    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=300)
    mags_f = [25.5, 26.2, 26.8]
    mags_s = ["25.5", "26.2", "26.8"]
    unif = p1["unified_matched_selection_by_regime"]

    # (a) Matched End-to-End 16-Patch Efficiency (Exact i_orb <= 35.0 deg, Empirical 2D PSF, Dodged for 0 overlap!)
    ax = axes[0]
    n_tot_orb = int(p1["total_unified_blind_injections"])
    n_45 = sum(int(unif["r_45_100"][m]["n_trials"]) for m in mags_s)
    n_100 = sum(int(unif["r_100_160"][m]["n_trials"]) for m in mags_s)
    n_160 = sum(int(unif["r_160_270"][m]["n_trials"]) for m in mags_s)
    styles = [
        ("r_45_100",  "o--", "#4E79A7", -0.028, f"r = 45-100 AU ({n_45} orbits, matched <100 AU)"),
        ("r_100_160", "D-",  "#C0392B",  0.000, f"r = 100-160 AU Farfarout ({n_100} orbits, matched >=100 AU)"),
        ("r_160_270", "^:",  "#2CA02C", +0.028, f"r = 160-270 AU slow ({n_160} orbits, matched >=100 AU)"),
    ]
    for reg, fmt, col, dx_m, lbl in styles:
        xs = [mf + dx_m for mf in mags_f]
        ys = [100.0 * unif[reg][m]["comp_matched_end_to_end"] for m in mags_s]
        ylo = [100.0 * max(0.0, unif[reg][m]["comp_matched_end_to_end"] - unif[reg][m]["cp68_comp_lo"]) for m in mags_s]
        yhi = [100.0 * max(0.0, unif[reg][m]["cp68_comp_hi"] - unif[reg][m]["comp_matched_end_to_end"]) for m in mags_s]
        ax.errorbar(xs, ys, yerr=[ylo, yhi], fmt=fmt, color=col, lw=2.0, ms=6.0, capsize=3.5, label=lbl)
    v_ff255 = 100.0 * unif["r_100_160"]["25.5"]["comp_matched_end_to_end"]
    ax.text(25.50, 100.0 * unif["r_100_160"]["25.5"]["cp68_comp_hi"] + 2.6, f"{v_ff255:.1f}%", ha="center", va="bottom", fontsize=7.9, color="#A93226", fontweight="bold")
    v_ff262 = 100.0 * unif["r_100_160"]["26.2"]["comp_matched_end_to_end"]
    ax.text(26.20, 100.0 * unif["r_100_160"]["26.2"]["cp68_comp_lo"] - 3.2, f"{v_ff262:.1f}%", ha="center", va="top", fontsize=7.9, color="#A93226", fontweight="bold")
    v_ff268 = 100.0 * unif["r_100_160"]["26.8"]["comp_matched_end_to_end"]
    y_top268 = max(100.0 * unif[r]["26.8"]["cp68_comp_hi"] for r in ("r_45_100", "r_100_160", "r_160_270"))
    ax.annotate(
        f"{v_ff268:.1f}%", xy=(26.8, v_ff268 + 0.5), xytext=(26.76, y_top268 + 9.0),
        ha="center", va="bottom", fontsize=7.9, color="#A93226", fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#A93226", lw=0.85),
    )
    ax.set_xlim(25.28, 27.02); ax.set_ylim(-5.0, 108.0)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Injected Subaru HSC i_AB Magnitude (Empirical 2D Per-Visit PSF)")
    ax.set_ylabel("Matched End-to-End Recovery + Class Efficiency (%)")
    ax.set_title(f"(a) Matched 16-Patch Efficiency ({n_tot_orb} Orbits, Exact i_orb <= {p1['max_injected_i_orb_deg']:.1f} deg)", fontweight="bold")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=6.9, framealpha=0.95)

    # (b) Observed 0/16 Farfarout-Regime (100-160 AU) Fixed-Efficiency Conditional Sensitivities + Exact 1F1 Beta-Mixture Model
    ax = axes[1]
    ff = unif["r_100_160"]
    valid_m = [m for m in mags_s if ff[m]["sigma95_conditional_measured_deg2"] is not None]
    x_v = [float(m) for m in valid_m]
    y_v = [ff[m]["sigma95_conditional_measured_deg2"] for m in valid_m]
    y_m = [ff[m]["sigma95_beta_mixture_homogeneous_model_deg2"] for m in valid_m]
    cp_lo = [max(0.0, y_v[k] - (ff[valid_m[k]]["cp68_sens_lo"] or y_v[k])) for k in range(len(valid_m))]
    cp_hi = [max(0.0, (ff[valid_m[k]]["cp68_sens_hi"] or y_v[k]) - y_v[k]) for k in range(len(valid_m))]

    ax.errorbar([x - 0.030 for x in x_v], y_v, yerr=[cp_lo, cp_hi], fmt="D-", color="#C0392B", lw=2.0, ms=6.5, capsize=3.8, label="Fixed-efficiency conditional 95% (CP 68% bars)")
    # Plot finite 16-patch block bootstrap [p16, p84] cleanly; show upward open arrow where p84 = inf (zero-A_eff draws retained!)
    fin_bx, fin_by, fin_blo, fin_bhi = [], [], [], []
    inf_boot_pts = []
    for k, ms_k in enumerate(valid_m):
        cell_k = ff[ms_k]
        p16_k = cell_k["boot_sens_p16"]
        p84_k = cell_k["boot_sens_p84"]
        if p16_k is not None and p84_k is not None:
            fin_bx.append(x_v[k] + 0.005); fin_by.append(y_v[k])
            fin_blo.append(max(0.0, y_v[k] - p16_k)); fin_bhi.append(max(0.0, p84_k - y_v[k]))
        elif p16_k is not None:
            inf_boot_pts.append((x_v[k] + 0.005, y_v[k], p16_k, cell_k["boot_n_zero_exposure_draws"]))
    if fin_bx:
        ax.errorbar(fin_bx, fin_by, yerr=[fin_blo, fin_bhi], fmt="s", color="#2E4053", ms=5.0, capsize=3.2, alpha=0.88, label="16-patch block bootstrap [p16, p84] (all 2k draws)")
    for bx_i, by_i, p16_i, n_z in inf_boot_pts:
        # Lower bar down to p16, and explicit open upward arrow showing p84 = inf!
        ax.errorbar([bx_i], [by_i], yerr=[[max(0.0, by_i - p16_i)], [0.0]], fmt="s", color="#2E4053", ms=5.0, capsize=3.2, alpha=0.88)
        ax.annotate("", xy=(bx_i, by_i * 5.2), xytext=(bx_i, by_i), arrowprops=dict(arrowstyle="-|>,head_width=0.35,head_length=0.55", color="#2E4053", lw=1.6, ls="--"))
        ax.text(bx_i + 0.015, by_i * 0.25, f"boot p84=inf\n({n_z}/2k zero)", ha="center", va="top", fontsize=6.4, color="#2E4053", fontweight="bold")
    ax.scatter([x + 0.045 for x in x_v], y_m, marker="^", s=46, color="#D68910", edgecolors="k", lw=0.45, zorder=5, label="Beta-mixture model (exact 1F1, hom. prior)")
    for k, (xv, yv) in enumerate(zip(x_v, y_v)):
        if k < 2:
            ax.annotate(f"< {yv:.2f} deg^-2", xy=(xv - 0.030, yv), xytext=(xv, yv * 0.42), ha="center", fontsize=7.9, fontweight="bold", color="#A93226", arrowprops=dict(arrowstyle="->", color="#A93226", lw=0.9))
        else:
            ax.annotate(f"< {yv:.2f} deg^-2\n(1F1 model: ~{y_m[k]:.0f})", xy=(xv - 0.030, yv), xytext=(26.28, yv * 2.10), ha="center", fontsize=7.5, fontweight="bold", color="#A93226", arrowprops=dict(arrowstyle="->", color="#A93226", lw=0.9))
    ax.set_yscale("log")
    ax.set_xlim(25.2, 27.14)
    y_top = max(max(y_v + [z for z in y_m if z is not None]) * 4.5 if y_v else 200.0, 2000.0)
    ax.set_ylim(2.0, y_top)
    ax.set_xlabel("Single-Magnitude Bin i_AB (Circular r = 100-160 AU, i_orb <= 35 deg; horizontal dodges graphical)")
    ax.set_ylabel("Conditional 95% Sensitivity / Model Bound (deg^-2)")
    ax.set_title(f"(b) Farfarout-Regime Conditional Sensitivity ({p1['unique_geometric_union_flat_deg2']:.6f} deg^2 Unique, 0/16)", fontweight="bold")
    ax.grid(alpha=0.25, which="both")
    ax.legend(loc="upper left", fontsize=6.7, framealpha=0.95)

    fig.suptitle("Pillar 1 (v4): Unified-Order 16-Patch Efficiency and Conditional Farfarout-Regime Sensitivities", fontsize=11.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    fig.savefig(out_path, dpi=300, metadata=PNG_META)
    plt.close(fig)


def check_manifest(manifest_path):
    if not os.path.exists(manifest_path):
        print(f"ERROR: Manifest not found at {manifest_path}", file=sys.stderr)
        return 1
    ok = True
    checked = 0
    with open(manifest_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            expected, rel = line.split(None, 1)
            rel = rel.lstrip("*").replace("\\", "/")
            full = os.path.join(BASE_DIR, rel)
            if not os.path.exists(full):
                print(f"MISSING: {rel}", file=sys.stderr)
                ok = False
                continue
            got = sha256_file(full)
            if got != expected:
                print(f"MISMATCH: {rel} expected={expected} got={got}", file=sys.stderr)
                ok = False
            checked += 1
    if ok:
        print(f"MANIFEST CHECK PASS: {checked}/{checked} SHA-256 digests verified.")
        return 0
    return 1


def main():
    ap = argparse.ArgumentParser(description="100% offline deterministic forensic reproduction pipeline (v4).")
    ap.add_argument("--check-manifest", action="store_true", help="Verify all inputs and outputs against manifest.sha256.")
    args = ap.parse_args()

    os.makedirs(OUT_DIR, exist_ok=True)
    xsd_path = os.path.join(IN_DIR, "submit_v2017.xsd")
    eph = olo.OfflineEphemeris(os.path.join(IN_DIR, "ephem_tables.npz"), os.path.join(IN_DIR, "obscodes_subset.json"))
    meta_p2 = json.load(open(os.path.join(IN_DIR, "pillar2_raw_receipts.json"), "r", encoding="utf-8"))
    stamps_p2 = np.load(os.path.join(IN_DIR, "pillar2_stamps.npz"))
    gv0 = json.load(open(os.path.join(IN_DIR, "gate_v0_receipt.json"), "r", encoding="utf-8"))
    supp = json.load(open(os.path.join(IN_DIR, "supplementary_surveys.json"), "r", encoding="utf-8"))
    up_prov = json.load(open(os.path.join(IN_DIR, "upstream_provenance_v4.json"), "r", encoding="utf-8"))

    p2_res, p2_pcache, dyn, tp_clone_names, ades_w84_rows, w84_ledger = run_pillar2(eph, meta_p2, stamps_p2, gv0)
    p1_res, p1_stamps, p1_rev_stamps, ades_t09_rows, t09_ledger = run_pillar1(
        eph, os.path.join(IN_DIR, "pillar1_cosmos_v4.json"), os.path.join(IN_DIR, "pillar1_cosmos_stamps.npz"),
    )

    w84_psv = os.path.join(OUT_DIR, "ades_decam_w84.psv")
    t09_psv = os.path.join(OUT_DIR, "ades_subaru_t09.psv")
    val_w84 = write_ades_psv_v3(
        ades_w84_rows,
        dict(mpcCode="W84", obsName="Cerro Tololo Inter-American Observatory, DECam", observers="Archival NOIRLab DECam Community Pipeline", aperture="4.0"),
        w84_psv, xsd_path,
    )
    val_t09 = write_ades_psv_v3(
        ades_t09_rows,
        dict(mpcCode="T09", obsName="Subaru Telescope, Maunakea (Hyper Suprime-Cam)", observers="Subaru HSC-SSP PDR3 UltraDeep COSMOS", aperture="8.2"),
        t09_psv, xsd_path,
    )

    ledger_out = os.path.join(OUT_DIR, "exposure_ledger.json")
    with open(ledger_out, "w", encoding="utf-8", newline="\n") as f:
        json.dump(dict(w84_decam=w84_ledger, t09_subaru=t09_ledger), f, indent=2, allow_nan=False)

    results = dict(
        bundle_version="wave8_superlative2_p2_v4",
        preserved_predecessors=dict(
            r1_bundle_p2_manifest_sha256="d89f6fba310c0ec7508f3fde3fac4da7b8cd10d86318210630b7844642cea09b",
            r2_bundle_p2_v2_manifest_sha256="5926a961f446c44fec80c4043a1af9c8765232ed977c3bbf1def070d4807ba80",
            r3_bundle_p2_v3_manifest_sha256="a882ad458895d2c75abaa5bc88e7e971984413c47894d7d5f60556df6f4cd29b",
        ),
        catalog_attribution=dict(
            w84_decam=dict(
                wcs_base="NOIRLab DECam Community Pipeline TAN-TPV WCS",
                astrometric_registration="Per-CCD Gaia DR3 translation (35-231 stars/CCD; axis scatter 9.4-52.3 mas)",
                photometric_calibration="Empirical per-frame Pan-STARRS1 (PS1) zero points",
            ),
            t09_subaru=dict(
                wcs_base="Subaru HSC-SSP PDR3 Tract 9813 TAN coadd WCS (internally tied to PS1 PV3)",
                astrometric_registration="Local Gaia DR3 diagnostic comparison (~30-50 mas; warp WCS unmodified)",
                photometric_calibration="HSC-SSP PDR3 PS1-calibrated coadd zero point (ZP = 27.0 AB)",
            ),
        ),
        ades_xsd_validation=dict(
            xsd_sha256=sha256_file(xsd_path),
            submission_status="Schema-valid archival ADES 2017 draft tables only (not yet submitted to MPC; archival submitter verification, accountable human observer/measurer approval, NOIRLab/HSC program credits, and MPC guidance on track-conditioned normal points are required prior to any submission).",
            ades_decam_w84=val_w84,
            ades_subaru_t09=val_t09,
        ),
        pillar2_decam_archival_locks=p2_res,
        pillar1_subaru_cosmos2014=p1_res,
        upstream_provenance=up_prov,
        supplementary_surveys=supp,
        gate_v0_summary=gv0,
    )
    out_json = os.path.join(OUT_DIR, "forensic_results.json")
    with open(out_json, "w", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, indent=2, allow_nan=False)

    plot_fig1_pillar2_stamps(p2_res, p2_pcache, os.path.join(OUT_DIR, "fig1_pillar2_stamps_and_controls.png"))
    plot_fig2_pillar2_orbits(p2_res, p2_pcache, dyn, tp_clone_names, os.path.join(OUT_DIR, "fig2_pillar2_orbits_loocv_dynamics.png"))
    plot_fig3_pillar1_candidates(p1_res, p1_stamps, p1_rev_stamps, os.path.join(OUT_DIR, "fig3_pillar1_subaru_cosmos_discoveries.png"))
    plot_fig4_pillar1_limits(p1_res, os.path.join(OUT_DIR, "fig4_pillar1_completeness_and_limits.png"))

    rdoc.render_all_docs(results, BASE_DIR)

    print(
        f"REPRODUCTION V4 COMPLETE: {out_json} + 2 ADES PSVs (W84={val_w84['n_rows']}r/0err, T09={val_t09['n_rows']}r/0err) "
        f"+ 4 PNGs + REPORT.md + RED_TEAM_AUDIT.md written cleanly."
    )
    if args.check_manifest:
        sys.exit(check_manifest(os.path.join(BASE_DIR, "manifest.sha256")))


if __name__ == "__main__":
    main()
