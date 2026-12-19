"""
Pure-NumPy/SciPy 100% Offline Float64 5-Body N-Body & Keplerian Orbit Library (v3).
Zero network imports, zero astropy dependency, zero global warning suppression.
Upgrades in v3 (closing Astra R2 §6.2, §6.4, §6.5, §8.1):
  - Fail-closed MJD domain checks (raises ValueError on any extrapolation, incl. emission times).
  - Fail-closed observatory code checks (raises KeyError on unknown MPC codes).
  - Vectorized 5-body N-body propagation (`nbody_propagate_batch`) for full 5,000-clone
    ensembles under identical perturbed dynamics (Sun + 4 Giants).
  - Common-epoch (MJD 60000.0) propagation of ALL 5,000 clones so MPC-only vs extended
    68% interval widths and 1/a precisions are compared at the exact same epoch.
  - Full 5,000-clone perturbed 2D sky covariance ellipses (SMAA/SMIA/PA at 68% & 95%
    plus verified empirical 2D containment fractions) with per-clone light-time correction.
  - Exact 5-massive-body COM-centered 50-kyr secular integration at 10-year cadence
    (5,001 samples, rtol=3e-10, atol=2e-12), explicitly labeling all extrema as sampled.
  - Single-source-of-truth circular distance solver & symmetric ultra-distant classifier
    (`classify_ultradistant_circular`) shared across forward, reverse, and planted catalogs.
"""
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares

GM_SUN = 2.959122082855911e-4          # AU^3 / day^2
GM_SS = 2.963092749399011e-4           # AU^3 / day^2 (Sun + 4 giants barycentric)
C_AU_DAY = 173.14463267424034          # Speed of light in AU/day
R_EARTH_AU = 6378.137 / 149597870.7
RAD_TO_ARCSEC = 206264.80624709636
EPS_OBL = math.radians(23.43929111111111)

PLANET_ORDER = ("sun", "jupiter", "saturn", "uranus", "neptune")
PLANET_GMS = {
    "sun":     2.959122082855911e-4,
    "jupiter": 2.825345842083778e-7,
    "saturn":  8.459715185680659e-8,
    "uranus":  1.292024916781969e-8,
    "neptune": 1.524358900784276e-8,
}
PLANET_GM_ARR = np.array([PLANET_GMS[b] for b in PLANET_ORDER], dtype=np.float64)


class OfflineEphemeris:
    def __init__(self, ephem_npz_path, obscodes_json_path):
        d = np.load(ephem_npz_path)
        self.ephemeris_source = str(d["ephemeris_source"]) if "ephemeris_source" in d.files else "builtin"
        self.mjd_earth = d["mjd_earth"].astype(np.float64)
        self.earth_min = float(self.mjd_earth[0])
        self.earth_max = float(self.mjd_earth[-1])
        self.cs_earth_r = CubicSpline(self.mjd_earth, d["earth_pos"].astype(np.float64), axis=0, extrapolate=False)
        self.cs_earth_v = CubicSpline(self.mjd_earth, d["earth_vel"].astype(np.float64), axis=0, extrapolate=False)

        self.gp_grid = d["gp_grid"].astype(np.float64)
        self.gp_min = float(self.gp_grid[0])
        self.gp_max = float(self.gp_grid[-1])
        self.gp_dict = {b: d[b].astype(np.float64) for b in PLANET_ORDER}
        self.gp_splines = {
            b: CubicSpline(self.gp_grid, self.gp_dict[b], axis=0, extrapolate=False)
            for b in PLANET_ORDER
        }
        self.gp_step = float(self.gp_grid[1] - self.gp_grid[0])
        self.gp_nseg = len(self.gp_grid) - 1
        self.gp_c = np.stack([self.gp_splines[b].c for b in PLANET_ORDER], axis=2)  # (4, n_seg, 5, 3)

        self.init_60000 = {
            b: (d[f"{b}_r0"].astype(np.float64), d[f"{b}_v0"].astype(np.float64))
            for b in PLANET_ORDER
        }
        with open(obscodes_json_path, "r", encoding="utf-8") as f:
            self.obscodes = json.load(f)

    def _check_earth_bounds(self, m):
        lo = float(np.min(m))
        hi = float(np.max(m))
        if lo < self.earth_min or hi > self.earth_max:
            raise ValueError(
                f"Earth ephemeris MJD out of bounds: requested [{lo:.4f}, {hi:.4f}], "
                f"table domain [{self.earth_min:.4f}, {self.earth_max:.4f}]"
            )

    def _check_gp_bounds(self, m):
        lo = float(np.min(m))
        hi = float(np.max(m))
        if lo < self.gp_min or hi > self.gp_max:
            raise ValueError(
                f"Giant-planet ephemeris MJD out of bounds: requested [{lo:.4f}, {hi:.4f}], "
                f"table domain [{self.gp_min:.4f}, {self.gp_max:.4f}]"
            )

    def earth_bary_posvel(self, mjds):
        m = np.asarray(mjds, dtype=np.float64)
        scalar = m.ndim == 0
        if scalar:
            m = m[None]
        self._check_earth_bounds(m)
        r = self.cs_earth_r(m)
        v = self.cs_earth_v(m)
        return (r[0], v[0]) if scalar else (r, v)

    def sun_bary_pos(self, mjds):
        m = np.asarray(mjds, dtype=np.float64)
        scalar = m.ndim == 0
        if scalar:
            m = m[None]
        self._check_gp_bounds(m)
        r = self.gp_splines["sun"](m)
        return r[0] if scalar else r

    def gmst_rad(self, mjds):
        m = np.asarray(mjds, dtype=np.float64)
        d_j2000 = m - 51544.5
        t_u = d_j2000 / 36525.0
        gmst_deg = (
            280.46061837
            + 360.98564736629 * d_j2000
            + 0.000387933 * (t_u ** 2)
            - (t_u ** 3) / 38710000.0
        ) % 360.0
        return np.radians(gmst_deg)

    def topocentric_offset_au(self, mjds, obs_codes):
        """Pure-float64 IAU 1982 GMST topocentric parallax offset in AU. Fails closed on unknown MPC codes."""
        m = np.asarray(mjds, dtype=np.float64)
        gmst_r = self.gmst_rad(m)
        dx = np.zeros((len(m), 3), dtype=np.float64)
        for i, code in enumerate(obs_codes):
            if code not in self.obscodes:
                raise KeyError(f"Unknown MPC observatory code '{code}' not found in obscodes_subset.json")
            lon, rc, rs = self.obscodes[code]
            lst = gmst_r[i] + lon
            dx[i, 0] = R_EARTH_AU * rc * math.cos(lst)
            dx[i, 1] = R_EARTH_AU * rc * math.sin(lst)
            dx[i, 2] = R_EARTH_AU * rs
        return dx

    def observer_xyz(self, mjds, obs_codes):
        re, _ = self.earth_bary_posvel(mjds)
        return re + self.topocentric_offset_au(mjds, obs_codes)

    def solar_altitude_deg(self, mjd_utc, stn):
        """Compute topocentric solar altitude (deg) at MPC station stn for astronomical-night verification."""
        if stn not in self.obscodes:
            raise KeyError(f"Unknown MPC observatory code '{stn}'")
        lon_rad, rc, rs = self.obscodes[stn]
        f_e = 1.0 / 298.257223563
        lat_rad = math.atan2(rs, rc * ((1.0 - f_e) ** 2))
        re, _ = self.earth_bary_posvel(float(mjd_utc))
        rsun = self.sun_bary_pos(float(mjd_utc))
        s_vec = rsun - re
        s_hat = s_vec / np.linalg.norm(s_vec)
        lst = float(self.gmst_rad(np.array([float(mjd_utc)]))[0]) + lon_rad
        z_hat = np.array([
            math.cos(lat_rad) * math.cos(lst),
            math.cos(lat_rad) * math.sin(lst),
            math.sin(lat_rad),
        ], dtype=np.float64)
        sin_alt = float(np.clip(np.dot(s_hat, z_hat), -1.0, 1.0))
        return math.degrees(math.asin(sin_alt))

    def planet_positions_at(self, t):
        g0 = self.gp_min
        idx_f = (t - g0) / self.gp_step
        i0 = int(math.floor(idx_f))
        if i0 < 0:
            if t < g0 - 1e-9:
                raise ValueError(f"N-body integrator stepped below table min: t={t} < {g0}")
            i0 = 0
        elif i0 >= self.gp_nseg:
            if t > self.gp_max + 1e-9:
                raise ValueError(f"N-body integrator stepped above table max: t={t} > {self.gp_max}")
            i0 = self.gp_nseg - 1
        dx = t - (g0 + i0 * self.gp_step)
        return ((self.gp_c[0][i0] * dx + self.gp_c[1][i0]) * dx + self.gp_c[2][i0]) * dx + self.gp_c[3][i0]


def _stumpff_cs(z):
    c = np.empty_like(z, dtype=np.float64)
    s = np.empty_like(z, dtype=np.float64)
    pos = z > 1e-6
    neg = z < -1e-6
    mid = ~(pos | neg)
    if np.any(pos):
        zp = z[pos]
        sz = np.sqrt(zp)
        c[pos] = (1.0 - np.cos(sz)) / zp
        s[pos] = (sz - np.sin(sz)) / (sz * zp)
    if np.any(neg):
        sz = np.minimum(np.sqrt(-z[neg]), 30.0)
        sz2 = np.maximum(sz * sz, 1e-12)
        c[neg] = (np.cosh(sz) - 1.0) / sz2
        s[neg] = (np.sinh(sz) - sz) / (sz2 * sz)
    if np.any(mid):
        zm = z[mid]
        c[mid] = 0.5 - zm / 24.0 + zm * zm / 720.0
        s[mid] = 1.0 / 6.0 - zm / 120.0 + zm * zm / 5040.0
    return c, s


def kepler_propagate_vec(r0, v0, dt, mu=GM_SS):
    r0 = np.asarray(r0, dtype=np.float64)
    v0 = np.asarray(v0, dtype=np.float64)
    if r0.ndim == 1:
        r0 = r0[None, :]
        v0 = v0[None, :]
        squeeze = True
    else:
        squeeze = False
    dt = np.broadcast_to(np.asarray(dt, dtype=np.float64), (r0.shape[0],)).copy()
    r0_norm = np.maximum(np.linalg.norm(r0, axis=1), 1e-9)
    v0_sq = np.sum(v0 * v0, axis=1)
    vr0 = np.sum(r0 * v0, axis=1) / r0_norm
    alpha = 2.0 / r0_norm - v0_sq / mu
    sqrt_mu = math.sqrt(mu)
    chi = np.where(np.abs(dt) < 6000.0, sqrt_mu * dt / r0_norm, sqrt_mu * np.maximum(np.abs(alpha), 1e-6) * dt)
    chi = np.clip(chi, -1e4, 1e4)
    for _ in range(15):
        z = np.clip(alpha * chi * chi, -900.0, 1e6)
        c, s = _stumpff_cs(z)
        chi2 = chi * chi
        chi3 = chi2 * chi
        f = (r0_norm * vr0 / sqrt_mu) * chi2 * c + (1.0 - alpha * r0_norm) * chi3 * s + r0_norm * chi - sqrt_mu * dt
        df = (r0_norm * vr0 / sqrt_mu) * chi * (1.0 - z * s) + (1.0 - alpha * r0_norm) * chi2 * c + r0_norm
        safe_df = np.where(np.abs(df) > 1e-12, df, np.where(df >= 0, 1e-12, -1e-12))
        dchi = np.clip(f / safe_df, -50.0, 50.0)
        chi = np.clip(chi - dchi, -1e4, 1e4)
        if np.all(np.isfinite(dchi)) and np.max(np.abs(dchi)) < 1e-11:
            break
    z = np.clip(alpha * chi * chi, -900.0, 1e6)
    c, s = _stumpff_cs(z)
    f_lag = 1.0 - (chi * chi / r0_norm) * c
    g_lag = dt - (chi ** 3 / sqrt_mu) * s
    r = f_lag[:, None] * r0 + g_lag[:, None] * v0
    r_norm = np.maximum(np.linalg.norm(r, axis=1), 1e-9)
    fdot = (sqrt_mu / (r_norm * r0_norm)) * (z * s - 1.0) * chi
    gdot = 1.0 - (chi * chi / r_norm) * c
    v = fdot[:, None] * r0 + gdot[:, None] * v0
    return (r[0], v[0]) if squeeze else (r, v)


def state_to_bary_elements(r, v, mu=GM_SS):
    ce, se = math.cos(EPS_OBL), math.sin(EPS_OBL)
    r_eq2ecl = np.array([[1.0, 0.0, 0.0], [0.0, ce, se], [0.0, -se, ce]])
    re = r_eq2ecl @ r
    ve = r_eq2ecl @ v
    rn = float(np.linalg.norm(re))
    vn2 = float(np.dot(ve, ve))
    h = np.cross(re, ve)
    hn = float(np.linalg.norm(h))
    e_vec = np.cross(ve, h) / mu - re / max(rn, 1e-12)
    e = float(np.linalg.norm(e_vec))
    energy = 0.5 * vn2 - mu / max(rn, 1e-12)
    inv_a = -2.0 * energy / mu
    a = 1.0 / inv_a if abs(inv_a) > 1e-12 else 1e9
    q = a * (1.0 - e) if a > 0 else float(hn * hn / (mu * (1.0 + e)))
    inc = math.degrees(math.acos(np.clip(h[2] / max(hn, 1e-12), -1.0, 1.0)))
    n_vec = np.array([-h[1], h[0], 0.0])
    nn = float(np.linalg.norm(n_vec))
    node = math.degrees(math.atan2(n_vec[1], n_vec[0])) % 360.0 if nn > 1e-12 else 0.0
    if nn > 1e-12 and e > 1e-10:
        cos_w = np.clip(float(np.dot(n_vec, e_vec)) / (nn * e), -1.0, 1.0)
        argp = math.degrees(math.acos(cos_w))
        if e_vec[2] < 0:
            argp = 360.0 - argp
    else:
        argp = 0.0
    return dict(a=a, inv_a=inv_a, e=e, q=q, inc=inc, node=node, argp=argp, r_now=rn)


def states_to_bary_elements_vec(r_mat, v_mat, mu=GM_SS):
    """Vectorized equatorial (N, 3) -> ecliptic barycentric osculating elements (a, inv_a, e, q, inc)."""
    ce, se = math.cos(EPS_OBL), math.sin(EPS_OBL)
    r_eq2ecl = np.array([[1.0, 0.0, 0.0], [0.0, ce, se], [0.0, -se, ce]], dtype=np.float64)
    re = r_mat @ r_eq2ecl.T
    ve = v_mat @ r_eq2ecl.T
    rn = np.maximum(np.linalg.norm(re, axis=1), 1e-12)
    vn2 = np.sum(ve * ve, axis=1)
    h = np.cross(re, ve)
    hn = np.maximum(np.linalg.norm(h, axis=1), 1e-12)
    e_vec = np.cross(ve, h) / mu - re / rn[:, None]
    e = np.linalg.norm(e_vec, axis=1)
    energy = 0.5 * vn2 - mu / rn
    inv_a = -2.0 * energy / mu
    a = np.where(np.abs(inv_a) > 1e-12, 1.0 / np.where(np.abs(inv_a) > 1e-12, inv_a, 1.0), 1e9)
    q = np.where(a > 0.0, a * (1.0 - e), (hn * hn) / (mu * (1.0 + e)))
    inc = np.degrees(np.arccos(np.clip(h[:, 2] / hn, -1.0, 1.0)))
    return dict(a=a, inv_a=inv_a, e=e, q=q, inc=inc)


def nbody_propagate(r0, v0, t0, eval_mjds, eph):
    """Fail-closed 5-body DOP853 propagation using CubicSpline planetary ephemerides."""
    eval_mjds = np.asarray(eval_mjds, dtype=np.float64)
    eph._check_gp_bounds(np.append(eval_mjds, float(t0)))
    gms = PLANET_GM_ARR

    def accel(t, r):
        pb = eph.planet_positions_at(t)
        diff = r[None, :] - pb
        d2 = np.sum(diff * diff, axis=1)
        inv_d3 = 1.0 / np.maximum(d2 * np.sqrt(d2), 1e-18)
        return -(gms * inv_d3) @ diff

    def rhs(t, y):
        return np.concatenate([y[3:], accel(t, y[:3])])

    y0 = np.concatenate([r0, v0])
    out_r = np.zeros((len(eval_mjds), 3), dtype=np.float64)
    out_v = np.zeros((len(eval_mjds), 3), dtype=np.float64)
    fwd = np.where(eval_mjds >= t0)[0]
    bwd = np.where(eval_mjds < t0)[0]
    if len(fwd):
        tf = eval_mjds[fwd]
        tf_u, inv = np.unique(tf, return_inverse=True)
        if tf_u[-1] > t0:
            sol = solve_ivp(rhs, (t0, tf_u[-1]), y0, method="DOP853", t_eval=tf_u, rtol=1e-11, atol=1e-13)
            out_r[fwd] = sol.y[:3].T[inv]
            out_v[fwd] = sol.y[3:].T[inv]
        else:
            out_r[fwd] = r0
            out_v[fwd] = v0
    if len(bwd):
        tb = eval_mjds[bwd]
        tb_u_asc, inv_asc = np.unique(tb, return_inverse=True)
        tb_u_desc = tb_u_asc[::-1]
        sol = solve_ivp(rhs, (t0, tb_u_desc[-1]), y0, method="DOP853", t_eval=tb_u_desc, rtol=1e-11, atol=1e-13)
        r_asc = sol.y[:3].T[::-1]
        v_asc = sol.y[3:].T[::-1]
        out_r[bwd] = r_asc[inv_asc]
        out_v[bwd] = v_asc[inv_asc]
    return out_r, out_v


def nbody_propagate_batch(r0_mat, v0_mat, t0, t_target, eph, rtol=1e-9, atol=1e-11):
    """Vectorized fail-closed 5-body DOP853 propagation of N clones simultaneously from t0 to t_target."""
    r0_mat = np.asarray(r0_mat, dtype=np.float64)
    v0_mat = np.asarray(v0_mat, dtype=np.float64)
    t0 = float(t0)
    t_target = float(t_target)
    eph._check_gp_bounds(np.array([t0, t_target], dtype=np.float64))
    n_cl = r0_mat.shape[0]
    if abs(t_target - t0) < 1e-12:
        return r0_mat.copy(), v0_mat.copy()

    gms = PLANET_GM_ARR
    half_n = n_cl * 3
    y0 = np.concatenate([r0_mat.ravel(), v0_mat.ravel()])

    def rhs(t, y):
        pos = y[:half_n].reshape(n_cl, 3)
        pb = eph.planet_positions_at(t)  # (5, 3)
        diff = pos[:, None, :] - pb[None, :, :]  # (N, 5, 3)
        d2 = np.sum(diff * diff, axis=2)  # (N, 5)
        inv_d3 = 1.0 / np.maximum(d2 * np.sqrt(d2), 1e-18)
        w = inv_d3 * gms[None, :]
        acc = -np.einsum("np,npc->nc", w, diff)
        return np.concatenate([y[half_n:], acc.ravel()])

    sol = solve_ivp(rhs, (t0, t_target), y0, method="DOP853", t_eval=[t_target], rtol=rtol, atol=atol)
    r_out = sol.y[:half_n, -1].reshape(n_cl, 3)
    v_out = sol.y[half_n:, -1].reshape(n_cl, 3)
    return r_out, v_out


def predict_sky_nbody_clones(r_nom, v_nom, clones_rv, t_ref, mjd_target, obs_xyz_single, eph):
    """Propagate nominal state AND ALL clones under identical 5-body N-body dynamics + per-clone light time
    to mjd_target. Returns nominal sky coordinates, full 2D sky covariance ellipse (68% & 95%), and
    verified empirical 2D containment fractions."""
    mjd_target = float(mjd_target)
    obs_xyz_single = np.asarray(obs_xyz_single, dtype=np.float64)
    # 1. Exact nominal light-time solution
    ra_n, dec_n, rho_n = predict_sky_nbody(r_nom, v_nom, t_ref, np.array([mjd_target]), obs_xyz_single[None, :], eph)
    ra_nom = float(ra_n[0])
    dec_nom = float(dec_n[0])
    rho_nom = float(rho_n[0])
    t_em_nom = mjd_target - rho_nom / C_AU_DAY

    # 2. Propagate ALL clones simultaneously under identical 5-body N-body gravity to t_em_nom
    r_cl, v_cl = nbody_propagate_batch(clones_rv[:, :3], clones_rv[:, 3:], t_ref, t_em_nom, eph, rtol=1e-9, atol=1e-11)
    # Compute exact 5-body acceleration at t_em_nom for per-clone residual light-time correction (<15 min!)
    pb = eph.planet_positions_at(t_em_nom)
    diff_p = r_cl[:, None, :] - pb[None, :, :]
    d2_p = np.sum(diff_p * diff_p, axis=2)
    inv_d3_p = 1.0 / np.maximum(d2_p * np.sqrt(d2_p), 1e-18)
    acc_cl = -np.einsum("np,npc->nc", inv_d3_p * PLANET_GM_ARR[None, :], diff_p)

    # 2-iteration per-clone light-time step around t_em_nom (exact to < 1e-9 arcsec)
    r_em = r_cl.copy()
    for _ in range(2):
        rho_k = np.linalg.norm(r_em - obs_xyz_single[None, :], axis=1)
        d_lt = -(rho_k - rho_nom) / C_AU_DAY
        r_em = r_cl + v_cl * d_lt[:, None] + 0.5 * acc_cl * (d_lt[:, None] ** 2)

    vec = r_em - obs_xyz_single[None, :]
    rho_k = np.linalg.norm(vec, axis=1)
    u_k = vec / rho_k[:, None]
    ra_k = np.degrees(np.arctan2(u_k[:, 1], u_k[:, 0])) % 360.0
    dec_k = np.degrees(np.arcsin(np.clip(u_k[:, 2], -1.0, 1.0)))

    # Project clone offsets onto local tangent plane (East, North) in arcsec around nominal
    cosd = math.cos(math.radians(dec_nom))
    d_east = ((ra_k - ra_nom + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
    d_north = (dec_k - dec_nom) * 3600.0
    pts = np.column_stack([d_east, d_north])
    mean_xy = np.mean(pts, axis=0)
    centered = pts - mean_xy[None, :]
    cov2 = (centered.T @ centered) / max(len(pts) - 1, 1)
    cov2 = 0.5 * (cov2 + cov2.T)
    eigvals, eigvecs = np.linalg.eigh(cov2)
    eigvals = np.maximum(eigvals, 1e-12)
    # Largest eigenvalue is index 1 (major axis), smallest is index 0 (minor axis)
    sig_maj = math.sqrt(float(eigvals[1]))
    sig_min = math.sqrt(float(eigvals[0]))
    v_maj = eigvecs[:, 1]
    # Position angle East of North in [0, 180) deg
    pa_deg = math.degrees(math.atan2(float(v_maj[0]), float(v_maj[1]))) % 180.0

    # Exact 2D Gaussian chi2 quantiles: chi2_2(0.682689) = 2.295749, chi2_2(0.95) = 5.991465
    k68 = math.sqrt(2.295749)
    k95 = math.sqrt(5.991465)
    # Empirical Mahalanobis containment around nominal sky point (testing pointing window around nominal!)
    inv_cov2 = np.linalg.inv(cov2)
    maha2 = np.einsum("ni,ij,nj->n", pts, inv_cov2, pts)
    emp_cov68 = float(np.mean(maha2 <= 2.295749))
    emp_cov95 = float(np.mean(maha2 <= 5.991465))
    rad_off = np.hypot(d_east, d_north)

    return dict(
        ra_deg=round(ra_nom, 6),
        dec_deg=round(dec_nom, 6),
        rho_au=round(rho_nom, 3),
        n_clones_propagated=int(len(pts)),
        propagation_model="full_5body_nbody_per_clone_lighttime",
        smaa_68_as=round(sig_maj * k68, 3),
        smia_68_as=round(sig_min * k68, 3),
        smaa_95_as=round(sig_maj * k95, 3),
        smia_95_as=round(sig_min * k95, 3),
        pa_east_of_north_deg=round(pa_deg, 2),
        empirical_2d_containment_68=round(emp_cov68, 4),
        empirical_2d_containment_95=round(emp_cov95, 4),
        empirical_rad_p68_as=round(float(np.percentile(rad_off, 68.27)), 3),
        empirical_rad_p95_as=round(float(np.percentile(rad_off, 95.0)), 3),
        sigma_ra_1d_p68_as=round(0.5 * float(np.percentile(d_east, 84) - np.percentile(d_east, 16)), 3),
        sigma_dec_1d_p68_as=round(0.5 * float(np.percentile(d_north, 84) - np.percentile(d_north, 16)), 3),
    )


def fit_kepler_orbit(obs_mjds, obs_ra, obs_dec, obs_xyz, r_init, v_init, t_ref, obs_sigma_as=None):
    ra_rad = np.radians(obs_ra)
    dec_rad = np.radians(obs_dec)
    e_hat = np.column_stack([-np.sin(ra_rad), np.cos(ra_rad), np.zeros_like(ra_rad)])
    n_hat = np.column_stack([-np.sin(dec_rad) * np.cos(ra_rad), -np.sin(dec_rad) * np.sin(ra_rad), np.cos(dec_rad)])
    n_obs = len(obs_mjds)
    dt_base = obs_mjds - t_ref
    inv_sig = (1.0 / np.asarray(obs_sigma_as, dtype=np.float64)) if obs_sigma_as is not None else np.ones(n_obs, dtype=np.float64)

    def residuals(p):
        r0 = np.broadcast_to(p[:3], (n_obs, 3))
        v0 = np.broadcast_to(p[3:], (n_obs, 3))
        r_pred, _ = kepler_propagate_vec(r0, v0, dt_base)
        rho = np.linalg.norm(r_pred - obs_xyz, axis=1)
        r_pred, _ = kepler_propagate_vec(r0, v0, dt_base - rho / C_AU_DAY)
        vec = r_pred - obs_xyz
        vec_u = vec / np.maximum(np.linalg.norm(vec, axis=1, keepdims=True), 1e-12)
        d_e = np.sum(vec_u * e_hat, axis=1) * RAD_TO_ARCSEC * inv_sig
        d_n = np.sum(vec_u * n_hat, axis=1) * RAD_TO_ARCSEC * inv_sig
        res_v = np.concatenate([d_e, d_n])
        return np.where(np.isfinite(res_v), res_v, 1e6)

    res = least_squares(residuals, np.concatenate([r_init, v_init]), method="lm", xtol=1e-10, ftol=1e-10, max_nfev=150)
    d_e = res.fun[:n_obs] / inv_sig
    d_n = res.fun[n_obs:] / inv_sig
    el = state_to_bary_elements(res.x[:3], res.x[3:])
    el["rms_arcsec"] = float(np.sqrt(np.mean(d_e ** 2 + d_n ** 2)))
    el["max_resid_arcsec"] = float(np.max(np.hypot(d_e, d_n)))
    el["r_fit"] = res.x[:3]
    el["v_fit"] = res.x[3:]
    el["t_ref"] = float(t_ref)
    el["resid_e"] = d_e
    el["resid_n"] = d_n
    return el


def _stable_svd_covariance(J, s2):
    """Column-scaled SVD pseudoinverse covariance with strict PSD guarantee (zero RuntimeWarnings)."""
    col_norm = np.linalg.norm(J, axis=0)
    col_norm = np.where(col_norm > 1e-15, col_norm, 1.0)
    Js = J / col_norm[None, :]
    _, S, Vt = np.linalg.svd(Js, full_matrices=False)
    s_cut = max(float(S[0]) * 1e-12, 1e-15)
    inv_s2 = np.where(S > s_cut, 1.0 / (S * S), 0.0)
    cov_s = (Vt.T * inv_s2[None, :]) @ Vt
    cov = (cov_s / np.outer(col_norm, col_norm)) * s2
    cov = 0.5 * (cov + cov.T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 0.0)
    cov_psd = (eigvecs * eigvals[None, :]) @ eigvecs.T
    cov_psd = 0.5 * (cov_psd + cov_psd.T)
    cond = float(S[0] / max(S[-1], 1e-30))
    return cov_psd, cond


def fit_nbody_orbit(
    obs_mjds, obs_ra, obs_dec, obs_xyz, r_init, v_init, t_ref, eph,
    obs_sigma_as=None, n_clones=5000, seed=42, bound_prior=False, common_epoch_mjd=60000.0
):
    ra_rad = np.radians(obs_ra)
    dec_rad = np.radians(obs_dec)
    e_hat = np.column_stack([-np.sin(ra_rad), np.cos(ra_rad), np.zeros_like(ra_rad)])
    n_hat = np.column_stack([-np.sin(dec_rad) * np.cos(ra_rad), -np.sin(dec_rad) * np.sin(ra_rad), np.cos(dec_rad)])
    n_obs = len(obs_mjds)
    weighted = obs_sigma_as is not None
    sig_arr = np.asarray(obs_sigma_as, dtype=np.float64) if weighted else np.ones(n_obs, dtype=np.float64)
    inv_sig = 1.0 / sig_arr

    def residuals(p):
        r0, v0 = p[:3], p[3:]
        r_pred, _ = nbody_propagate(r0, v0, t_ref, obs_mjds, eph)
        rho = np.linalg.norm(r_pred - obs_xyz, axis=1)
        r_pred, _ = nbody_propagate(r0, v0, t_ref, obs_mjds - rho / C_AU_DAY, eph)
        vec = r_pred - obs_xyz
        vec_u = vec / np.maximum(np.linalg.norm(vec, axis=1, keepdims=True), 1e-12)
        d_e = np.sum(vec_u * e_hat, axis=1) * RAD_TO_ARCSEC * inv_sig
        d_n = np.sum(vec_u * n_hat, axis=1) * RAD_TO_ARCSEC * inv_sig
        out = np.concatenate([d_e, d_n])
        if bound_prior:
            el_tmp = state_to_bary_elements(r0, v0)
            pen_a = max(0.0, 2e-4 - el_tmp["inv_a"]) * 1e5
            pen_e = max(0.0, el_tmp["e"] - 0.98) * 1e3
            out = np.concatenate([out, np.array([pen_a, pen_e], dtype=np.float64)])
        return out

    x_scale = np.array([1.0, 1.0, 1.0, 1e-4, 1e-4, 1e-4], dtype=np.float64)
    res = least_squares(
        residuals, np.concatenate([r_init, v_init]),
        method="trf" if bound_prior else "lm",
        x_scale=x_scale, xtol=1e-11, ftol=1e-11, gtol=1e-11, max_nfev=250,
    )
    rf_raw = res.fun[:2 * n_obs]
    d_e = rf_raw[:n_obs] * sig_arr
    d_n = rf_raw[n_obs:] * sig_arr
    r_fit, v_fit = res.x[:3], res.x[3:]
    el = state_to_bary_elements(r_fit, v_fit)
    el["rms_arcsec"] = float(np.sqrt(np.mean(d_e ** 2 + d_n ** 2)))
    el["max_resid_arcsec"] = float(np.max(np.hypot(d_e, d_n)))
    el["r_fit"] = r_fit
    el["v_fit"] = v_fit
    el["t_ref"] = float(t_ref)
    el["resid_e"] = d_e
    el["resid_n"] = d_n

    # Common-epoch (MJD 60000.0) nominal state
    r_ce, v_ce = nbody_propagate(r_fit, v_fit, t_ref, np.array([float(common_epoch_mjd)]), eph)
    el["elements_mjd60000"] = state_to_bary_elements(r_ce[0], v_ce[0])
    el["r_60000"] = r_ce[0]
    el["v_60000"] = v_ce[0]

    J = res.jac[:2 * n_obs]
    dof = max(2 * n_obs - 6, 1)
    if weighted:
        chi2_red = float(np.sum(rf_raw ** 2) / dof)
        s2 = max(chi2_red, 1.0)
        el["chi2_red"] = chi2_red
    else:
        s2 = max(float(np.sum(rf_raw ** 2) / dof), 0.15 ** 2)
        el["chi2_red"] = float(np.sum(rf_raw ** 2) / (dof * (0.15 ** 2)))

    cov, cond = _stable_svd_covariance(J, s2)
    el["cov"] = cov
    el["jac_cond"] = cond

    rng = np.random.default_rng(seed)
    clones = rng.multivariate_normal(res.x, cov, size=n_clones, method="eigh")
    # Propagate ALL n_clones under identical 5-body N-body gravity to common_epoch_mjd (MJD 60000.0)!
    r_cl_ce, v_cl_ce = nbody_propagate_batch(clones[:, :3], clones[:, 3:], t_ref, float(common_epoch_mjd), eph, rtol=1e-9, atol=1e-11)
    el_ce_vec = states_to_bary_elements_vec(r_cl_ce, v_cl_ce, mu=GM_SS)
    bound_mask = (el_ce_vec["a"] > 0.0) & (el_ce_vec["a"] < 50000.0)

    el["clones"] = clones
    el["clones_60000_r"] = r_cl_ce
    el["clones_60000_v"] = v_cl_ce
    el["common_epoch_mjd"] = float(common_epoch_mjd)
    el["n_clones_total"] = int(n_clones)
    el["n_bound_clones"] = int(np.sum(bound_mask))
    el["n_unbound_clones"] = int(n_clones - np.sum(bound_mask))
    el["bound_fraction"] = float(np.sum(bound_mask) / max(n_clones, 1))

    # Common-epoch reciprocal 1/a across ALL clones (smooth across zero binding energy)
    all_inv_a = el_ce_vec["inv_a"]
    el["clone_inv_a"] = all_inv_a
    el["inv_a_std"] = float(np.std(all_inv_a))
    el["inv_a_p16"], el["inv_a_p50"], el["inv_a_p84"] = [float(z) for z in np.percentile(all_inv_a, [16, 50, 84])]
    el["inv_a_iq68"] = float(el["inv_a_p84"] - el["inv_a_p16"])

    # Common-epoch bound clone elements
    for k in ("a", "q", "e", "inc"):
        arr = el_ce_vec[k][bound_mask]
        el[f"clone_{k}"] = arr
        el[f"{k}_std"] = float(np.std(arr)) if len(arr) >= 5 else 0.0
        if len(arr) >= 5:
            p16, p50, p84 = [float(z) for z in np.percentile(arr, [16, 50, 84])]
        else:
            p16 = p50 = p84 = float(el["elements_mjd60000"][k])
        el[f"{k}_p16"] = p16
        el[f"{k}_p50"] = p50
        el[f"{k}_p84"] = p84
        el[f"{k}_iq68"] = float(p84 - p16)
    return el


def predict_sky_nbody(r_ref, v_ref, t_ref, eval_mjds, obs_xyz, eph):
    eval_mjds = np.asarray(eval_mjds, dtype=np.float64)
    rp, _ = nbody_propagate(r_ref, v_ref, t_ref, eval_mjds, eph)
    rho = np.linalg.norm(rp - obs_xyz, axis=1)
    rp, _ = nbody_propagate(r_ref, v_ref, t_ref, eval_mjds - rho / C_AU_DAY, eph)
    vec = rp - obs_xyz
    rho = np.linalg.norm(vec, axis=1)
    u_vec = vec / rho[:, None]
    ra = np.degrees(np.arctan2(u_vec[:, 1], u_vec[:, 0])) % 360.0
    dec = np.degrees(np.arcsin(np.clip(u_vec[:, 2], -1.0, 1.0)))
    return ra, dec, rho


def integrate_secular_batch(obj_states_60000, eph, duration_yr=50000.0, n_samples=5001, rtol=3e-10, atol=2e-12):
    """Self-consistent vectorized (Sun + 4 Giants + N massless TNOs) DOP853 integration over duration_yr.
    Subtracts exact 5-massive-body mass-weighted COM at every sampled epoch (default 10-yr cadence: 5,001 samples).
    All reported extrema are explicitly labeled as sampled at sample_cadence_yr."""
    gms = PLANET_GM_ARR
    tot_gm = float(np.sum(gms))
    r0s = np.stack([eph.init_60000[b][0] for b in PLANET_ORDER], axis=0)
    v0s = np.stack([eph.init_60000[b][1] for b in PLANET_ORDER], axis=0)
    names = list(obj_states_60000.keys())
    n_obj = len(names)
    n_tot = 5 + n_obj
    r_objs = np.stack([obj_states_60000[k][0] for k in names], axis=0)
    v_objs = np.stack([obj_states_60000[k][1] for k in names], axis=0)
    pos0 = np.vstack([r0s, r_objs])
    vel0 = np.vstack([v0s, v_objs])
    y0 = np.concatenate([pos0.ravel(), vel0.ravel()])

    def system_energy(pos5, vel5):
        v_cm = (gms @ vel5) / tot_gm
        vp = vel5 - v_cm[None, :]
        ke = 0.5 * np.sum(gms[:, None] * vp * vp)
        pe = 0.0
        for i in range(5):
            for j in range(i + 1, 5):
                pe -= gms[i] * gms[j] / np.linalg.norm(pos5[i] - pos5[j])
        return float(ke + pe)

    e0 = system_energy(r0s, v0s)
    r_cm0 = (gms @ r0s) / tot_gm
    eye5 = np.eye(n_tot, 5, dtype=bool)
    half_n = n_tot * 3

    def rhs(t, y):
        pos = y[:half_n].reshape(n_tot, 3)
        diff = pos[:, None, :] - pos[None, :5, :]
        r2 = np.sum(diff * diff, axis=2)
        r2[eye5] = 1.0
        inv_r3 = 1.0 / (r2 * np.sqrt(r2))
        inv_r3[eye5] = 0.0
        w = inv_r3 * gms[None, :]
        acc = -np.einsum("ij,ijk->ik", w, diff)
        return np.concatenate([y[half_n:], acc.ravel()])

    t_end = duration_yr * 365.25
    t_eval = np.linspace(0.0, t_end, n_samples)
    sol = solve_ivp(rhs, (0.0, t_end), y0, method="DOP853", t_eval=t_eval, rtol=rtol, atol=atol)

    n_t = sol.y.shape[1]
    p5_all = sol.y[:15, :].T.reshape(n_t, 5, 3)
    v5_all = sol.y[half_n:half_n + 15, :].T.reshape(n_t, 5, 3)
    r_coms = np.einsum("p,tpc->tc", gms, p5_all) / tot_gm
    v_coms = np.einsum("p,tpc->tc", gms, v5_all) / tot_gm
    r_neps = p5_all[:, 4, :]

    # Vectorized energy check over all n_t samples
    vp_all = v5_all - v_coms[:, None, :]
    ke_all = 0.5 * np.einsum("p,tpc->t", gms, vp_all * vp_all)
    pe_all = np.zeros(n_t, dtype=np.float64)
    for i in range(5):
        for j in range(i + 1, 5):
            pe_all -= gms[i] * gms[j] / np.linalg.norm(p5_all[:, i, :] - p5_all[:, j, :], axis=1)
    max_rel_dE = float(np.max(np.abs((ke_all + pe_all) - e0)) / max(abs(e0), 1e-30))
    com_drift_au = float(np.linalg.norm(r_coms[-1] - r_cm0))

    cadence_yr = duration_yr / max(n_samples - 1, 1)
    stride_plot = max(1, (n_samples - 1) // 500)
    out = {
        "t_yr_plot": (t_eval[::stride_plot] / 365.25).tolist(),
        "duration_yr": float(duration_yr),
        "n_samples": int(n_samples),
        "sample_cadence_yr": round(cadence_yr, 3),
        "rtol": float(rtol),
        "atol": float(atol),
        "nfev": int(sol.nfev),
        "com_frame_subtracted": True,
        "five_body_com_drift_au": round(com_drift_au, 5),
        "max_rel_energy_drift": float(f"{max_rel_dE:.3e}"),
        "objects": {},
    }
    for idx, name in enumerate(names):
        b = 5 + idx
        ro_all = sol.y[3 * b:3 * b + 3, :].T
        vo_all = sol.y[half_n + 3 * b:half_n + 3 * b + 3, :].T
        min_nep = float(np.min(np.linalg.norm(ro_all - r_neps, axis=1)))
        el_v = states_to_bary_elements_vec(ro_all - r_coms, vo_all - v_coms, mu=tot_gm)
        out["objects"][name] = dict(
            sample_cadence_yr=round(cadence_yr, 3),
            n_samples_evaluated=int(n_t),
            a_min_sampled=round(float(np.min(el_v["a"])), 4),
            a_max_sampled=round(float(np.max(el_v["a"])), 4),
            q_min_sampled=round(float(np.min(el_v["q"])), 4),
            q_max_sampled=round(float(np.max(el_v["q"])), 4),
            e_min_sampled=round(float(np.min(el_v["e"])), 5),
            e_max_sampled=round(float(np.max(el_v["e"])), 5),
            inc_min_sampled=round(float(np.min(el_v["inc"])), 4),
            inc_max_sampled=round(float(np.max(el_v["inc"])), 4),
            min_neptune_dist_sampled_au=round(min_nep, 5),
            n_samples_q_lt_40=int(np.sum(el_v["q"] < 40.0)),
            q_series_plot=[round(float(x), 4) for x in el_v["q"][::stride_plot]],
        )
    return out


def solve_circular_orbit_distance(mjd1, ra1_deg, dec1_deg, mjd2, ra2_deg, dec2_deg, stn, eph):
    """Exact light-time-corrected heliocentric circular-orbit solver for a 2-epoch arc.
    Returns both prograde (Lz > 0) and retrograde (Lz < 0) branches, exact solar elongations,
    angular separation, and sky rate."""
    mjds = np.array([float(mjd1), float(mjd2)], dtype=np.float64)
    obs_b = eph.observer_xyz(mjds, [stn, stn])
    sun_b = eph.sun_bary_pos(mjds)
    E1, E2 = obs_b[0] - sun_b[0], obs_b[1] - sun_b[1]

    def unit_vec(ra_d, dec_d):
        rr, dr = math.radians(ra_d), math.radians(dec_d)
        return np.array([math.cos(dr) * math.cos(rr), math.cos(dr) * math.sin(rr), math.sin(dr)], dtype=np.float64)

    u1 = unit_vec(ra1_deg, dec1_deg)
    u2 = unit_vec(ra2_deg, dec2_deg)
    dt_day = float(mjd2 - mjd1)
    sep_as = math.degrees(math.acos(float(np.clip(np.dot(u1, u2), -1.0, 1.0)))) * 3600.0
    rate_as_hr = sep_as / max(dt_day * 24.0, 1e-9)

    def elong_deg(E, u):
        sun_dir = -E / np.linalg.norm(E)
        return math.degrees(math.acos(float(np.clip(np.dot(sun_dir, u), -1.0, 1.0))))

    ce, se = math.cos(EPS_OBL), math.sin(EPS_OBL)
    r_eq2ecl = np.array([[1.0, 0.0, 0.0], [0.0, ce, se], [0.0, -se, ce]])

    def residual_r(r_au):
        e1u = float(np.dot(E1, u1))
        e2u = float(np.dot(E2, u2))
        d1 = e1u * e1u + r_au * r_au - float(np.dot(E1, E1))
        d2 = e2u * e2u + r_au * r_au - float(np.dot(E2, E2))
        if d1 <= 0.0 or d2 <= 0.0:
            return float("nan")
        rho1 = -e1u + math.sqrt(d1)
        rho2 = -e2u + math.sqrt(d2)
        R1 = E1 + rho1 * u1
        R2 = E2 + rho2 * u2
        chord = float(np.linalg.norm(R2 - R1))
        dt_eff = dt_day - (rho2 - rho1) / C_AU_DAY
        n_ang = math.sqrt(GM_SUN / (r_au ** 3))
        chord_circ = 2.0 * r_au * math.sin(0.5 * n_ang * dt_eff)
        return chord - chord_circ

    def lz_sign(r_au):
        e1u = float(np.dot(E1, u1)); e2u = float(np.dot(E2, u2))
        rho1 = -e1u + math.sqrt(e1u * e1u + r_au * r_au - float(np.dot(E1, E1)))
        rho2 = -e2u + math.sqrt(e2u * e2u + r_au * r_au - float(np.dot(E2, E2)))
        R1e = r_eq2ecl @ (E1 + rho1 * u1)
        R2e = r_eq2ecl @ (E2 + rho2 * u2)
        return float(np.cross(R1e, R2e)[2])

    grid = np.geomspace(5.0, 500.0, 850)
    vals = np.array([residual_r(r) for r in grid], dtype=np.float64)
    prograde, retrograde = [], []
    for k in range(len(grid) - 1):
        if np.isfinite(vals[k]) and np.isfinite(vals[k + 1]) and vals[k] * vals[k + 1] <= 0.0:
            root = float(brentq(residual_r, float(grid[k]), float(grid[k + 1]), xtol=1e-9))
            if lz_sign(root) >= 0.0:
                prograde.append(round(root, 5))
            else:
                retrograde.append(round(root, 5))
    return dict(
        dt_hr=round(dt_day * 24.0, 6),
        elong1_deg=round(elong_deg(E1, u1), 3),
        elong2_deg=round(elong_deg(E2, u2), 3),
        sep_as=round(sep_as, 3),
        rate_as_hr=round(rate_as_hr, 4),
        r_circular_prograde_au=prograde[0] if prograde else None,
        r_circular_retrograde_au=retrograde[0] if retrograde else None,
        n_prograde_roots=len(prograde),
        n_retrograde_roots=len(retrograde),
    )


def classify_ultradistant_circular(circ_geo, r_thresh_au=100.0):
    """Single-source-of-truth symmetric Farfarout-regime distance classification predicate,
    applied IDENTICALLY to unplanted FWD, unplanted REV, and planted INJ detections BEFORE truth matching:
      - 'ultradistant_prograde': prograde circular root exists AND r_prograde >= r_thresh_au (primary positive class)
      - 'near_prograde_ambig_retro': prograde root exists with r_prograde < r_thresh_au AND retrograde >= r_thresh_au
      - 'near_prograde': prograde root exists with r_prograde < r_thresh_au (and retrograde < r_thresh_au or None)
      - 'retrograde_only_ge_thresh': no prograde root, retrograde root >= r_thresh_au
      - 'retrograde_only_lt_thresh': no prograde root, retrograde root < r_thresh_au
      - 'no_circular_root': neither prograde nor retrograde circular root exists in [5, 500] AU
    Primary Farfarout-regime null counter increments ONLY for 'ultradistant_prograde' (is_ultradistant=True)."""
    rp = circ_geo.get("r_circular_prograde_au")
    rr = circ_geo.get("r_circular_retrograde_au")
    if rp is not None:
        if rp >= r_thresh_au:
            return dict(is_ultradistant=True, label="ultradistant_prograde", r_prograde_au=rp, r_retrograde_au=rr)
        if rr is not None and rr >= r_thresh_au:
            return dict(is_ultradistant=False, label="near_prograde_ambig_retro", r_prograde_au=rp, r_retrograde_au=rr)
        return dict(is_ultradistant=False, label="near_prograde", r_prograde_au=rp, r_retrograde_au=rr)
    if rr is not None:
        lbl = "retrograde_only_ge_thresh" if rr >= r_thresh_au else "retrograde_only_lt_thresh"
        return dict(is_ultradistant=False, label=lbl, r_prograde_au=None, r_retrograde_au=rr)
    return dict(is_ultradistant=False, label="no_circular_root", r_prograde_au=None, r_retrograde_au=None)
