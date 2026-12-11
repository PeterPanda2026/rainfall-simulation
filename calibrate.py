"""
calibrate.py -- calibrate the UK convective + frontal rainfall model to real
rain-gauge data, quantify uncertainty and validate on extremes.

    python fetch_ea_rainfall.py     # once: downloads the gauge data into data/
    python calibrate.py             # fits, bootstraps, validates -> calibration/

Data
    Cosford (Shropshire, EA gauge 435510), 15-min totals 2005-2024, 0.2 mm
    tipping bucket, Environment Agency Hydrology API (OGL v3).  Neighbour
    gauges Willey, Barnhurst and The Bratch (11-14 km, daily 09-09 totals) are
    used for quality control only.

Method
    * Quality control (qc_gauge): drop missing values; drop EA "Suspect" blocks
      of 3 days or more whose total disagrees with the neighbour median by more
      than a factor 1.43; drop dry runs of 7 days or more while the neighbours
      recorded 15 mm or more (blocked gauge).
    * Seasons as in the FEH/ReFH seasonal analysis (Defra/EA 2005, App. G):
      summer = May-Oct, winter = Nov-Apr.
    * Statistics per season at h = 0.25, 1, 3, 6, 12, 24 h: variance, lag-1
      autocovariance and proportion dry, plus the mean (19 statistics).
    * Method of moments (J. Hydrol. 175, 1996): minimise
      sum_i (T_i(theta) / S_i - 1)^2 over the model parameters, with T the
      closed-form model statistics and S the observed ones.  A global search
      (differential evolution) is followed by local polishing.
    * Models: "two-type" = convective + frontal superposed NSRP (Proc. R. Soc. A
      447, 1994; 10 parameters + a Weibull shape), with the convective type constrained to have
      shorter cells (eta), more intense cells (mu_x) and more compact storms
      (beta) than the frontal type; "one-type" = a single NSRP (5 parameters)
      as a structural benchmark.

Uncertainty
    1. Sampling uncertainty of the observed statistics: block bootstrap over
       season-years (keeps within-season dependence).
    2. Parameter uncertainty: the model is refitted to every bootstrap sample.
    3. Natural (aleatory) variability: Monte Carlo ensembles of 20-season
       simulations, one bootstrap parameter set per member, so the bands
       include parameter uncertainty as well.
    4. Structural uncertainty: one-type vs two-type model.
    Validation uses seasonal maxima of 1-h, 6-h and 24-h rainfall, which are
    NOT used in fitting.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize

from rainfall_sim import NeymanScottRectangularPulse as NSRP
from uk_storms import SuperposedNSRP

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "calibration"
SCALES = np.array([0.25, 1.0, 3.0, 6.0, 12.0, 24.0])
SKEW_SCALES = (1.0, 24.0)       # skewness fitted at these durations (identifies the tail)
DT = 0.25                    # gauge resolution (h)
DRY_MM = 0.1                 # an interval is dry if it has no tip (< 0.2 mm)
SEASON_MONTHS = {"summer": [5, 6, 7, 8, 9, 10], "winter": [11, 12, 1, 2, 3, 4]}


# ============================================================================
# 1. data and quality control
# ============================================================================
def _read(path):
    return pd.read_csv(path, comment="#", parse_dates=["dateTime"]).set_index("dateTime")


def qc_gauge(gauge="cosford_435510_15min.csv.gz",
             neighbours=("willey", "barnhurst", "bratch"), verbose=True):
    """Return the 15-min series (mm, NaN = rejected) and a QC log."""
    d = _read(DATA / gauge)
    v = d["value"].astype(float).copy()
    v[d["quality"].eq("Missing")] = np.nan
    nb = pd.DataFrame({n: _read(DATA / f"neighbour_{n}_daily.csv.gz")["value"] for n in neighbours})
    nb.index = nb.index.normalize()
    med = nb.median(axis=1)
    log = []

    def day_tot(s):  # 09:00-09:00 totals labelled by start day, like EA daily data
        return s.shift(-36).resample("D").sum(min_count=1)

    # (a) long EA "Suspect" blocks checked against neighbours
    sus = d["quality"].eq("Suspect")
    grp = (sus != sus.shift()).cumsum()
    for _, blk in d[sus].groupby(grp[sus]):
        a, b = blk.index[0], blk.index[-1]
        if (b - a) < pd.Timedelta(days=3):
            continue
        r = blk["value"].sum() / max(med[a.normalize():b.normalize()].sum(), 1e-9)
        if not 0.7 <= r <= 1.43:
            v[a:b] = np.nan
            log.append(f"rejected EA-Suspect block {a:%Y-%m-%d}..{b:%Y-%m-%d}: gauge/neighbour ratio {r:.2f}")
        else:
            log.append(f"kept EA-Suspect block {a:%Y-%m-%d}..{b:%Y-%m-%d}: ratio {r:.2f}")
    # (b) dry runs >= 7 days while neighbours had >= 15 mm (blocked funnel)
    c = day_tot(v)
    z = c.eq(0)          # confirmed-dry days only: already-rejected (NaN) days break a run
    g = (z != z.shift()).cumsum()
    for _, run in c[z].groupby(g[z]):
        if len(run) >= 7:
            a, b = run.index[0], run.index[-1]
            nm = med[a:b].sum()
            if nm >= 15:
                v[a + pd.Timedelta(hours=9): b + pd.Timedelta(hours=33)] = np.nan
                log.append(f"rejected dry run {a:%Y-%m-%d}..{b:%Y-%m-%d} ({len(run)} d): neighbours {nm:.1f} mm")
    log.append(f"valid 15-min values: {v.notna().mean():.2%} of {len(v)}")
    if verbose:
        print("Quality control:\n  " + "\n  ".join(log))
    return v, log


def season_blocks(v: pd.Series, season: str):
    """Split into season-years: dict year -> 15-min array (NaN = missing), aligned at 00:00."""
    m = v.index.month
    keep = np.isin(m, SEASON_MONTHS[season])
    s = v[keep]
    yr = s.index.year - ((season == "winter") & (s.index.month <= 4)).astype(int)
    return {int(y): grp.to_numpy() for y, grp in s.groupby(yr)}


def _suff_stats(x: np.ndarray, dry_mm: float = DRY_MM):
    """Sufficient statistics per scale: n, s1, s2, ndry, npair, sxy, sx, sy, s3.
    dry_mm: an interval counts as dry below this depth (0.1 for 0.2-mm tipping-bucket
    data; use ~1e-9 for continuous simulated data)."""
    out = np.zeros((SCALES.size, 9))
    for i, h in enumerate(SCALES):
        k = int(round(h / DT))
        n = x.size // k
        y = x[: n * k].reshape(n, k).sum(axis=1)          # NaN if any sub-value missing
        ok = np.isfinite(y)
        yo = y[ok]
        pair = ok[:-1] & ok[1:]
        a, b = y[:-1][pair], y[1:][pair]
        out[i] = [yo.size, yo.sum(), (yo ** 2).sum(), (yo < dry_mm).sum(),
                  a.size, (a * b).sum(), a.sum(), b.sum(), (yo ** 3).sum()]
    return out


def stats_from_suff(S):
    """Pooled statistics [mean24, var(h...), acov1(h...), pdry(h...), skew(SKEW_SCALES)]."""
    n, s1, s2, nd, npr, sxy, sx, sy, s3 = S.T
    mean = s1 / n
    var = s2 / n - mean ** 2
    acov = sxy / npr - (sx / npr) * (sy / npr)
    pdry = nd / n
    m3 = s3 / n - 3 * mean * s2 / n + 2 * mean ** 3
    skew = (m3 / var ** 1.5)[[int(np.argmin(np.abs(SCALES - h))) for h in SKEW_SCALES]]
    return np.concatenate([[mean[-1]], var, acov, pdry, skew])


STAT_NAMES = (["mean 24h"] + [f"var {h:g}h" for h in SCALES] + [f"acov1 {h:g}h" for h in SCALES]
              + [f"pdry {h:g}h" for h in SCALES] + [f"skew {h:g}h" for h in SKEW_SCALES])


# ============================================================================
# 2. model statistics (closed form, fast)
# ============================================================================
_GLAG_X, _GLAG_W = np.polynomial.laguerre.laggauss(60)
_GLEG_X, _GLEG_W = np.polynomial.legendre.leggauss(40)


def nsrp_pdry_fast(m: NSRP, h):
    """Vectorised Water Resour. Res. 27(7) (1991) dry probability; Gauss-Laguerre on (-inf,0],
    Gauss-Legendre on [0,h].  Agrees with the scipy.quad version to < 1e-7
    (checked in verify.py, B12)."""
    b, e, mc, lam = m.beta, m.eta, m.mu_c, m.lam
    h = np.atleast_1d(np.asarray(h, float))[:, None]

    def f_before(u):  # storm origin u <= 0
        qb = b * (np.exp(e * u) - np.exp(b * u)) / (b - e) + np.exp(b * u) - np.exp(-b * (h - u))
        return 1 - np.exp(-mc * qb)

    def f_inside(s):  # storm origin 0 <= s <= h
        return 1 - np.exp(-mc * (1 - np.exp(-b * (h - s))))

    def legendre(fun, a, c):  # a, c broadcastable (nh, 1)
        x = a + 0.5 * (c - a) * (_GLEG_X + 1)
        return 0.5 * ((c - a)[:, 0] if np.ndim(c - a) else (c - a)) * (fun(x) * _GLEG_W).sum(axis=1)

    # (-inf, 0]: Legendre on [-L1, 0] resolves the fast scale, Laguerre tail at the slow rate
    k_fast, k_slow = max(b, e), min(b, e)
    L1 = 10.0 / k_fast
    i1 = legendre(f_before, -L1 + 0 * h, 0 * h)
    u = -L1 - _GLAG_X / k_slow
    i1 = i1 + (f_before(u) * np.exp(_GLAG_X) * _GLAG_W).sum(axis=1) / k_slow
    # [0, h]: split near s = h where the integrand changes on the scale 1/beta
    L2 = np.minimum(h, 10.0 / b)
    i2 = legendre(f_inside, 0 * h, h - L2) + legendre(f_inside, h - L2, h)
    return np.exp(-lam * (i1 + i2))


def model_stats(model):
    comps = model.components.values() if isinstance(model, SuperposedNSRP) else [model]
    mean = sum(c.mean(24.0) for c in comps)
    var = sum(np.array([c.variance(h) for h in SCALES]) for c in comps)
    acov = sum(np.array([c.autocovariance(h, 1) for h in SCALES]) for c in comps)
    pdry = np.prod([nsrp_pdry_fast(c, SCALES) for c in comps], axis=0)
    # independent storm types: third central moments add
    m3 = sum(np.array([c.third_central_moment(h) for h in SKEW_SCALES]) for c in comps)
    vs = var[[int(np.argmin(np.abs(SCALES - h))) for h in SKEW_SCALES]]
    return np.concatenate([[mean], var, acov, pdry, m3 / vs ** 1.5])


# ============================================================================
# 3. parameterisation
# ============================================================================
# Physically based log-space bounds: lam (1/h), beta (1/h), mu_c (-), eta (1/h), mu_x (mm/h).
#   eta  <= 6 /h   : mean cell duration >= 10 min.  15-min data cannot resolve
#                    shorter cells; unconstrained fits ran to ~25-s "cells".
#   beta >= 0.01/h : cells of one storm spread over <= ~100 h (4 days); without it
#                    the frontal type became a weeks-long "wet season".
BOUNDS_1 = np.log([[1e-4, 0.3], [0.01, 5.0], [1.0, 100.0], [0.05, 6.0], [0.05, 60.0]])
# two-type: frontal (5) then convective (5), same bounds; the storm-type ordering
# (convective: shorter cells, more intense cells, more compact storms) is enforced
# by a penalty residual
# + log Weibull shape k of the convective cell intensity (k = 1: exponential; k < 1:
#   heavier tail).  The frontal type keeps exponential intensities.
BOUNDS_2 = np.vstack([BOUNDS_1, BOUNDS_1, np.log([[0.25, 1.5]])])
# "two_exp": the same two-type model with the shape fixed at k = 1 (exponential).
# Used when the free shape lands on a bound, i.e. the data do not identify the tail
# (see run()).
BOUNDS_2EXP = BOUNDS_2[:10]
SHAPE_INDEX = 10


def _bounds(kind):
    return {"one": BOUNDS_1, "two": BOUNDS_2, "two_exp": BOUNDS_2EXP}[kind]
NAMES = ["lam", "beta", "mu_c", "eta", "mu_x"]
ORDER_PENALTY = 10.0


def _nsrp(lam, beta, mu_c, eta, mu_x, shape=None):
    if abs(beta - eta) < 1e-6 * eta:      # formulas have a removable singularity at beta = eta
        beta = eta * (1 + 1e-6)
    if shape is None:
        return NSRP(lam, beta, mu_c, eta, mu_x)
    return NSRP(lam, beta, mu_c, eta, mu_x, "weibull", float(shape))


def build_model(p, kind):
    q = np.asarray(p, float)
    if kind == "one":
        return _nsrp(*np.exp(q))
    frontal = _nsrp(*np.exp(q[:5]))
    conv = _nsrp(*np.exp(q[5:10]), shape=np.exp(q[10]) if kind == "two" else None)
    return SuperposedNSRP({"convective": conv, "frontal": frontal})


def _order_violation(p):
    """Hinge penalties (log units): convective beta, eta, mu_x must exceed frontal ones."""
    q = np.asarray(p, float)
    return np.maximum(0.0, q[[1, 3, 4]] - q[[6, 8, 9]])


def residuals(p, kind, S_obs):
    with np.errstate(all="ignore"):
        T = model_stats(build_model(p, kind))
    r = T / S_obs - 1.0
    r = np.where(np.isfinite(r), r, 1e3)
    if kind != "one":
        r = np.concatenate([r, ORDER_PENALTY * _order_violation(p)])
    return r


def objective(p, kind, S_obs):
    return float(np.sum(residuals(p, kind, S_obs) ** 2))


def fit(S_obs, kind, seed=0, x0=None, global_search=True, de_x0=None, maxiter=300):
    bounds = _bounds(kind)
    lo, hi = bounds[:, 0], bounds[:, 1]
    if global_search:
        de = optimize.differential_evolution(objective, bounds, args=(kind, S_obs), seed=seed,
                                             popsize=15, maxiter=maxiter, tol=1e-10, polish=False,
                                             x0=None if de_x0 is None else np.clip(de_x0, lo, hi))
        x0 = de.x
    ls = optimize.least_squares(residuals, np.clip(x0, lo + 1e-9, hi - 1e-9), args=(kind, S_obs),
                                bounds=(lo, hi), x_scale=1.0, max_nfev=4000)
    return ls.x, float(np.sum(ls.fun ** 2))


def gauge_bias(model, season, n_seasons=150, seed=0):
    """Bias of every statistic caused by recording with a 0.2 mm tipping bucket:
    (statistics of the tipped series) - (statistics of the continuous series),
    estimated by simulating the model (common random numbers via ``seed``)."""
    rng = np.random.default_rng(seed)
    sx = np.zeros((SCALES.size, 9)); st = np.zeros((SCALES.size, 9))
    for _ in range(n_seasons):
        x = model.simulate(season_hours(season), DT, rng)
        sx += _suff_stats(x, dry_mm=1e-9)
        st += _suff_stats(tipping_bucket(x))
    return stats_from_suff(st) - stats_from_suff(sx)


def fit_with_gauge_correction(S_obs, kind, season, seed=0, n_iter=4, verbose=True, warm=None):
    """Global fit, then iterate: estimate the tipping-bucket bias at the current
    parameters, remove it from the observed statistics, refit locally.
    ``warm`` (optional) seeds the first global search with a known good point."""
    p, f = fit(S_obs, kind, seed=seed, de_x0=warm)
    p2, f2 = fit(S_obs, kind, seed=seed + 11)
    if f2 < f:
        p, f = p2, f2
    bias = np.zeros_like(S_obs)
    for it in range(n_iter):
        bias = gauge_bias(build_model(p, kind), season, seed=seed + 100)
        p_new, f = fit(S_obs - bias, kind, x0=p, global_search=False)
        step = float(np.max(np.abs(p_new - p)))
        p = p_new
        if verbose:
            print(f"    gauge-bias iteration {it + 1}: objective {f:.4f}, max |d log param| {step:.3f}")
        if step < 0.02:
            break
    return p, f, bias


def _warm_start(season, kind):
    """Internal parameter vector from the previous (exponential-intensity) calibration,
    if available, with Weibull shape k = 1 (i.e. starting from the exponential model)."""
    prev = OUT / "previous_exponential" / "calibrated_parameters.json"
    if kind != "two" or not prev.exists():
        return None
    pars = json.loads(prev.read_text(encoding="utf-8"))["seasons"][season]["two_type"]["parameters"]
    q = [np.log(pars[c][n]) for c in ("frontal", "convective") for n in NAMES]
    return np.array(q + [0.0])


def describe(model):
    comps = model.components if isinstance(model, SuperposedNSRP) else {"single": model}
    out = {}
    for k, c in comps.items():
        out[k] = {n: float(getattr(c, n)) for n in NAMES}
        if c.x_dist != "exp":
            out[k].update(x_dist=c.x_dist, x_shape=float(c.x_shape))
    return out


# ============================================================================
# 4. simulation helpers for validation
# ============================================================================
def seasonal_maxima(x: np.ndarray, durations=(1.0, 6.0, 24.0)):
    """Maxima of fixed-interval totals (clock hours / days) in one season."""
    out = []
    for d in durations:
        k = int(round(d / DT))
        n = x.size // k
        y = x[: n * k].reshape(n, k).sum(axis=1)
        out.append(np.nanmax(y) if np.isfinite(y).any() else np.nan)
    return np.array(out)


def season_hours(season):
    return 184 * 24.0 if season == "summer" else 181 * 24.0


# ============================================================================
# 5. main workflow
# ============================================================================
def run(n_boot=100, n_ens=200, seed=1):
    OUT.mkdir(exist_ok=True)
    rng = np.random.default_rng(seed)
    v, qclog = qc_gauge()
    report = {"data": {"gauge": "Cosford (EA 435510), 15-min, 0.2 mm tipping bucket",
                       "period": f"{v.index[0]:%Y-%m-%d} to {v.index[-1]:%Y-%m-%d}",
                       "source": "Environment Agency Hydrology API, Open Government Licence v3",
                       "qc": qclog},
              "seasons": {}}
    figs_val = {}
    for season in ("summer", "winter"):
        print(f"\n===== {season} =====")
        blocks = season_blocks(v, season)
        years = sorted(blocks)
        suff = np.stack([_suff_stats(blocks[y]) for y in years])        # [B, scales, 8]
        S_obs = stats_from_suff(suff.sum(0))
        # bootstrap of the observed statistics (season-year blocks)
        boot_idx = rng.integers(0, len(years), size=(n_boot, len(years)))
        S_boot = np.array([stats_from_suff(suff[ix].sum(0)) for ix in boot_idx])
        res = {"n_season_years": len(years), "observed": dict(zip(STAT_NAMES, S_obs.tolist())),
               "observed_boot_se": dict(zip(STAT_NAMES, S_boot.std(0, ddof=1).tolist()))}
        fits = {}
        for kind in ("one", "two"):
            t0 = time.time()
            # two global searches + iterative tipping-bucket bias correction
            p, f, bias = fit_with_gauge_correction(S_obs, kind, season, seed=seed,
                                                   warm=_warm_start(season, kind))
            label = kind
            print(f"  {kind}-type fit: objective {f:.4f} ({time.time()-t0:.0f} s)")
            shape_note = None
            if kind == "two":
                lo_k, hi_k = BOUNDS_2[SHAPE_INDEX]
                k_fit = float(np.exp(p[SHAPE_INDEX]))
                if min(p[SHAPE_INDEX] - lo_k, hi_k - p[SHAPE_INDEX]) < 0.01:
                    # Shape on a bound: the fit only drifts towards it because k trades
                    # off against the other parameters (objective change far below the
                    # sampling noise), so the tail is not identified.  Use k = 1.
                    f_free = f
                    kind = "two_exp"
                    p, f, bias = fit_with_gauge_correction(S_obs, kind, season, seed=seed,
                                                           warm=p[:SHAPE_INDEX], n_iter=4)
                    shape_note = (f"free Weibull shape reached its bound (k = {k_fit:.2f}, objective "
                                  f"{f_free:.4f}); tail not identified, refitted with exponential "
                                  f"cell intensities (k = 1), objective {f:.4f}")
                    print("  " + shape_note)
            m = build_model(p, kind)
            # parameter uncertainty: refit every bootstrap sample from the best fit
            # (gauge bias held at its converged value)
            t0 = time.time()
            P_boot, F_boot = [], []
            for Sb in S_boot - bias:
                # two local starts (best fit, perturbed best fit); keep the better
                pb, fb = fit(Sb, kind, x0=p, global_search=False)
                pc, fc = fit(Sb, kind, x0=p + rng.normal(0, 0.3, p.size), global_search=False)
                if fc < fb:
                    pb, fb = pc, fc
                P_boot.append(pb); F_boot.append(fb)
            P_boot = np.array(P_boot)
            print(f"  {kind}-type bootstrap: {n_boot} refits in {time.time()-t0:.0f} s")
            fits[label] = dict(p=p, f=f, model=m, P_boot=P_boot, bias=bias, kind=kind)
            par = describe(m)
            boot_pars = [describe(build_model(pb, kind)) for pb in P_boot]
            ci = {c: {n: [float(np.percentile([bp[c][n] for bp in boot_pars], q)) for q in (5, 95)]
                      for n, v in par[c].items() if not isinstance(v, str)} for c in par}
            T = model_stats(m)
            bnd = _bounds(kind)
            at_bound = [i for i in range(p.size) if min(p[i] - bnd[i, 0], bnd[i, 1] - p[i]) < 0.01]
            if at_bound:
                print(f"  WARNING: {kind}-type internal parameters {at_bound} at a search bound")
            res[f"{label}_type"] = {
                "objective": f, "parameters": par, "parameters_90ci": ci,
                "convective_intensity": ("exponential (k = 1)" if kind == "two_exp" else
                                         "Weibull, fitted shape" if kind == "two" else "exponential"),
                "shape_selection_note": shape_note,
                "internal_params_at_bound": at_bound,
                "fitted_stats": dict(zip(STAT_NAMES, T.tolist())),
                "gauge_bias": dict(zip(STAT_NAMES, bias.tolist())),
                "fitted_stats_as_recorded": dict(zip(STAT_NAMES, (T + bias).tolist())),
                "rain_share": ({k: float(c.mean(24) / m.mean(24)) for k, c in m.components.items()}
                               if kind != "one" else {"single": 1.0}),
                "rain_share_90ci": ({k: [float(np.percentile(
                    [build_model(pb, kind).components[k].mean(24) / build_model(pb, kind).mean(24)
                     for pb in P_boot], q)) for q in (5, 95)] for k in ("convective", "frontal")}
                    if kind != "one" else None),
            }
        # ---- validation on seasonal maxima (not used in fitting)
        obs_max = []
        for y in years:
            x = blocks[y]
            if np.isfinite(x).mean() >= 0.9 and x.size >= 0.9 * season_hours(season) / DT:
                obs_max.append(seasonal_maxima(x))
        obs_max = np.sort(np.array(obs_max), axis=0)
        n_obs = obs_max.shape[0]
        Tseason = season_hours(season)
        val = {}
        for kind in ("one", "two"):
            sims = np.empty((n_ens, n_obs, 3))
            for k in range(n_ens):
                mk = build_model(fits[kind]["P_boot"][k % n_boot], fits[kind]["kind"])
                mx = [seasonal_maxima(tipping_bucket(mk.simulate(Tseason, DT, rng))) for _ in range(n_obs)]
                sims[k] = np.sort(np.array(mx), axis=0)
            lo, med, hi = (np.percentile(sims, q, axis=0) for q in (5, 50, 95))
            inside = ((obs_max >= lo) & (obs_max <= hi)).mean(axis=0)
            val[kind] = dict(lo=lo, med=med, hi=hi,
                             coverage={f"{d}h": float(c) for d, c in zip((1, 6, 24), inside)},
                             median_ratio_sim_over_obs={f"{d}h": float(np.median(med[:, i]) / np.median(obs_max[:, i]))
                                                        for i, d in enumerate((1, 6, 24))})
            print(f"  {kind}-type: share of observed maxima inside 90% band "
                  f"{val[kind]['coverage']}, median sim/obs {val[kind]['median_ratio_sim_over_obs']}")
        res["validation_seasonal_maxima"] = {k: {"coverage_90band": val[k]["coverage"],
                                                 "median_ratio_sim_over_obs": val[k]["median_ratio_sim_over_obs"]}
                                             for k in val}
        res["observed_seasonal_maxima_mm"] = {f"{d}h": obs_max[:, i].tolist() for i, d in enumerate((1, 6, 24))}
        report["seasons"][season] = res
        figs_val[season] = (obs_max, val, S_obs, S_boot, fits)
    with open(OUT / "calibrated_parameters.json", "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    _figures(figs_val)
    _write_markdown(report)
    print(f"\nwrote {OUT / 'calibrated_parameters.json'}, calibration_report.md and figures")
    return report


def _figures(figs):
    # statistics fit
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.5))
    for row, season in enumerate(("summer", "winter")):
        _, _, S_obs, S_boot, fits = figs[season]
        lo, hi = np.percentile(S_boot, [5, 95], axis=0)
        for col, (name, sl) in enumerate((("variance (mm^2)", slice(1, 7)), ("lag-1 autocovariance (mm^2)", slice(7, 13)),
                                          ("proportion dry", slice(13, 19)))):
            ax = axs[row, col]
            ax.fill_between(SCALES, lo[sl], hi[sl], color="0.8", label="observed 90% bootstrap")
            ax.plot(SCALES, S_obs[sl], "ko", label="observed")
            for kind, st in (("one", "b--"), ("two", "r-")):
                ax.plot(SCALES, (model_stats(fits[kind]["model"]) + fits[kind]["bias"])[sl], st,
                        label=f"{kind}-type NSRP (as recorded by gauge)")
            ax.set_xscale("log"); ax.set(title=f"{season}: {name}", xlabel="aggregation h (h)")
            if col < 2:
                ax.set_yscale("log")
            ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "fit_statistics.png", dpi=130); plt.close(fig)
    # extremes
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.5))
    for row, season in enumerate(("summer", "winter")):
        obs_max, val, *_ = figs[season]
        n = obs_max.shape[0]
        gum = -np.log(-np.log((np.arange(1, n + 1) - 0.44) / (n + 0.12)))   # Gringorten
        for col, d in enumerate((1, 6, 24)):
            ax = axs[row, col]
            for kind, c in (("one", "tab:blue"), ("two", "tab:red")):
                v = val[kind]
                ax.fill_between(gum, v["lo"][:, col], v["hi"][:, col], color=c, alpha=0.2)
                ax.plot(gum, v["med"][:, col], color=c, label=f"{kind}-type: median & 90% band")
            ax.plot(gum, obs_max[:, col], "ko", label="observed (Cosford)")
            ax.set(title=f"{season} maxima, {d}-h", xlabel="Gumbel reduced variate", ylabel="depth (mm)")
            ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "validation_extremes.png", dpi=130); plt.close(fig)


def _write_markdown(rep):
    L = ["# Calibration report: Cosford (EA 435510)", "",
         f"Data: {rep['data']['gauge']}, {rep['data']['period']}. {rep['data']['source']}.", "",
         "Quality control:", ""] + [f"* {q}" for q in rep["data"]["qc"]] + [""]
    for season, r in rep["seasons"].items():
        L += [f"## {season.capitalize()} ({r['n_season_years']} season-years)", ""]
        for kind in ("two", "one"):
            k = r[f"{kind}_type"]
            L += [f"### {kind}-type model (objective {k['objective']:.4f})", "",
                  f"Convective cell intensities: {k.get('convective_intensity', 'exponential')}."
                  + (f" Note: {k['shape_selection_note']}." if k.get("shape_selection_note") else ""), "",
                  "| component | parameter | value | 90% bootstrap CI |", "|---|---|---:|---|"]
            for comp, pars in k["parameters"].items():
                for n, val in pars.items():
                    if isinstance(val, str):
                        continue
                    lo, hi = k["parameters_90ci"][comp][n]
                    L.append(f"| {comp} | {n} | {val:.4g} | {lo:.4g} - {hi:.4g} |")
            if k.get("rain_share_90ci"):
                L += ["", "Share of seasonal rainfall: " + ", ".join(
                    f"{c} {k['rain_share'][c]:.0%} (90% CI {a:.0%}-{b:.0%})"
                    for c, (a, b) in k["rain_share_90ci"].items())]
            L.append("")
        L += ["Model statistics are shown as a 0.2 mm tipping-bucket gauge would record them "
              "(exact model statistic + simulated gauge bias).", "",
              "| statistic | observed | bootstrap SE | two-type | one-type | gauge bias (two-type) |",
              "|---|---:|---:|---:|---:|---:|"]
        for n in STAT_NAMES:
            L.append(f"| {n} | {r['observed'][n]:.4g} | {r['observed_boot_se'][n]:.2g} | "
                     f"{r['two_type']['fitted_stats_as_recorded'][n]:.4g} | "
                     f"{r['one_type']['fitted_stats_as_recorded'][n]:.4g} | "
                     f"{r['two_type']['gauge_bias'][n]:+.4f} |")
        L += ["", "Validation, seasonal maxima (not fitted):", ""]
        for kind, vv in r["validation_seasonal_maxima"].items():
            L.append(f"* {kind}-type: observed maxima inside the 90% band: "
                     + ", ".join(f"{d} {c:.0%}" for d, c in vv["coverage_90band"].items())
                     + "; median simulated/observed: "
                     + ", ".join(f"{d} {c:.2f}" for d, c in vv["median_ratio_sim_over_obs"].items()))
        L.append("")
    (OUT / "calibration_report.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def tipping_bucket(x: np.ndarray, tip: float = 0.2) -> np.ndarray:
    """Record a continuous depth series as a tipping-bucket gauge would (whole tips)."""
    c = np.floor(np.cumsum(x) / tip + 1e-12)
    return tip * np.diff(np.concatenate([[0.0], c]))


def tipping_bucket_check(n_seasons=200, seed=5):
    """Bias in the dry proportion caused by the 0.2 mm tip resolution: simulate
    the calibrated models, record them through a virtual tipping bucket, and
    compare with the model's exact (continuous) statistics."""
    rep = json.loads((OUT / "calibrated_parameters.json").read_text(encoding="utf-8"))
    rng = np.random.default_rng(seed)
    out = {}
    lines = ["", "## Measurement check: 0.2 mm tipping bucket", "",
             "The calibrated two-type model was simulated for "
             f"{n_seasons} seasons and recorded through a virtual 0.2 mm tipping bucket.", "",
             "| season | statistic | model exact | recorded by bucket | observed |", "|---|---|---:|---:|---:|"]
    for season in ("summer", "winter"):
        pars = rep["seasons"][season]["two_type"]["parameters"]
        m = SuperposedNSRP({k: NSRP(**v) for k, v in pars.items()})
        sx = np.zeros((SCALES.size, 9)); st = np.zeros((SCALES.size, 9))
        for _ in range(n_seasons):
            x = m.simulate(season_hours(season), DT, rng)
            sx += _suff_stats(x, dry_mm=1e-9)
            st += _suff_stats(tipping_bucket(x))
        exact, tipped = stats_from_suff(sx), stats_from_suff(st)
        obs = np.array([rep["seasons"][season]["observed"][n] for n in STAT_NAMES])
        out[season] = {n: {"continuous": float(a), "tipping_bucket": float(b)}
                       for n, a, b in zip(STAT_NAMES, exact, tipped)}
        for i, n in enumerate(STAT_NAMES):
            if n.startswith("pdry") or n in ("var 0.25h", "var 1h"):
                lines.append(f"| {season} | {n} | {exact[i]:.4f} | {tipped[i]:.4f} | {obs[i]:.4f} |")
        print(f"  {season}: pdry 1h continuous {exact[13+1]:.4f} vs tipping bucket {tipped[13+1]:.4f}")
    rep["tipping_bucket_check"] = out
    (OUT / "calibrated_parameters.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
    with open(OUT / "calibration_report.md", "a", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--tip-check":
        tipping_bucket_check()
    else:
        nb = int(sys.argv[1]) if len(sys.argv) > 1 else 100
        run(n_boot=nb)
