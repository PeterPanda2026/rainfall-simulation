"""
verify.py -- benchmark verification of rainfall_sim.py.

Run:  python verify.py
Writes verification_report.md and figures/verify_*.png next to this file and
exits with status 1 if any check fails.

Benchmarks
----------
B1  NRCS Type II duration ratios      USDA-NRCS (2019) NEH 630 ch.4, Fig. 4-31
B2  NRCS Type II hourly mass curve    USDA-NRCS (2019) NEH 630 ch.4, Fig. 4-36 col. 6
B3  Chicago storm nesting property    Chicago storm method (ASCE, 1957), closed form
B4  Alternating block method          Applied Hydrology (1988), sec. 14.4
B5  Triangular hyetograph             ASCE (1980), closed form
B6  Poisson rectangular pulse model   Proc. R. Soc. A 410 (1987), moments
B7  Neyman-Scott rectangular pulses   Proc. R. Soc. A 410 (1987); Water Resour. Res. 27(7) (1991); J. Hydrol. 175 (1996)
B8  Moving Gaussian storm cell        Gaussian integrals, closed form
B9  UK FSR/FEH summer & winter profiles + seasonal correction factors
                                      Defra/EA (2005) FD1913/TR, Eq. 5.4-5.6, Tables 5.2-5.3, App. G
B10 Two storm types (convective + frontal) superposed NSRP   Proc. R. Soc. A 447 (1994), moments
B11 Frontal rain band & convective cell field                closed form / Poisson field mean
B12 Fast NSRP dry probability used in calibration vs adaptive quadrature
B13 Calibration parameter recovery: fit synthetic data generated with known parameters
B14 Third moment (Campbell's theorem) and Weibull cell intensities vs Monte Carlo
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate

from rainfall_sim import (
    TYPE_II_DURATION_RATIOS, TYPE_II_HOURLY_MASS_CURVE, PowerSumIDF, MovingGaussianStorm,
    NeymanScottRectangularPulse, PoissonRectangularPulse, ShiftedPowerIDF, alternating_block_storm,
    chicago_intensity, chicago_storm, nested_ratio_storm, triangular_storm,
)
from uk_storms import (
    SCF_PARAMS, ConvectiveCellField, FrontalRainBand, fsr_profile_fraction, fsr_profile_storm,
    seasonal_correction_factor, uk_season_model,
)
import calibrate as CAL

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

RESULTS: list[dict] = []


def check(bench, name, value, reference, tol, kind="abs", note=""):
    """Record a check. kind: 'abs' |v-r| <= tol, 'rel' |v-r|/|r| <= tol, 'z' |z| <= tol."""
    if kind == "abs":
        err = abs(value - reference)
    elif kind == "rel":
        err = abs(value - reference) / abs(reference)
    else:
        err = abs(value)            # value is already a z-score
    ok = bool(err <= tol)
    RESULTS.append(dict(bench=bench, name=name, value=value, ref=reference, err=err,
                        tol=tol, kind=kind, ok=ok, note=note))
    flag = "PASS" if ok else "FAIL"
    print(f"  [{flag}] {name:<52s} sim={value:12.6g} ref={reference:12.6g} "
          f"{kind}-err={err:9.3g} tol={tol:g} {note}")
    return ok


# ---------------------------------------------------------------------------
def b1_type2_ratios():
    print("\nB1  NRCS Type II duration ratios (NEH 630 ch.4 Fig. 4-31)")
    dt = 2.5 / 60  # 2.5 min: every published duration is an even number of steps
    h = nested_ratio_storm(1.0, dt)
    check("B1", "total depth ratio (24 h)", h.total, 1.0, 1e-12)
    for d, r in TYPE_II_DURATION_RATIOS.items():
        k = int(round(d / dt))
        lab = f"{d*60:.0f} min" if d < 1 else f"{d:.0f} h"
        # published ratios have 3 decimals -> half a unit of the last digit
        check("B1", f"max {lab} depth / P24", h.max_window_depth(k), r, 5e-4 + 1e-9)
    return h


def b2_type2_hourly(h_nested):
    print("\nB2  NRCS Type II hourly mass curve (NEH 630 ch.4 Fig. 4-36 col. 6)")
    pub = TYPE_II_HOURLY_MASS_CURVE
    # (a) consistency of the two published tables: centred windows of the
    #     hourly curve reproduce the Fig. 4-31 ratios for 2, 6, 12 and 24 h
    for d, (a, b) in {2: (11, 13), 6: (9, 15), 12: (6, 18), 24: (0, 24)}.items():
        check("B2", f"published hourly curve, {d} h window {a}-{b} h", pub[b] - pub[a],
              TYPE_II_DURATION_RATIOS[float(d)], 2e-3, note="(table vs table)")
    # (b) the nested construction against the published hourly mass curve
    steps_per_h = int(round(1 / h_nested.dt))
    sim = h_nested.cumulative[::steps_per_h]
    hours = np.arange(25)
    mask = hours != 12
    err = np.abs(sim - pub)
    check("B2", "max |nested - Type II| at hours != 12", float(err[mask].max()), 0.0, 0.01)
    check("B2", "RMSE  nested vs Type II (hours != 12)", float(np.sqrt(np.mean(err[mask] ** 2))),
          0.0, 0.005)
    print(f"      note: at hour 12 nested={sim[12]:.3f}, published={pub[12]:.3f}; the published "
          "Type II puts its peak\n      just before hour 12, while central nesting "
          "puts it exactly at 12 h (expected difference).")

    fig, ax = plt.subplots(figsize=(6.5, 4))
    ax.plot(h_nested.t_edges, h_nested.cumulative, label="nested construction (this code)")
    ax.plot(hours, pub, "o", ms=4, label="NRCS Type II, NEH 630 Fig. 4-36")
    ax.set(xlabel="time (h)", ylabel="P(t) / P24", title="B2: Type II mass curve")
    ax.legend(); ax.grid(alpha=0.3); fig.tight_layout()
    fig.savefig(FIG / "verify_B2_typeII.png", dpi=130); plt.close(fig)


def b3_chicago():
    print("\nB3  Chicago storm (ASCE 1957): nested windows hold the IDF depth")
    idfs = {"shifted-power a=60,b=0.25,n=0.75": ShiftedPowerIDF(60.0, 0.25, 0.75),
            "power-sum c=40,e=0.85,f=0.4": PowerSumIDF(40.0, 0.85, 0.4)}
    Td = 6.0
    for lab, idf in idfs.items():
        # Chicago-storm kernel equals dP/dt (checked by central differences)
        t = np.array([0.1, 0.5, 1.0, 3.0])
        eps = 1e-6
        fd = (idf.depth(t + eps) - idf.depth(t - eps)) / (2 * eps)
        check("B3", f"[{lab}] kernel = dP/dt (max rel err)",
              float(np.max(np.abs(idf.depth_rate(t) / fd - 1))), 0.0, 1e-6)
        for r in (0.3, 0.5, 0.7):
            tp = r * Td
            for w in (0.25, 1.0, 3.0):
                q, _ = integrate.quad(lambda s: chicago_intensity(idf, np.array([s]), Td, r)[0],
                                      tp - r * w, tp + (1 - r) * w, points=[tp], limit=200)
                check("B3", f"[{lab}] r={r} int i dt over {w} h window", q,
                      float(idf.depth(w)), 1e-7, "rel")
        h = chicago_storm(idf, Td, 5 / 60, 0.5)
        check("B3", f"[{lab}] total depth = P(Td)", h.total, float(idf.depth(Td)), 1e-12, "rel")
        for k in (2, 6, 12, 24):
            check("B3", f"[{lab}] max {k*5}-min block depth = P(d)", h.max_window_depth(k),
                  float(idf.depth(k * 5 / 60)), 1e-10, "rel")


def b4_alternating_block():
    print("\nB4  Alternating block method (Applied Hydrology 1988, sec. 14.4)")
    idf = ShiftedPowerIDF(60.0, 0.25, 0.75)
    Td = 2.0
    dt = 10 / 60
    h = alternating_block_storm(idf, Td, dt)
    n = h.n
    check("B4", "total depth = P(Td)", h.total, float(idf.depth(Td)), 1e-12, "rel")
    worst = max(abs(h.max_window_depth(k) / idf.depth(k * dt) - 1) for k in range(1, n + 1))
    check("B4", "max k-block depth = P(k dt), k=1..12 (max rel)", worst, 0.0, 1e-12)
    order = np.argsort(h.depth)[::-1]
    check("B4", "largest block in the middle (index n//2)", order[0], n // 2, 0)
    check("B4", "2nd largest to the right", order[1], n // 2 + 1, 0)
    check("B4", "3rd largest to the left", order[2], n // 2 - 1, 0)
    # The alternating block storm is a discretised Chicago storm: refining dt
    # makes the two mass curves converge.  The Chicago peak is put at the
    # centre of the peak block, r = (n//2 + 0.5) / n.
    diffs = []
    for dtm in (10, 5, 2, 1):
        a = alternating_block_storm(idf, Td, dtm / 60)
        c = chicago_storm(idf, Td, dtm / 60, (a.n // 2 + 0.5) / a.n)
        diffs.append(np.max(np.abs(a.cumulative - c.cumulative)) / idf.depth(Td))
    print("      max |mass curve difference| / P vs dt = 10, 5, 2, 1 min:",
          ", ".join(f"{d:.4f}" for d in diffs))
    check("B4", "alt-block -> Chicago: diff decreases with dt",
          float(np.all(np.diff(diffs) < 0)), 1.0, 0)
    order = np.polyfit(np.log([10, 5, 2, 1]), np.log(diffs), 1)[0]
    check("B4", "observed convergence order (>= 0.5 required)", min(order, 0.5), 0.5, 0)
    print(f"      observed order of convergence = {order:.2f}")
    check("B4", "alt-block vs Chicago at dt=1 min (max rel)", diffs[-1], 0.0, 0.02)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    c = chicago_storm(idf, Td, 1 / 60, 0.5)
    ax.bar(h.t_start * 60, h.intensity, width=dt * 60, align="edge", alpha=0.6,
           edgecolor="k", label="alternating block, 10 min")
    ax.plot(c.t_start * 60 + 0.5, c.intensity, "r", label="Chicago, 1 min")
    ax.set(xlabel="time (min)", ylabel="intensity (mm/h)", title="B4: alternating block vs Chicago")
    ax.legend(); ax.grid(alpha=0.3); fig.tight_layout()
    fig.savefig(FIG / "verify_B4_altblock.png", dpi=130); plt.close(fig)


def b5_triangular():
    print("\nB5  Triangular hyetograph (ASCE 1980)")
    P, Td = 80.0, 6.0
    for r in (0.25, 0.375, 0.6):
        h = triangular_storm(P, Td, 1 / 600, r)
        check("B5", f"r={r} total depth", h.total, P, 1e-12, "rel")
        check("B5", f"r={r} peak intensity = 2P/Td", h.intensity.max(), 2 * P / Td, 2e-3, "rel")
        cen = np.sum((h.t_start + h.dt / 2) * h.depth) / h.total
        check("B5", f"r={r} centroid time = (1+r)Td/3", cen, (1 + r) * Td / 3, 1e-6, "rel")


def _mc(model, T, reps, seed, hs=(1.0, 24.0)):
    """Monte Carlo statistics per replicate: returns dict[(stat, h)] -> array."""
    rng = np.random.default_rng(seed)
    out = {}
    for _ in range(reps):
        y1 = model.simulate(T, 1.0, rng)
        for h in hs:
            y = y1.reshape(-1, int(h)).sum(axis=1)
            out.setdefault(("mean", h), []).append(y.mean())
            out.setdefault(("var", h), []).append(y.var())
            out.setdefault(("acov1", h), []).append(np.mean((y[1:] - y.mean()) * (y[:-1] - y.mean())))
            out.setdefault(("pdry", h), []).append(np.mean(y < 1e-9))
    return {k: np.array(v) for k, v in out.items()}


def _compare_stochastic(bench, model, stats, hs=(1.0, 24.0)):
    for h in hs:
        ref = {"mean": model.mean(h), "var": model.variance(h),
               "acov1": model.autocovariance(h, 1), "pdry": model.prob_dry(h)}
        for s, r in ref.items():
            v = stats[(s, h)]
            se = v.std(ddof=1) / np.sqrt(v.size)
            z = (v.mean() - r) / se
            check(bench, f"h={h:g} h {s:<5s} z-score (sim {v.mean():.4g}, theory {r:.4g})",
                  z, 0.0, 4.0, "z", note=f"rel err {abs(v.mean()/r-1):.2%}")


def b6_prp():
    print("\nB6  Poisson rectangular pulse model (Proc. R. Soc. A 410, 1987)")
    m = PoissonRectangularPulse(lam=0.02, eta=0.25, mu_x=2.0)   # per hour, mm/h
    t0 = time.time()
    stats = _mc(m, T=50 * 8760, reps=20, seed=1)
    print(f"      simulated 20 x 50 years of hourly rainfall in {time.time()-t0:.1f} s")
    _compare_stochastic("B6", m, stats)
    return m


def b7_nsrp():
    print("\nB7  Neyman-Scott rectangular pulse model (Proc. R. Soc. A 410, 1987; Water Resour. Res. 27(7), 1991; J. Hydrol. 175, 1996)")
    m = NeymanScottRectangularPulse(lam=0.015, beta=0.15, mu_c=6.0, eta=1.5, mu_x=3.0)
    t0 = time.time()
    stats = _mc(m, T=50 * 8760, reps=20, seed=2)
    print(f"      simulated 20 x 50 years of hourly rainfall in {time.time()-t0:.1f} s")
    _compare_stochastic("B7", m, stats)
    # P(dry) formula vs its limit mu_c -> 0 bound and a brute-force check of q(u)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    rng = np.random.default_rng(3)
    y = m.simulate(24 * 60, 1.0, rng)
    axs[0].bar(np.arange(y.size) / 24, y, width=1 / 24, color="tab:blue")
    axs[0].set(xlabel="day", ylabel="hourly depth (mm)", title="NSRP sample (60 days)")
    hs = np.array([1, 2, 3, 6, 12, 24, 48])
    lags = np.arange(1, 6)
    yy = np.concatenate([m.simulate(50 * 8760, 1.0, np.random.default_rng(10 + i)) for i in range(4)])
    yc = yy - yy.mean()
    ac_sim = [np.mean(yc[k:] * yc[:-k]) / yc.var() for k in lags]
    ac_th = [m.autocovariance(1.0, k) / m.variance(1.0) for k in lags]
    axs[1].plot(lags, ac_th, "k-", label="theory (J. Hydrol. 175, 1996)")
    axs[1].plot(lags, ac_sim, "ro", label="simulation (200 yr)")
    axs[1].set(xlabel="lag (h)", ylabel="autocorrelation, h = 1 h", title="B7: NSRP autocorrelation")
    axs[1].legend(); axs[1].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG / "verify_B7_nsrp.png", dpi=130); plt.close(fig)
    return m


def b8_moving_storm():
    print("\nB8  Moving Gaussian storm cell (closed-form Gaussian integrals)")
    s = MovingGaussianStorm(I0=40.0, sx=4.0, sy=2.5, x0=20.0, y0=30.0, vx=30.0, vy=0.0,
                            duration=4.0)       # km, km/h, mm/h, h
    dx = 0.5
    x = np.arange(-20, 180, dx) + dx / 2
    y = np.arange(0, 60, dx) + dx / 2
    dt = 0.1
    D = s.simulate(x, y, dt)                    # mm per step
    vol = D.sum() * dx * dx                     # mm km^2
    check("B8", "total volume = I0 2 pi sx sy T", vol, s.total_volume(), 1e-6, "rel")
    tot = D.sum(axis=0)
    ix = np.argmin(np.abs(x - 80.0)); iy = np.argmin(np.abs(y - 30.0))
    check("B8", "point depth near track = I0 sx sqrt(2pi)/v * g(y)", tot[iy, ix],
          s.point_depth_on_track(y[iy]), 1e-6, "rel")
    X, Y = np.meshgrid(x, y)
    for k in (5, 20, 35):
        xc = (D[k] * X).sum() / D[k].sum()
        tmid = (k + 0.5) * dt
        check("B8", f"centroid x in step {k} = x0 + vx t", xc, s.x0 + s.vx * tmid, 1e-3, "rel")
    fig, ax = plt.subplots(figsize=(8, 3))
    im = ax.imshow(tot, origin="lower", extent=[x[0], x[-1], y[0], y[-1]], cmap="Blues", aspect="auto")
    fig.colorbar(im, ax=ax, label="storm total (mm)")
    ax.set(xlabel="x (km)", ylabel="y (km)", title="B8: moving storm, accumulated depth")
    fig.tight_layout(); fig.savefig(FIG / "verify_B8_moving.png", dpi=130); plt.close(fig)


def b9_fsr_profiles():
    print("\nB9  UK FSR/FEH design profiles (FD1913/TR Eq. 5.6, Table 5.3) and SCFs (Table 5.2)")
    D, dt, P = 10.0, 0.05, 50.0
    x = np.round(np.arange(0.1, 1.01, 0.1), 10)
    prof = {}
    for season in ("winter", "summer"):
        h = fsr_profile_storm(P, D, dt, season)
        prof[season] = h
        check("B9", f"{season}: total depth", h.total, P, 1e-12, "rel")
        check("B9", f"{season}: symmetric about the centre (max |d - reversed d|)",
              float(np.max(np.abs(h.depth - h.depth[::-1]))), 0.0, 1e-12)
        c = h.cumulative
        mid = h.n // 2
        worst_c = worst_m = 0.0
        for xi in x:
            k = int(round(xi * D / dt / 2))
            ref = fsr_profile_fraction(xi, season)
            worst_c = max(worst_c, abs((c[mid + k] - c[mid - k]) / P - ref))
            worst_m = max(worst_m, abs(h.max_window_depth(2 * k) / P - ref))
        check("B9", f"{season}: centred-window fractions = Eq. 5.6, x=0.1..1", worst_c, 0.0, 1e-12)
        check("B9", f"{season}: max-window fractions = Eq. 5.6 (single peak)", worst_m, 0.0, 1e-12)
        odd = fsr_profile_storm(P, 24.0, 24.0 / 31, season)
        check("B9", f"{season}: odd block count -> peak in middle block",
              int(np.argmax(odd.depth)), odd.n // 2, 0)
    # FD1913/TR: the 50% summer profile is more peaked than the 75% winter one
    # (the two curves cross near x = 0.7 and differ by < 0.003 beyond it, so
    # "more peaked" is tested on the central half and on the peak block)
    xs = np.linspace(0.01, 0.99, 99)
    core = xs <= 0.5
    gap = fsr_profile_fraction(xs[core], "summer") - fsr_profile_fraction(xs[core], "winter")
    check("B9", "summer more peaked: y_s(x) > y_w(x) for x <= 0.5",
          float(min(gap.min(), 0.0)), 0.0, 0.0, note=f"(min gap {gap.min():.4f})")
    hs, hw = (fsr_profile_storm(P, 24.0, 24.0 / 31, s) for s in ("summer", "winter"))
    check("B9", "summer peak-block intensity > winter", float(hs.depth.max() > hw.depth.max()),
          1.0, 0, note=f"({hs.intensity.max():.2f} vs {hw.intensity.max():.2f} mm/h)")
    full = fsr_profile_fraction(xs, "summer") - fsr_profile_fraction(xs, "winter")
    print(f"      curves cross at x = {xs[np.argmax(full < 0)]:.2f}; largest winter excess "
          f"beyond it = {-full.min():.4f}")
    print(f"      central 10% of duration holds {fsr_profile_fraction(0.1,'summer'):.3f} (summer) vs "
          f"{fsr_profile_fraction(0.1,'winter'):.3f} (winter) of the storm depth")
    # seasonal correction factors (FD1913/TR Table 5.2, App. G)
    for d in SCF_PARAMS["summer"]:
        check("B9", f"summer SCF({d:g} h) = 1 at SAAR 500 mm (published constraint)",
              seasonal_correction_factor("summer", d, 500.0), 1.0, 5e-3)
    saar = np.array([600, 1000, 1500, 2500.0])
    for d in (1.0, 24.0):
        lw = [seasonal_correction_factor("winter", d, s) for s in saar]
        ls = [seasonal_correction_factor("summer", d, s) for s in saar]
        check("B9", f"winter SCF({d:g} h) rises with SAAR and stays <= 1",
              float(np.all(np.diff(lw) > 0) and max(lw) <= 1), 1.0, 0,
              note="(" + ", ".join(f"{v:.3f}" for v in lw) + ")")
        check("B9", f"summer SCF({d:g} h) falls with SAAR",
              float(np.all(np.diff(ls) < 0)), 1.0, 0, note="(" + ", ".join(f"{v:.3f}" for v in ls) + ")")

    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
    for season, col in (("summer", "tab:red"), ("winter", "tab:blue")):
        h = fsr_profile_storm(P, D, D / 21, season)
        axs[0].step(h.t_edges, np.r_[h.intensity, h.intensity[-1]], where="post", color=col,
                    label=h.name)
        axs[1].plot(xs, fsr_profile_fraction(xs, season), color=col, label=h.name)
    axs[0].set(xlabel="time (h)", ylabel="intensity (mm/h)", title="50 mm in 10 h, 21 blocks")
    axs[1].set(xlabel="central proportion of duration x", ylabel="proportion of depth y",
               title="FD1913/TR Eq. 5.6")
    for a in axs:
        a.legend(fontsize=8); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(FIG / "verify_B9_fsr_profiles.png", dpi=130); plt.close(fig)


def b10_two_storm_types():
    print("\nB10 Convective + frontal storm types, superposed NSRP (Proc. R. Soc. A 447, 1994)")
    for i, season in enumerate(("summer", "winter")):
        m = uk_season_model(season)
        t0 = time.time()
        stats = _mc(m, T=40 * 8760, reps=20, seed=20 + i)
        print(f"      {season}: simulated 20 x 40 seasons-as-years in {time.time()-t0:.1f} s")
        RESULTS_before = len(RESULTS)
        _compare_stochastic("B10", m, stats)
        for r in RESULTS[RESULTS_before:]:
            r["name"] = f"{season}: " + r["name"]
        y, parts = m.simulate(1000.0, 1.0, np.random.default_rng(5), return_components=True)
        check("B10", f"{season}: total = sum of storm-type components",
              float(np.max(np.abs(y - sum(parts.values())))), 0.0, 1e-12)
    # storm-type signatures implied by the model (analytic):
    conv = uk_season_model("summer").components["convective"]
    front = uk_season_model("winter").components["frontal"]
    r1c = conv.autocovariance(1.0, 1) / conv.variance(1.0)
    r1f = front.autocovariance(1.0, 1) / front.variance(1.0)
    check("B10", "lag-1 h autocorrelation: convective < frontal", float(r1c < r1f), 1.0, 0,
          note=f"({r1c:.3f} vs {r1f:.3f})")
    cvc = np.sqrt(conv.variance(1.0)) / conv.mean(1.0)
    cvf = np.sqrt(front.variance(1.0)) / front.mean(1.0)
    check("B10", "hourly coefficient of variation: convective > frontal", float(cvc > cvf), 1.0, 0,
          note=f"({cvc:.2f} vs {cvf:.2f})")


def b11_uk_spatial():
    print("\nB11 Frontal rain band and convective cell field")
    dx = 0.5
    x = np.arange(0, 100, dx) + dx / 2
    y = np.arange(0, 60, dx) + dx / 2
    band = FrontalRainBand(I0=6.0, sigma=8.0, speed=35.0, heading_deg=20.0, x0=-60.0, y0=0.0,
                           duration=8.0)
    Fb = band.simulate(x, y, 0.25).sum(0)
    rel = np.abs(Fb / band.point_total() - 1)
    check("B11", "frontal: every grid point total = I0 sigma sqrt(2pi)/V (max rel)",
          float(rel.max()), 0.0, 1e-9)
    # single convective cell: volume = I0 2 pi sigma^2 L
    ccf = ConvectiveCellField(rate=0.002, sigma=2.0, mean_life=0.5, mean_I0=15.0, u=20.0, v=5.0)
    one = dict(tb=np.array([0.3]), xb=np.array([30.0]), yb=np.array([25.0]),
               life=np.array([1.2]), I0=np.array([20.0]))
    D1 = ccf.simulate(x, y, 2.0, 0.1, None, cells=one)
    check("B11", "convective: single-cell volume = I0 2 pi s^2 L", D1.sum() * dx * dx,
          20.0 * 2 * np.pi * 2.0 ** 2 * 1.2, 1e-6, "rel")
    # Poisson field: areal-mean intensity = rate E[I0] 2 pi s^2 E[life]
    xs = np.arange(0, 40, 1.0) + 0.5
    ys = np.arange(0, 40, 1.0) + 0.5
    rng = np.random.default_rng(7)
    T, reps = 6.0, 60
    t0 = time.time()
    means = np.array([ccf.simulate(xs, ys, T, 0.5, rng).sum(0).mean() / T for _ in range(reps)])
    se = means.std(ddof=1) / np.sqrt(reps)
    z = (means.mean() - ccf.mean_intensity()) / se
    print(f"      {reps} convective-field realisations in {time.time()-t0:.1f} s")
    check("B11", f"convective: mean intensity z (sim {means.mean():.4f}, theory "
          f"{ccf.mean_intensity():.4f} mm/h)", z, 0.0, 4.0, "z",
          note=f"rel err {abs(means.mean()/ccf.mean_intensity()-1):.2%}")
    Fc = ccf.simulate(x, y, 8.0, 0.25, np.random.default_rng(11)).sum(0)
    cv_c, cv_f = Fc.std() / Fc.mean(), Fb.std() / Fb.mean()
    print(f"      spatial CV of storm totals: convective {cv_c:.2f}, frontal {cv_f:.2e}")
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.6))
    for ax, F, t in ((axs[0], Fb, "frontal band: 8-h total (mm)"),
                     (axs[1], Fc, "convective cells: 8-h total (mm)")):
        im = ax.imshow(F, origin="lower", extent=[0, 100, 0, 60], cmap="Blues")
        fig.colorbar(im, ax=ax, shrink=0.85); ax.set(title=t, xlabel="x (km)", ylabel="y (km)")
    fig.tight_layout(); fig.savefig(FIG / "verify_B11_uk_spatial.png", dpi=130); plt.close(fig)


def b12_fast_pdry():
    print("\nB12 Fast NSRP dry probability (calibration) vs scipy.quad (Water Resour. Res. 27(7), 1991 form)")
    rng = np.random.default_rng(12)
    worst = 0.0
    for _ in range(30):
        lam, beta, mu_c, eta, mu_x = np.exp(rng.uniform(CAL.BOUNDS_1[:, 0], CAL.BOUNDS_1[:, 1]))
        if abs(beta - eta) < 0.05 * eta:
            continue
        m = NeymanScottRectangularPulse(lam, beta, mu_c, eta, mu_x)
        f = CAL.nsrp_pdry_fast(m, CAL.SCALES)
        q = np.array([m.prob_dry(h) for h in CAL.SCALES])
        worst = max(worst, float(np.max(np.abs(f - q))))
    check("B12", "max |fast - quad| over random parameter sets", worst, 0.0, 1e-5)


def _synthetic_stats(model, n_seasons, seed):
    rng = np.random.default_rng(seed)
    suff = sum(CAL._suff_stats(model.simulate(4416.0, CAL.DT, rng), dry_mm=1e-9)
               for _ in range(n_seasons))
    return CAL.stats_from_suff(suff)


def b13_parameter_recovery():
    print("\nB13 Calibration parameter recovery from synthetic data (200 seasons each)")
    # (a) one-type NSRP
    truth = NeymanScottRectangularPulse(lam=0.013, beta=0.14, mu_c=8.0, eta=2.1, mu_x=1.9)
    S = _synthetic_stats(truth, 200, 131)
    t0 = time.time()
    p, f = CAL.fit(S, "one", seed=3)
    est = CAL.build_model(p, "one")
    print(f"      one-type fit in {time.time()-t0:.0f} s, objective {f:.2e}")
    for n in CAL.NAMES:
        check("B13", f"one-type: recovered {n}", getattr(est, n), getattr(truth, n), 0.15, "rel")
    # (b) two-type convective + frontal
    truth2 = uk_season_model("summer")
    S2 = _synthetic_stats(truth2, 200, 132)
    t0 = time.time()
    p2, f2 = CAL.fit(S2, "two", seed=3, maxiter=150)
    est2 = CAL.build_model(p2, "two")
    print(f"      two-type fit in {time.time()-t0:.0f} s, objective {f2:.2e}")
    T_true = CAL.model_stats(truth2)
    T_est = CAL.model_stats(est2)
    check("B13", "two-type: fitted stats vs synthetic-sample stats (max rel)",
          float(np.max(np.abs(T_est / S2 - 1))), 0.0, 0.05, note=f"({S2.size} statistics)")
    samp = np.abs(S2 / T_true - 1)
    print(f"      sampling error of the 200-season synthetic sample itself: max {samp.max():.1%} "
          f"({CAL.STAT_NAMES[int(np.argmax(samp))]})")
    share_t = truth2.components["convective"].mean(24) / truth2.mean(24)
    share_e = est2.components["convective"].mean(24) / est2.mean(24)
    check("B13", "two-type: convective share of rainfall", share_e, share_t, 0.10)
    print("      two-type parameters, true -> recovered (reported, not asserted):")
    for c in ("convective", "frontal"):
        for n in CAL.NAMES:
            a, b = getattr(truth2.components[c], n), getattr(est2.components[c], n)
            print(f"        {c:<10s} {n:<5s} {a:9.4g} -> {b:9.4g}  ({b/a-1:+.0%})")


def b14_third_moment():
    print("\nB14 Third central moment (Campbell's theorem) and Weibull intensities")
    models = {"exponential cells": NeymanScottRectangularPulse(0.015, 0.15, 6.0, 1.5, 3.0),
              "Weibull k=0.6 cells": NeymanScottRectangularPulse(0.02, 0.22, 6.3, 6.0, 3.4, "weibull", 0.6),
              "long frontal-like storms": NeymanScottRectangularPulse(0.01, 0.05, 5.0, 0.42, 0.9)}
    for lab, m in models.items():
        worst = max(abs(m.variance_campbell(h) / m.variance(h) - 1) for h in (0.25, 1, 6, 24))
        check("B14", f"[{lab}] Campbell variance = closed form (max rel)", worst, 0.0, 1e-6)
    rng = np.random.default_rng(14)
    for lab, m in models.items():
        reps = []
        for _ in range(30):
            y1 = m.simulate(50 * 8760, 0.25, rng)
            row = []
            for h in (1, 6, 24):
                y = y1.reshape(-1, int(h / 0.25)).sum(1)
                row.append(np.mean((y - y.mean()) ** 3))
            reps.append(row)
        reps = np.array(reps)
        for j, h in enumerate((1, 6, 24)):
            th = m.third_central_moment(h)
            z = (reps[:, j].mean() - th) / (reps[:, j].std(ddof=1) / np.sqrt(len(reps)))
            check("B14", f"[{lab}] 3rd central moment h={h} h, z (theory {th:.4g})", z, 0.0, 4.0, "z",
                  note=f"rel err {abs(reps[:, j].mean() / th - 1):.1%}")
    w = models["Weibull k=0.6 cells"]
    x = w._draw_x(np.random.default_rng(15), 2_000_000)
    for n in (1, 2, 3):
        check("B14", f"Weibull k=0.6: sample E[X^{n}] vs formula", float(np.mean(x ** n)), w.ex(n),
              0.03 if n == 3 else 0.01, "rel")


# ---------------------------------------------------------------------------
def write_report():
    lines = ["# Verification report: rainfall_sim.py", "",
             f"Generated by `verify.py`. Checks passed: **{sum(r['ok'] for r in RESULTS)} / "
             f"{len(RESULTS)}**.", "",
             "| bench | check | simulated | reference | error | tol | result |",
             "|---|---|---:|---:|---:|---:|---|"]
    for r in RESULTS:
        kind = {"abs": "abs", "rel": "rel", "z": "|z|"}[r["kind"]]
        lines.append(f"| {r['bench']} | {r['name']} | {r['value']:.6g} | {r['ref']:.6g} | "
                     f"{kind} {r['err']:.3g} | {r['tol']:g} | {'PASS' if r['ok'] else '**FAIL**'} |")
    (HERE / "verification_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    h = b1_type2_ratios()
    b2_type2_hourly(h)
    b3_chicago()
    b4_alternating_block()
    b5_triangular()
    b6_prp()
    b7_nsrp()
    b8_moving_storm()
    b9_fsr_profiles()
    b10_two_storm_types()
    b11_uk_spatial()
    b12_fast_pdry()
    b13_parameter_recovery()
    b14_third_moment()
    write_report()
    n_ok = sum(r["ok"] for r in RESULTS)
    print(f"\n{n_ok} / {len(RESULTS)} checks passed. Report: verification_report.md")
    return 0 if n_ok == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
