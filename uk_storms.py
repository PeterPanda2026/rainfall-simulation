"""
uk_storms.py -- UK storm types: convective (summer) and frontal (winter).

Built on rainfall_sim.py.  Three views of the two storm types:

1. Design profiles (FSR/FEH, as adopted by ReFH)
   * fsr_profile_storm(season="summer")  50% summer profile -> convective storms
   * fsr_profile_storm(season="winter")  75% winter profile -> frontal storms
     Defra/EA (2005), Defra/EA R&D report FD1913/TR, sec. 5.3:
     the proportion y of the storm depth falling in the central proportion x
     of the duration is  y = (1 - a**z) / (1 - a),  z = x**b   (Eq. 5.6)
     with a = 0.060, b = 1.026 (75% winter) and a = 0.100, b = 0.815
     (50% summer)  (Table 5.3).
   * seasonal_correction_factor(): converts an annual-maximum (FEH DDF)
     design depth to a summer or winter depth (FD1913/TR Eq. 5.4-5.5,
     Table 5.2, Appendix G).

2. Stochastic point rainfall with two storm types
   * SuperposedNSRP: independent Neyman-Scott rectangular pulse processes,
     one per storm type, added together (Proc. R. Soc. A 447, 1994).  Moments add
     and dry probabilities multiply, so the closed-form results of
     rainfall_sim.NeymanScottRectangularPulse carry over.
   * uk_convective_nsrp(), uk_frontal_nsrp(), uk_season_model(): illustrative
     parameter sets (short intense cells vs long, widespread low-intensity
     storms).  They are NOT fitted to a UK gauge; refit before design use.

3. Space-time fields
   * FrontalRainBand: a long rain band with Gaussian cross-section sweeping
     across the domain (uniform totals along the front).
   * ConvectiveCellField: Poisson births of small, short-lived, intense
     Gaussian cells drifting with the steering wind (patchy totals).
   Both integrate the moving Gaussians over each time step exactly (erf).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.special import erf

from rainfall_sim import Hyetograph, NeymanScottRectangularPulse, _n_steps

__all__ = [
    "FSR_PROFILE_PARAMS", "fsr_profile_fraction", "fsr_profile_storm",
    "SCF_PARAMS", "seasonal_correction_factor",
    "SuperposedNSRP", "uk_convective_nsrp", "uk_frontal_nsrp", "uk_season_model",
    "FrontalRainBand", "ConvectiveCellField",
]

# ============================================================================
# 1. FSR/FEH design profiles
# ============================================================================
# FD1913/TR (2005), Table 5.3
FSR_PROFILE_PARAMS = {
    "winter": {"a": 0.060, "b": 1.026, "label": "75% winter profile (frontal)"},
    "summer": {"a": 0.100, "b": 0.815, "label": "50% summer profile (convective)"},
}


def fsr_profile_fraction(x, season: str):
    """Proportion of storm depth in the central proportion x of the duration (Eq. 5.6)."""
    p = FSR_PROFILE_PARAMS[season]
    x = np.clip(np.asarray(x, float), 0.0, 1.0)
    z = x ** p["b"]
    return (1.0 - p["a"] ** z) / (1.0 - p["a"])


def fsr_profile_storm(total: float, duration: float, dt: float, season: str = "winter") -> Hyetograph:
    """Symmetric single-peaked FSR/FEH design storm, exact block integration.

    The mass curve is M(tc +/- s) = total * (1/2 +/- y(2 s / D) / 2), centred
    at tc = D/2.  Integrating the mass curve over each block keeps the block
    depths finite even though the summer profile (b < 1) has an unbounded
    instantaneous peak intensity (FD1913/TR notes the formula gives
    "unrealistically large" peak values for the summer profile).  Use an odd
    number of blocks so that one block is centred on the peak, as in FSR
    practice.
    """
    n = _n_steps(duration, dt)
    t = np.arange(n + 1) * dt
    tc = duration / 2.0
    m = 0.5 + np.sign(t - tc) * 0.5 * fsr_profile_fraction(2.0 * np.abs(t - tc) / duration, season)
    h = Hyetograph(dt, total * np.diff(m), FSR_PROFILE_PARAMS[season]["label"])
    return h


# FD1913/TR (2005), Table 5.2.  Summer: lambda = alpha*SAAR + beta.
# Winter: lambda = (1 - exp(-phi*SAAR))**psi  (Eq. G.3).  Durations in hours.
SCF_PARAMS = {
    "summer": {1.0: (-8.03e-5, 1.04), 2.0: (-6.87e-5, 1.03), 6.0: (-4.93e-5, 1.02),
               24.0: (-10.26e-5, 1.05)},
    "winter": {1.0: (0.0004, 0.4000), 2.0: (0.0006, 0.4454), 6.0: (0.0009, 0.4672),
               24.0: (0.0011, 0.5333)},
}


def seasonal_correction_factor(season: str, duration_h: float, saar_mm: float) -> float:
    """Seasonal correction factor lambda_d (FD1913/TR Eq. 5.4-5.5).

    Seasonal design depth = lambda_d * annual-maximum (FEH DDF) design depth.
    Between the tabulated durations (1, 2, 6, 24 h) lambda is interpolated
    linearly in log-duration; outside them the nearest value is used, as the
    report recommends for durations longer than 1 day.
    """
    tab = SCF_PARAMS[season]
    durs = np.array(sorted(tab))
    vals = []
    for d in durs:
        p1, p2 = tab[d]
        if season == "summer":
            vals.append(p1 * saar_mm + p2)
        else:
            vals.append((1.0 - np.exp(-p1 * saar_mm)) ** p2)
    d = float(np.clip(duration_h, durs[0], durs[-1]))
    return float(np.interp(np.log(d), np.log(durs), vals))


# ============================================================================
# 2. Two storm types in one stochastic model
# ============================================================================
@dataclass
class SuperposedNSRP:
    """Sum of independent NSRP processes, one per storm type (Proc. R. Soc. A 447, 1994)."""

    components: dict  # name -> NeymanScottRectangularPulse

    def simulate(self, T: float, dt: float, rng: np.random.Generator, return_components=False):
        parts = {k: m.simulate(T, dt, rng) for k, m in self.components.items()}
        total = sum(parts.values())
        return (total, parts) if return_components else total

    def mean(self, h):
        return sum(m.mean(h) for m in self.components.values())

    def variance(self, h):
        return sum(m.variance(h) for m in self.components.values())

    def autocovariance(self, h, lag: int):
        return sum(m.autocovariance(h, lag) for m in self.components.values())

    def prob_dry(self, h):
        return float(np.prod([m.prob_dry(h) for m in self.components.values()]))


def uk_convective_nsrp(scale: float = 1.0) -> NeymanScottRectangularPulse:
    """Convective storm type (illustrative): few, short (~25 min), intense (~10 mm/h)
    cells clustered within ~2 h.  ``scale`` multiplies the storm arrival rate."""
    return NeymanScottRectangularPulse(lam=0.006 * scale, beta=0.6, mu_c=3.0, eta=2.5, mu_x=10.0)


def uk_frontal_nsrp(scale: float = 1.0) -> NeymanScottRectangularPulse:
    """Frontal storm type (illustrative): long storms (cells spread over ~12 h),
    many cells (~12), moderate duration (~75 min), low intensity (~1.2 mm/h)."""
    return NeymanScottRectangularPulse(lam=0.005 * scale, beta=0.08, mu_c=12.0, eta=0.8, mu_x=1.2)


def uk_season_model(season: str) -> SuperposedNSRP:
    """Illustrative UK season mixtures: summer (May-Oct) is convective-dominated,
    winter (Nov-Apr) frontal-dominated.  Not fitted; for demonstration."""
    if season == "summer":
        return SuperposedNSRP({"convective": uk_convective_nsrp(1.0), "frontal": uk_frontal_nsrp(0.5)})
    if season == "winter":
        return SuperposedNSRP({"convective": uk_convective_nsrp(0.15), "frontal": uk_frontal_nsrp(1.2)})
    raise ValueError("season must be 'summer' or 'winter'")


# ============================================================================
# 3. Space-time fields
# ============================================================================
SQ2 = np.sqrt(2.0)


def _gauss_track_integral(along, perp2, sigma, speed, t1, t2):
    """int_{t1}^{t2} exp(-(perp2 + (along - speed t)^2) / (2 sigma^2)) dt (exact)."""
    if speed == 0.0:
        return np.exp(-(perp2 + along ** 2) / (2 * sigma ** 2)) * (t2 - t1)
    return (np.exp(-perp2 / (2 * sigma ** 2)) * sigma * np.sqrt(np.pi / 2) / speed
            * (erf((along - speed * t1) / (SQ2 * sigma)) - erf((along - speed * t2) / (SQ2 * sigma))))


@dataclass
class FrontalRainBand:
    """Straight rain band (front) with Gaussian cross-section, moving at
    ``speed`` in direction ``heading_deg`` (0 = +x, 90 = +y).

    I(x, y, t) = I0 exp(-n^2 / (2 sigma^2)),  n = (r - r0) . e - speed * t,
    for 0 <= t <= duration; the front passes r0 at t = 0.
    """

    I0: float
    sigma: float
    speed: float
    heading_deg: float
    x0: float
    y0: float
    duration: float

    def simulate(self, x, y, dt):
        nt = _n_steps(self.duration, dt)
        X, Y = np.meshgrid(x, y)
        th = np.deg2rad(self.heading_deg)
        n0 = (X - self.x0) * np.cos(th) + (Y - self.y0) * np.sin(th)
        out = np.empty((nt, *X.shape))
        for k in range(nt):
            out[k] = self.I0 * _gauss_track_integral(n0, 0.0, self.sigma, self.speed, k * dt, (k + 1) * dt)
        return out

    def point_total(self):
        """Storm total at any point the whole band passes: I0 sigma sqrt(2 pi) / speed."""
        return self.I0 * self.sigma * np.sqrt(2 * np.pi) / self.speed


@dataclass
class ConvectiveCellField:
    """Space-time Poisson field of convective cells.

    Cells are born at rate ``rate`` per km^2 per hour, live for an exponential
    time (mean ``mean_life`` h), have a Gaussian footprint (``sigma`` km) and an
    exponential peak intensity (mean ``mean_I0`` mm/h), and drift with the
    steering wind (u, v) km/h.  The expected intensity at any point is
        E[I] = rate * mean_I0 * 2 pi sigma^2 * mean_life.
    """

    rate: float
    sigma: float
    mean_life: float
    mean_I0: float
    u: float = 0.0
    v: float = 0.0

    def mean_intensity(self) -> float:
        return self.rate * self.mean_I0 * 2 * np.pi * self.sigma ** 2 * self.mean_life

    def sample_cells(self, x, y, T, rng):
        """Cells that can affect the grid during [0, T] (births before 0 included)."""
        warm = 15.0 * self.mean_life
        pad = 6.0 * self.sigma
        xmin = x.min() - pad - max(self.u, 0) * (T + warm)
        xmax = x.max() + pad - min(self.u, 0) * (T + warm)
        ymin = y.min() - pad - max(self.v, 0) * (T + warm)
        ymax = y.max() + pad - min(self.v, 0) * (T + warm)
        area = (xmax - xmin) * (ymax - ymin)
        n = rng.poisson(self.rate * area * (T + warm))
        return dict(tb=rng.uniform(-warm, T, n), xb=rng.uniform(xmin, xmax, n),
                    yb=rng.uniform(ymin, ymax, n), life=rng.exponential(self.mean_life, n),
                    I0=rng.exponential(self.mean_I0, n))

    def simulate(self, x, y, T, dt, rng, cells=None):
        nt = _n_steps(T, dt)
        cells = self.sample_cells(x, y, T, rng) if cells is None else cells
        dxg = x[1] - x[0]
        dyg = y[1] - y[0]
        out = np.zeros((nt, y.size, x.size))
        w = np.hypot(self.u, self.v)
        ex, ey = (self.u / w, self.v / w) if w > 0 else (1.0, 0.0)
        reach = 6.0 * self.sigma
        for tb, xb, yb, L, I0 in zip(cells["tb"], cells["xb"], cells["yb"], cells["life"], cells["I0"]):
            td = tb + L
            if td <= 0 or tb >= T:
                continue
            k0 = max(int(np.floor(max(tb, 0) / dt)), 0)
            k1 = min(int(np.ceil(min(td, T) / dt)), nt)
            # bounding box of the cell path while alive, plus 6 sigma
            xs = (xb, xb + self.u * L)
            ys = (yb, yb + self.v * L)
            ix0 = max(int((min(xs) - reach - x[0]) / dxg), 0)
            ix1 = min(int((max(xs) + reach - x[0]) / dxg) + 2, x.size)
            iy0 = max(int((min(ys) - reach - y[0]) / dyg), 0)
            iy1 = min(int((max(ys) + reach - y[0]) / dyg) + 2, y.size)
            if ix0 >= ix1 or iy0 >= iy1:
                continue
            X, Y = np.meshgrid(x[ix0:ix1] - xb, y[iy0:iy1] - yb)
            along = X * ex + Y * ey
            perp2 = X ** 2 + Y ** 2 - along ** 2
            for k in range(k0, k1):
                t1 = max(k * dt, tb) - tb
                t2 = min((k + 1) * dt, td) - tb
                if t2 > t1:
                    out[k, iy0:iy1, ix0:ix1] += I0 * _gauss_track_integral(
                        along, np.maximum(perp2, 0.0), self.sigma, w, t1, t2)
        return out


# ============================================================================
# Calibrated parameters (written by calibrate.py)
# ============================================================================
def load_calibrated_season_model(season: str, kind: str = "two",
                                 path: str | None = None):
    """Season model with parameters calibrated by calibrate.py (Cosford gauge,
    2005-2024 by default).  kind = "two" (convective + frontal) or "one"."""
    import json
    from pathlib import Path
    p = Path(path) if path else Path(__file__).resolve().parent / "calibration" / "calibrated_parameters.json"
    rep = json.loads(p.read_text(encoding="utf-8"))
    pars = rep["seasons"][season][f"{kind}_type"]["parameters"]
    comps = {k: NeymanScottRectangularPulse(**v) for k, v in pars.items()}
    return SuperposedNSRP(comps) if kind == "two" else comps["single"]
