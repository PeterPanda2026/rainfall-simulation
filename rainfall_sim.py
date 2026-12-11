"""
rainfall_sim.py -- rainfall simulation for several rainfall patterns.

Three families of patterns are provided:

1. Deterministic design storms (hyetographs)
   * uniform                     -- constant intensity
   * triangular                  -- triangular hyetograph (ASCE, 1980)
   * alternating block           -- Applied Hydrology (1988), sec. 14.4
   * Chicago storm               -- Chicago storm method (ASCE, 1957), any peak position r
                                    (r < 0.5 advanced, 0.5 central, > 0.5 delayed)
   * nested-ratio storm          -- NRCS "centrally nested" 24-h distribution
                                    built from duration ratios (NEH 630 ch. 4);
                                    the published Type II ratios are built in
   * double-peak storm           -- two triangular bursts (multi-peak pattern)

2. Stochastic point-rainfall time series
   * Poisson rectangular pulse model (PRP)        -- Proc. R. Soc. A 410 (1987)
   * Neyman-Scott rectangular pulse model (NSRP)  -- Proc. R. Soc. A 410 (1987),
                                                    J. Hydrol. 175 (1996)
   Each model has closed-form expressions for the mean, variance,
   autocovariance and probability of a dry interval, which the benchmarks use.

3. Space-time rainfall
   * moving Gaussian storm cell on a 2-D grid (advecting storm)

Units are up to the caller but must be consistent.  The examples use mm and
hours for the stochastic and spatial models; IDF models use whatever units
their coefficients were fitted in.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import integrate

__all__ = [
    "Hyetograph", "PowerSumIDF", "ShiftedPowerIDF",
    "uniform_storm", "triangular_storm", "alternating_block_storm",
    "chicago_storm", "chicago_intensity", "nested_ratio_storm", "double_peak_storm",
    "TYPE_II_DURATION_RATIOS", "TYPE_II_HOURLY_MASS_CURVE",
    "PoissonRectangularPulse", "NeymanScottRectangularPulse",
    "MovingGaussianStorm", "max_window_depth",
]


# ============================================================================
# Hyetograph container
# ============================================================================
@dataclass
class Hyetograph:
    """Rainfall depths in consecutive intervals of length ``dt``."""

    dt: float
    depth: np.ndarray
    name: str = ""

    def __post_init__(self):
        self.depth = np.asarray(self.depth, dtype=float)

    @property
    def n(self) -> int:
        return self.depth.size

    @property
    def duration(self) -> float:
        return self.n * self.dt

    @property
    def t_start(self) -> np.ndarray:
        return np.arange(self.n) * self.dt

    @property
    def t_edges(self) -> np.ndarray:
        return np.arange(self.n + 1) * self.dt

    @property
    def intensity(self) -> np.ndarray:
        return self.depth / self.dt

    @property
    def cumulative(self) -> np.ndarray:
        """Cumulative depth at the interval edges (length n + 1)."""
        return np.concatenate([[0.0], np.cumsum(self.depth)])

    @property
    def total(self) -> float:
        return float(self.depth.sum())

    def max_window_depth(self, k: int) -> float:
        """Largest depth falling in any k consecutive intervals."""
        return max_window_depth(self.depth, k)


def max_window_depth(depth: np.ndarray, k: int) -> float:
    """Largest running sum of ``k`` consecutive values (sliding window)."""
    depth = np.asarray(depth, dtype=float)
    if k <= 0:
        return 0.0
    if k >= depth.size:
        return float(depth.sum())
    c = np.concatenate([[0.0], np.cumsum(depth)])
    return float(np.max(c[k:] - c[:-k]))


# ============================================================================
# IDF relations
# ============================================================================
@dataclass
class PowerSumIDF:
    """IDF relation i = c / (t**e + f)  (power-sum form, Applied Hydrology 1988)."""

    c: float
    e: float
    f: float

    def intensity(self, t):
        t = np.asarray(t, dtype=float)
        return self.c / (t ** self.e + self.f)

    def depth(self, t):
        """Depth over duration t (in the time unit of i times the unit of t)."""
        t = np.asarray(t, dtype=float)
        return t * self.intensity(t)

    def depth_rate(self, t):
        """dP/dt -- the Chicago-storm intensity kernel."""
        t = np.asarray(t, dtype=float)
        den = t ** self.e + self.f
        return self.c * (den - self.e * t ** self.e) / den ** 2


@dataclass
class ShiftedPowerIDF:
    """IDF relation i = a / (t + b)**n  (Chicago storm method form, ASCE 1957)."""

    a: float
    b: float
    n: float

    def intensity(self, t):
        t = np.asarray(t, dtype=float)
        return self.a / (t + self.b) ** self.n

    def depth(self, t):
        t = np.asarray(t, dtype=float)
        return t * self.intensity(t)

    def depth_rate(self, t):
        # Chicago storm method (ASCE, 1957): i = a[(1-n) t + b] / (t + b)^(1+n)
        t = np.asarray(t, dtype=float)
        return self.a * ((1.0 - self.n) * t + self.b) / (t + self.b) ** (1.0 + self.n)


# ============================================================================
# Deterministic design storms
# ============================================================================
def _n_steps(duration: float, dt: float) -> int:
    n = int(round(duration / dt))
    if n < 1 or abs(n * dt - duration) > 1e-9 * max(1.0, duration):
        raise ValueError("duration must be a positive integer multiple of dt")
    return n


def uniform_storm(total: float, duration: float, dt: float) -> Hyetograph:
    n = _n_steps(duration, dt)
    return Hyetograph(dt, np.full(n, total / n), "uniform")


def triangular_storm(total: float, duration: float, dt: float, r: float = 0.375) -> Hyetograph:
    """triangular hyetograph (ASCE, 1980).

    Peak intensity h = 2 P / Td occurs at t_a = r Td (r = storm advancement
    coefficient).  Interval depths are the exact integral of the triangle.
    """
    if not 0.0 <= r <= 1.0:
        raise ValueError("r must be in [0, 1]")
    n = _n_steps(duration, dt)
    ta = r * duration
    tb = duration - ta

    def mass(t):
        # rising limb holds r*P, falling limb (1-r)*P; both quadratic in time
        t = np.clip(t, 0.0, duration)
        rising = r * total * (np.minimum(t, ta) / ta) ** 2 if ta > 0 else np.zeros_like(t)
        falling = ((1.0 - r) * total * (1.0 - (1.0 - np.clip(t - ta, 0.0, tb) / tb) ** 2)
                   if tb > 0 else np.zeros_like(t))
        return rising + falling

    edges = np.arange(n + 1) * dt
    return Hyetograph(dt, np.diff(mass(edges)), f"triangular r={r:g}")


def _place_alternating(sorted_desc: np.ndarray, n: int, peak_index: int) -> np.ndarray:
    """Place blocks: largest at peak_index, then alternately right / left."""
    out = np.zeros(n)
    left, right = peak_index - 1, peak_index + 1
    out[peak_index] = sorted_desc[0]
    go_right = True
    for v in sorted_desc[1:]:
        if (go_right and right < n) or left < 0:
            out[right] = v
            right += 1
        else:
            out[left] = v
            left -= 1
        go_right = not go_right
    return out


def alternating_block_storm(idf, duration: float, dt: float, peak_index: int | None = None) -> Hyetograph:
    """Alternating block method (Applied Hydrology 1988, sec. 14.4).

    Depths P(k dt) = k dt * i(k dt) are read from the IDF curve, the
    increments are sorted, the largest is put in the centre block and the
    rest alternate to the right and left of it.
    """
    n = _n_steps(duration, dt)
    t = np.arange(1, n + 1) * dt
    cum = idf.depth(t)
    inc = np.diff(np.concatenate([[0.0], cum]))
    if peak_index is None:
        peak_index = n // 2  # middle block (for even n, the first block after the midpoint)
    return Hyetograph(dt, _place_alternating(np.sort(inc)[::-1], n, peak_index), "alternating block")


def chicago_intensity(idf, tau, duration: float, r: float = 0.5):
    """Instantaneous Chicago-storm intensity at time tau from storm start.

    Chicago storm method (ASCE, 1957): before the peak i(t_b) = P'(t_b / r), after the
    peak i(t_a) = P'(t_a / (1 - r)), where P(t) = t i(t) is the IDF depth and
    t_b, t_a are times measured from the peak.
    """
    tau = np.asarray(tau, dtype=float)
    tp = r * duration
    out = np.zeros_like(tau)
    before = tau < tp
    if r > 0:
        out[before] = idf.depth_rate((tp - tau[before]) / r)
    if r < 1:
        out[~before] = idf.depth_rate((tau[~before] - tp) / (1.0 - r))
    return out


def chicago_storm(idf, duration: float, dt: float, r: float = 0.5) -> Hyetograph:
    """Chicago storm (ASCE 1957), interval depths integrated exactly.

    The cumulative mass curve has the closed form
        M(t) = r [P(Td) - P((tp - t)/r)]                 t <= tp
        M(t) = r P(Td) + (1 - r) P((t - tp)/(1 - r))      t >= tp
    so any window of width w containing the peak in the ratio r : (1 - r)
    receives exactly the IDF depth P(w).
    """
    if not 0.0 <= r <= 1.0:
        raise ValueError("r must be in [0, 1]")
    n = _n_steps(duration, dt)
    tp = r * duration
    t = np.arange(n + 1) * dt
    m = np.empty_like(t)
    pre = t <= tp
    if r > 0:
        m[pre] = r * (idf.depth(duration) - idf.depth((tp - t[pre]) / r))
    else:
        m[pre] = 0.0
    if r < 1:
        m[~pre] = r * idf.depth(duration) + (1.0 - r) * idf.depth((t[~pre] - tp) / (1.0 - r))
    return Hyetograph(dt, np.diff(m), f"Chicago r={r:g}")


# ---------------------------------------------------------------------------
# NRCS nested (Type II) storm
# ---------------------------------------------------------------------------
# USDA-NRCS (2019) National Engineering Handbook Part 630, chapter 4,
# Figure 4-31: ratios of maximum rainfall for each duration to the 24-hour
# rainfall embedded in the Type II distribution. Durations are in hours.
TYPE_II_DURATION_RATIOS = {
    5 / 60: 0.114, 10 / 60: 0.201, 15 / 60: 0.270, 30 / 60: 0.380,
    1.0: 0.454, 2.0: 0.538, 3.0: 0.595, 6.0: 0.707, 12.0: 0.841, 24.0: 1.000,
}

# NEH 630 ch. 4, Figure 4-36, column 6: the Type II cumulative ratio P(t)/P24
# at whole hours t = 0..24.
TYPE_II_HOURLY_MASS_CURVE = np.array([
    0.000, 0.011, 0.022, 0.035, 0.048, 0.063, 0.080, 0.099, 0.120, 0.147,
    0.181, 0.235, 0.663, 0.772, 0.820, 0.854, 0.880, 0.902, 0.921, 0.938,
    0.952, 0.965, 0.977, 0.989, 1.000,
])


def _ratio_curve(durations: np.ndarray, ratios: np.ndarray):
    """Ratio R(d), piecewise linear in duration through (0, 0) and the given points.

    Piecewise-linear R gives a piecewise-constant intensity between nested
    durations.  If R is concave (slopes decreasing), intensity never rises
    away from the peak, so the centred window of each duration really is the
    maximum window, which is the NRCS nesting requirement.  (Log-linear
    interpolation breaks this at the table points.)
    """
    d = np.concatenate([[0.0], np.asarray(durations, float)])
    rr = np.concatenate([[0.0], np.asarray(ratios, float)])
    o = np.argsort(d)
    d, rr = d[o], rr[o]
    if np.any(np.diff(rr) < 0):
        raise ValueError("ratios must increase with duration")
    slopes = np.diff(rr) / np.diff(d)
    if np.any(np.diff(slopes) > 1e-12):
        import warnings
        warnings.warn("duration ratios are not concave: maximum-duration windows may "
                      "not be the centred ones", stacklevel=3)

    def R(x):
        return np.interp(np.asarray(x, float), d, rr)

    return R


def nested_ratio_storm(total: float, dt: float, duration: float = 24.0,
                       ratios: dict | None = None) -> Hyetograph:
    """Centrally nested storm built from duration ratios (NRCS NEH 630 ch. 4).

    The NRCS principle: the maximum rainfall of every duration d <= storm
    duration occurs in one storm and is centrally nested, so the window of
    width d centred on the peak holds R(d) * total.  The mass curve is
        M(tc +/- d/2) = total * (1/2 +/- R(d)/2).
    By default the published Type II ratios are used.
    """
    ratios = TYPE_II_DURATION_RATIOS if ratios is None else ratios
    d = np.array(list(ratios.keys()), float)
    rr = np.array(list(ratios.values()), float)
    if abs(d.max() - duration) > 1e-9 or abs(rr[np.argmax(d)] - 1.0) > 1e-9:
        raise ValueError("the longest ratio duration must equal the storm duration with ratio 1")
    R = _ratio_curve(d, rr)
    n = _n_steps(duration, dt)
    t = np.arange(n + 1) * dt
    tc = duration / 2.0
    m = 0.5 + np.sign(t - tc) * 0.5 * R(2.0 * np.abs(t - tc))
    return Hyetograph(dt, total * np.diff(m), "NRCS nested (Type II ratios)")


def double_peak_storm(total: float, duration: float, dt: float,
                      peaks=(0.3, 0.7), widths=(0.3, 0.3), split: float = 0.6) -> Hyetograph:
    """Two triangular bursts (fraction ``split`` of rain in the first one).

    peaks and widths are fractions of the storm duration.  Each burst is a
    symmetric triangle of base widths[k]*duration centred at peaks[k]*duration.
    """
    n = _n_steps(duration, dt)
    t = np.arange(n + 1) * dt
    m = np.zeros_like(t)
    for frac, pk, w in ((split, peaks[0], widths[0]), (1 - split, peaks[1], widths[1])):
        a, b = (pk - w / 2) * duration, (pk + w / 2) * duration
        if a < 0 or b > duration:
            raise ValueError("burst does not fit inside the storm")
        s = np.clip((t - a) / (b - a), 0.0, 1.0)
        m += frac * total * np.where(s <= 0.5, 2 * s ** 2, 1 - 2 * (1 - s) ** 2)
    return Hyetograph(dt, np.diff(m), "double peak")


# ============================================================================
# Stochastic point-process models
# ============================================================================
def _aggregate_pulses(start, end, x, T, dt):
    """Exact depth of rectangular pulses (start, end, intensity) in bins of dt on [0, T]."""
    n = _n_steps(T, dt)
    s = np.clip(start, 0.0, T)
    e = np.clip(end, 0.0, T)
    keep = e > s
    s, e, x = s[keep], e[keep], x[keep]
    i0 = np.minimum((s / dt).astype(np.int64), n - 1)
    i1 = np.minimum((e / dt).astype(np.int64), n)          # may equal n when e == T
    out = np.zeros(n + 1)
    same = i0 == i1
    np.add.at(out, i0[same], x[same] * (e[same] - s[same]))
    d = ~same
    i0d, i1d, sd, ed, xd = i0[d], i1[d], s[d], e[d], x[d]
    np.add.at(out, i0d, xd * ((i0d + 1) * dt - sd))         # partial first bin
    np.add.at(out, i1d, xd * (ed - i1d * dt))               # partial last bin
    full = np.zeros(n + 2)                                  # bins i0+1 .. i1-1 fully wet
    np.add.at(full, i0d + 1, xd * dt)
    np.add.at(full, i1d, -xd * dt)
    out += np.cumsum(full)[: n + 1]
    return out[:n]


@dataclass
class PoissonRectangularPulse:
    """Poisson rectangular pulse model (Proc. R. Soc. A 410, 1987).

    Storms arrive as a Poisson process (rate lam); each is a rectangular pulse
    with exponential duration (mean 1/eta) and exponential intensity (mean mu_x).
    """

    lam: float
    eta: float
    mu_x: float

    def simulate(self, T: float, dt: float, rng: np.random.Generator) -> np.ndarray:
        warm = 30.0 / self.eta
        k = rng.poisson(self.lam * (T + warm))
        start = rng.uniform(-warm, T, k)
        dur = rng.exponential(1.0 / self.eta, k)
        x = rng.exponential(self.mu_x, k)
        return _aggregate_pulses(start, start + dur, x, T, dt)

    # --- analytical properties of the depth in an interval of length h ---
    def mean(self, h):
        return self.lam * self.mu_x * h / self.eta

    def variance(self, h):
        ex2 = 2 * self.mu_x ** 2
        a = self.eta * h
        return 2 * self.lam * ex2 * (a - 1 + np.exp(-a)) / self.eta ** 3

    def autocovariance(self, h, lag: int):
        if lag == 0:
            return self.variance(h)
        ex2 = 2 * self.mu_x ** 2
        return (self.lam * ex2 * (1 - np.exp(-self.eta * h)) ** 2
                * np.exp(-self.eta * (lag - 1) * h) / self.eta ** 3)

    def prob_dry(self, h):
        return np.exp(-self.lam * (h + 1.0 / self.eta))


from functools import lru_cache


@lru_cache(maxsize=8)
def _quad_nodes(nq):
    gx, gw = np.polynomial.legendre.leggauss(nq)
    lx, lw = np.polynomial.laguerre.laggauss(nq)
    return gx, gw, lx, lw


@dataclass
class NeymanScottRectangularPulse:
    """Neyman-Scott rectangular pulse model (Proc. R. Soc. A 410, 1987;
    J. Hydrol. 175, 1996), single site.

    lam     : storm origin arrival rate
    beta    : 1/mean waiting time from storm origin to cell origin (exponential)
    mu_c    : mean number of cells per storm (Poisson)
    eta     : 1/mean cell duration (exponential)
    mu_x    : mean cell intensity
    x_dist  : cell-intensity distribution, "exp" (default) or "weibull"
    x_shape : Weibull shape k (k = 1 is exponential; k < 1 gives a heavier tail)

    The second-order formulas depend on the intensity distribution only
    through E[X^2]; the third moment (third_central_moment) also uses E[X^3].
    """

    lam: float
    beta: float
    mu_c: float
    eta: float
    mu_x: float
    x_dist: str = "exp"
    x_shape: float = 1.0

    def ex(self, n: int) -> float:
        """Raw moment E[X^n] of the cell intensity."""
        from scipy.special import gamma as G
        if self.x_dist == "exp":
            return float(G(n + 1)) * self.mu_x ** n
        if self.x_dist == "weibull":
            k = self.x_shape
            return self.mu_x ** n * float(G(1 + n / k) / G(1 + 1 / k) ** n)
        raise ValueError(f"unknown x_dist {self.x_dist!r}")

    def _draw_x(self, rng, n):
        if self.x_dist == "exp":
            return rng.exponential(self.mu_x, n)
        from scipy.special import gamma as G
        k = self.x_shape
        return rng.weibull(k, n) * self.mu_x / float(G(1 + 1 / k))

    def simulate(self, T: float, dt: float, rng: np.random.Generator) -> np.ndarray:
        warm = 30.0 / self.beta + 30.0 / self.eta
        ns = rng.poisson(self.lam * (T + warm))
        origin = rng.uniform(-warm, T, ns)
        nc = rng.poisson(self.mu_c, ns)
        cell_origin = np.repeat(origin, nc) + rng.exponential(1.0 / self.beta, nc.sum())
        dur = rng.exponential(1.0 / self.eta, cell_origin.size)
        x = self._draw_x(rng, cell_origin.size)
        return _aggregate_pulses(cell_origin, cell_origin + dur, x, T, dt)

    def _K(self):
        b, e = self.beta, self.eta
        return self.lam * self.mu_c ** 2 * self.mu_x ** 2 * b ** 2 / (2 * (b ** 2 - e ** 2))

    def mean(self, h):
        return self.lam * self.mu_c * self.mu_x * h / self.eta

    def variance(self, h):
        b, e = self.beta, self.eta
        ex2 = self.ex(2)
        A = (e * h - 1 + np.exp(-e * h)) / e ** 3
        B = (b * h - 1 + np.exp(-b * h)) / b ** 3
        return 2 * self.lam * self.mu_c * ex2 * A + 2 * self._K() * (A - B)

    # ------------------------------------------------------------------
    # Higher moments via Campbell's theorem for a Poisson cluster process:
    # the n-th cumulant of the depth Y in [0, h] is lam * int E[W(u)^n] du,
    # where W(u) is the depth a storm with origin u puts into [0, h].
    # With Poisson(mu_c) cells, V = X * L (L = cell overlap with [0, h]):
    #   E[W^2] = mu_c E[V^2] + mu_c^2 E[V]^2
    #   E[W^3] = mu_c E[V^3] + 3 mu_c^2 E[V^2] E[V] + mu_c^3 E[V]^3
    # and E[V^n | u] = E[X^n] m_n(u), m_n(u) = E[L^n | storm at u].
    # For a cell starting at s with exponential duration (rate eta):
    #   E[L^n | s] = G_n(h - s)              0 <= s < h
    #              = exp(eta s) G_n(h)       s < 0   (memoryless duration)
    #   G_n(a) = n! P(n, eta a) / eta^n      (P = regularised lower gamma)
    # ------------------------------------------------------------------
    def _campbell_cumulant(self, h: float, order: int, nq: int = 24):
        from scipy.special import gammainc
        b, e, mc, lam = self.beta, self.eta, self.mu_c, self.lam
        gx, gw, lx, lw = _quad_nodes(nq)
        fact = {1: 1.0, 2: 2.0, 3: 6.0}

        def Gn(n, a):
            return fact[n] * gammainc(n, e * np.asarray(a)) / e ** n

        def leg(a, c):
            return a + 0.5 * (c - a) * (gx + 1), 0.5 * (c - a) * gw

        def J(n):  # int_0^h beta e^{-beta s} G_n(h - s) ds
            s, w = leg(0.0, h)
            return float(np.sum(w * b * np.exp(-b * s) * Gn(n, h - s)))

        Jn = {n: J(n) for n in (1, 2, 3)}

        def m_before(n, u):  # storm origin u < 0
            return Gn(n, h) * b * (np.exp(b * u) - np.exp(e * u)) / (e - b) + np.exp(b * u) * Jn[n]

        def m_inside(n, u):  # 0 <= u < h, inner quadrature over s in [u, h]
            u = np.atleast_1d(u)[:, None]
            s = u + 0.5 * (h - u) * (gx + 1)
            w = 0.5 * (h - u) * gw
            return np.sum(w * b * np.exp(-b * (s - u)) * Gn(n, h - s), axis=1)

        def EW(m):  # E[W^order] from m_n
            if order == 2:
                return mc * self.ex(2) * m[2] + mc ** 2 * self.mu_x ** 2 * m[1] ** 2
            return (mc * self.ex(3) * m[3] + 3 * mc ** 2 * self.ex(2) * self.mu_x * m[2] * m[1]
                    + mc ** 3 * self.mu_x ** 3 * m[1] ** 3)

        # u < 0: Legendre on [-L1, 0] (fast scale) + Laguerre tail (slow scale)
        kf, ks = max(b, e), min(b, e)
        L1 = 10.0 / kf
        u1, w1 = leg(-L1, 0.0)
        u2 = -L1 - lx / ks
        w2 = lw * np.exp(lx) / ks
        ub = np.concatenate([u1, u2]); wb = np.concatenate([w1, w2])
        mb = {n: m_before(n, ub) for n in (1, 2, 3)}
        part1 = np.sum(wb * EW(mb))
        # 0 <= u < h, split where the inner integrand changes on the 1/beta scale
        L2 = min(h, 10.0 / b)
        part2 = 0.0
        for a, c in ((0.0, h - L2), (h - L2, h)):
            if c > a:
                ui, wi = leg(a, c)
                mi = {n: m_inside(n, ui) for n in (1, 2, 3)}
                part2 += np.sum(wi * EW(mi))
        return lam * (part1 + part2)

    def variance_campbell(self, h):
        """Variance from Campbell's theorem (numerical; cross-check of variance())."""
        return self._campbell_cumulant(h, 2)

    def third_central_moment(self, h):
        """E[(Y - E Y)^3] of the depth in an interval of length h."""
        return self._campbell_cumulant(h, 3)

    def skewness(self, h):
        return self.third_central_moment(h) / self.variance(h) ** 1.5

    def autocovariance(self, h, lag: int):
        if lag == 0:
            return self.variance(h)
        b, e = self.beta, self.eta
        ex2 = self.ex(2)
        A = (1 - np.exp(-e * h)) ** 2 * np.exp(-e * (lag - 1) * h) / e ** 3
        B = (1 - np.exp(-b * h)) ** 2 * np.exp(-b * (lag - 1) * h) / b ** 3
        return self.lam * self.mu_c * ex2 * A + self._K() * (A - B)

    def prob_dry(self, h):
        """P(no rain in an interval of length h), Water Resour. Res. 27(7) (1991) form:
        exp(-lam * int_{-inf}^{h} [1 - exp(-mu_c q(u))] du), where q(u) is the
        probability that one cell of a storm starting at u overlaps [0, h]."""
        b, e, mc = self.beta, self.eta, self.mu_c

        def q_before(u):  # storm origin u <= 0
            return b * (np.exp(e * u) - np.exp(b * u)) / (b - e) + np.exp(b * u) - np.exp(-b * (h - u))

        def q_inside(u):  # 0 < u <= h
            return 1.0 - np.exp(-b * (h - u))

        i1, _ = integrate.quad(lambda u: 1 - np.exp(-mc * q_before(u)), -np.inf, 0.0, limit=200)
        i2, _ = integrate.quad(lambda u: 1 - np.exp(-mc * q_inside(u)), 0.0, h, limit=200)
        return float(np.exp(-self.lam * (i1 + i2)))


# ============================================================================
# Space-time pattern: moving storm cell
# ============================================================================
@dataclass
class MovingGaussianStorm:
    """Elliptical Gaussian rain cell advected at constant velocity.

    I(x, y, t) = I0 exp(-(x - xc)^2 / (2 sx^2) - (y - yc)^2 / (2 sy^2)),
    xc = x0 + vx t, yc = y0 + vy t, active for 0 <= t <= duration.
    """

    I0: float
    sx: float
    sy: float
    x0: float
    y0: float
    vx: float
    vy: float
    duration: float
    substeps: int = field(default=20)

    def intensity(self, x, y, t):
        xc = self.x0 + self.vx * t
        yc = self.y0 + self.vy * t
        on = (t >= 0) & (t <= self.duration)
        return on * self.I0 * np.exp(-0.5 * ((x - xc) / self.sx) ** 2 - 0.5 * ((y - yc) / self.sy) ** 2)

    def simulate(self, x: np.ndarray, y: np.ndarray, dt: float) -> np.ndarray:
        """Depth on the grid (x, y cell centres) per time step: shape (nt, ny, nx).

        Time integration in each step uses Gauss-Legendre quadrature.
        """
        nt = _n_steps(self.duration, dt)
        X, Y = np.meshgrid(x, y)
        gx, gw = np.polynomial.legendre.leggauss(self.substeps)
        out = np.zeros((nt, *X.shape))
        for k in range(nt):
            for xi, wi in zip(gx, gw):
                t = k * dt + 0.5 * dt * (xi + 1.0)
                out[k] += 0.5 * dt * wi * self.intensity(X, Y, t)
        return out

    def total_volume(self) -> float:
        """Analytic volume on the infinite plane: I0 * 2 pi sx sy * duration."""
        return self.I0 * 2 * np.pi * self.sx * self.sy * self.duration

    def point_depth_on_track(self, y: float | None = None) -> float:
        """Analytic storm-total depth at a point passed by the whole cell
        (vy = 0, far from the track ends):
        I0 * sx * sqrt(2 pi) / |vx| * exp(-(y - y0)^2 / (2 sy^2))."""
        dy = 0.0 if y is None else y - self.y0
        return (self.I0 * self.sx * np.sqrt(2 * np.pi) / abs(self.vx)
                * np.exp(-0.5 * (dy / self.sy) ** 2))
