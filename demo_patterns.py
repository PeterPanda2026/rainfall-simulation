"""
demo_patterns.py -- simulate and plot the rainfall patterns in rainfall_sim.py.

Run:  python demo_patterns.py
Writes figures/patterns_design_storms.png, figures/patterns_stochastic.png,
figures/patterns_moving_storm.png and patterns_design_storms.csv.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rainfall_sim import (
    MovingGaussianStorm, NeymanScottRectangularPulse, PoissonRectangularPulse, ShiftedPowerIDF,
    alternating_block_storm, chicago_storm, double_peak_storm, nested_ratio_storm,
    triangular_storm, uniform_storm,
)

HERE = Path(__file__).resolve().parent
FIG = HERE / "figures"
FIG.mkdir(exist_ok=True)

# ---------------------------------------------------------------- design storms
Td, dt = 6.0, 10 / 60                       # 6-h storm, 10-min steps (hours)
idf = ShiftedPowerIDF(a=60.0, b=0.25, n=0.75)    # illustrative IDF: i in mm/h, t in h
P = float(idf.depth(Td))                    # 6-h IDF depth, used for every pattern

storms = [
    uniform_storm(P, Td, dt),
    triangular_storm(P, Td, dt, r=0.375),
    alternating_block_storm(idf, Td, dt),
    chicago_storm(idf, Td, dt, r=0.2),
    chicago_storm(idf, Td, dt, r=0.5),
    chicago_storm(idf, Td, dt, r=0.8),
    double_peak_storm(P, Td, dt, peaks=(0.25, 0.7), widths=(0.3, 0.4), split=0.55),
]
storms[3].name = "Chicago, advanced (r=0.2)"
storms[4].name = "Chicago, central (r=0.5)"
storms[5].name = "Chicago, delayed (r=0.8)"
nrcs = nested_ratio_storm(100.0, 0.25, 24.0)   # 24-h NRCS Type II nesting, 100 mm

fig, axs = plt.subplots(3, 3, figsize=(13, 9))
for ax, h in zip(axs.flat, storms + [nrcs]):
    ax.bar(h.t_start, h.intensity, width=h.dt, align="edge", color="tab:blue", edgecolor="k", lw=0.3)
    ax.set_title(f"{h.name}\nP = {h.total:.1f} mm, peak = {h.intensity.max():.1f} mm/h", fontsize=9)
    ax.set_xlabel("time (h)"); ax.set_ylabel("intensity (mm/h)")
    ax.grid(alpha=0.3)
ax = axs.flat[-1]
for h in storms:
    ax.plot(h.t_edges, h.cumulative / h.total, label=h.name)
ax.set(title="normalised mass curves (6-h storms)", xlabel="time (h)", ylabel="P(t)/P")
ax.legend(fontsize=6); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(FIG / "patterns_design_storms.png", dpi=130); plt.close(fig)

table = np.column_stack([storms[0].t_start] + [h.depth for h in storms])
header = "t_start_h," + ",".join(h.name.replace(",", ";") + " [mm]" for h in storms)
np.savetxt(HERE / "patterns_design_storms.csv", table, delimiter=",", header=header,
           comments="", fmt="%.5f")

# ---------------------------------------------------------- stochastic series
rng = np.random.default_rng(42)
prp = PoissonRectangularPulse(lam=0.02, eta=0.25, mu_x=2.0)
nsrp = NeymanScottRectangularPulse(lam=0.015, beta=0.15, mu_c=6.0, eta=1.5, mu_x=3.0)
T = 90 * 24.0
fig, axs = plt.subplots(2, 1, figsize=(12, 5.5), sharex=True)
for ax, (lab, m) in zip(axs, [("Poisson rectangular pulses", prp),
                              ("Neyman-Scott rectangular pulses (clustered cells)", nsrp)]):
    y = m.simulate(T, 1.0, rng)
    ax.bar(np.arange(y.size) / 24, y, width=1 / 24, color="tab:blue")
    ax.set(ylabel="hourly depth (mm)",
           title=f"{lab}: 90-day total {y.sum():.0f} mm "
                 f"(theory mean {m.mean(T):.0f} mm), wet hours {np.mean(y > 0):.1%}")
    ax.grid(alpha=0.3)
axs[-1].set_xlabel("day")
fig.tight_layout(); fig.savefig(FIG / "patterns_stochastic.png", dpi=130); plt.close(fig)

# ------------------------------------------------------------- moving storm
storm = MovingGaussianStorm(I0=40.0, sx=4.0, sy=2.5, x0=10.0, y0=15.0, vx=25.0, vy=8.0,
                            duration=4.0)
dx = 0.5
x = np.arange(0, 120, dx) + dx / 2
y = np.arange(0, 60, dx) + dx / 2
D = storm.simulate(x, y, 0.25)
fig, axs = plt.subplots(1, 4, figsize=(15, 3.6))
for ax, k in zip(axs[:3], (1, 7, 13)):
    im = ax.imshow(D[k] / 0.25, origin="lower", extent=[0, 120, 0, 60], cmap="Blues", vmin=0)
    ax.set(title=f"intensity, t = {k*0.25:.2f}-{(k+1)*0.25:.2f} h", xlabel="x (km)", ylabel="y (km)")
    fig.colorbar(im, ax=ax, shrink=0.8, label="mm/h")
im = axs[3].imshow(D.sum(0), origin="lower", extent=[0, 120, 0, 60], cmap="viridis")
axs[3].set(title="storm-total depth", xlabel="x (km)")
fig.colorbar(im, ax=axs[3], shrink=0.8, label="mm")
fig.tight_layout(); fig.savefig(FIG / "patterns_moving_storm.png", dpi=130); plt.close(fig)

print("Design storms (6 h, 10-min steps):")
for h in storms:
    print(f"  {h.name:<28s} total {h.total:7.2f} mm   peak {h.intensity.max():7.2f} mm/h   "
          f"max 1-h {h.max_window_depth(6):6.2f} mm")
print(f"  {nrcs.name:<28s} total {nrcs.total:7.2f} mm   peak {nrcs.intensity.max():7.2f} mm/h "
      f"(15-min steps, 24 h)")
print("Figures written to", FIG)

# ======================================================= UK storm types
from uk_storms import (ConvectiveCellField, FrontalRainBand, fsr_profile_storm,
                       seasonal_correction_factor, uk_season_model)

# design storms: 6-h, 1-in-100-yr annual-maximum depth of 60 mm, SAAR 800 mm (example values)
P_annual, Dh, saar = 60.0, 6.0, 800.0
fig, axs = plt.subplots(2, 2, figsize=(12, 7.5))
for season, col in (("summer", "tab:red"), ("winter", "tab:blue")):
    lam = seasonal_correction_factor(season, Dh, saar)
    h = fsr_profile_storm(lam * P_annual, Dh, Dh / 25, season)   # odd block count
    axs[0, 0].step(h.t_edges, np.r_[h.intensity, h.intensity[-1]], where="post", color=col,
                   label=f"{h.name}: SCF {lam:.3f}, P {h.total:.1f} mm, peak {h.intensity.max():.1f} mm/h")
axs[0, 0].set(title=f"UK FSR/FEH design storms, {Dh:g} h, annual P = {P_annual:g} mm, SAAR {saar:g} mm",
              xlabel="time (h)", ylabel="intensity (mm/h)")
axs[0, 0].legend(fontsize=7); axs[0, 0].grid(alpha=0.3)

rng = np.random.default_rng(3)
for ax, season in ((axs[0, 1], "summer"), (axs[1, 0], "winter")):
    m = uk_season_model(season)
    y, parts = m.simulate(30 * 24.0, 1.0, rng, return_components=True)
    t = np.arange(y.size) / 24
    ax.bar(t, parts["frontal"], width=1 / 24, color="tab:blue", label="frontal")
    ax.bar(t, parts["convective"], width=1 / 24, bottom=parts["frontal"], color="tab:red",
           label="convective")
    ax.set(title=f"{season}: 30 days, total {y.sum():.0f} mm "
                 f"(convective {parts['convective'].sum()/max(y.sum(),1e-9):.0%})",
           xlabel="day", ylabel="hourly depth (mm)")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)

dx = 0.5
xg = np.arange(0, 100, dx) + dx / 2
yg = np.arange(0, 60, dx) + dx / 2
band = FrontalRainBand(I0=4.0, sigma=10.0, speed=40.0, heading_deg=-10, x0=-60, y0=30, duration=6.0)
cells = ConvectiveCellField(rate=0.003, sigma=2.0, mean_life=0.5, mean_I0=12.0, u=40 * np.cos(np.deg2rad(-10)),
                            v=40 * np.sin(np.deg2rad(-10)))
F = band.simulate(xg, yg, 0.25) + cells.simulate(xg, yg, 6.0, 0.25, rng)   # front with embedded convection
im = axs[1, 1].imshow(F.sum(0), origin="lower", extent=[0, 100, 0, 60], cmap="viridis")
fig.colorbar(im, ax=axs[1, 1], label="6-h total (mm)")
axs[1, 1].set(title="frontal band with embedded convective cells", xlabel="x (km)", ylabel="y (km)")
fig.tight_layout(); fig.savefig(FIG / "patterns_uk_storm_types.png", dpi=130); plt.close(fig)
print("UK storm-type figure written: figures/patterns_uk_storm_types.png")
