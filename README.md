# Rainfall simulation with benchmark verification

Python code (NumPy/SciPy/Matplotlib) that simulates several kinds of rainfall pattern, plus a script
that checks it against published tables and closed-form results from the literature.

| file | purpose |
|---|---|
| `rainfall_sim.py` | the library: general design storms, stochastic and spatial models |
| `uk_storms.py` | UK storm types: convective (summer) and frontal (winter) |
| `fetch_ea_rainfall.py` | downloads 15-min / daily rain-gauge data from the Environment Agency Hydrology API into `data/` |
| `calibrate.py` | calibrates the UK models to gauge data, bootstraps parameter uncertainty, validates on extremes; writes `calibration/` |
| `verify.py` | benchmark suite: prints PASS/FAIL, writes `verification_report.md` and `figures/verify_*.png`, exits 1 on any failure |
| `demo_patterns.py` | simulates every pattern, writes `figures/patterns_*.png` and `patterns_design_storms.csv` |

```
python verify.py
python demo_patterns.py
python fetch_ea_rainfall.py      # real data (once)
python calibrate.py              # ~25 min; then: python calibrate.py --tip-check
```

## Rainfall patterns

**Design storms (hyetographs)**, returned as a `Hyetograph` (depth per interval, intensity, mass curve, max-window depth):

| function | pattern | source |
|---|---|---|
| `uniform_storm` | constant intensity | |
| `triangular_storm(r)` | triangular, peak 2P/Td at r·Td | ASCE (1980) |
| `alternating_block_storm` | centrally peaked block storm from an IDF curve | *Applied Hydrology* (1988) §14.4 |
| `chicago_storm(r)` | Chicago storm, advanced (r<0.5) / central / delayed (r>0.5), exact interval integration | Chicago storm method (ASCE, 1957) |
| `nested_ratio_storm` | NRCS centrally nested 24-h storm from duration ratios; published Type II ratios built in | USDA-NRCS NEH 630 ch. 4 |
| `double_peak_storm` | two-burst (multi-peak) storm | |

IDF relations: `ShiftedPowerIDF` i = a/(t+b)^n and `PowerSumIDF` i = c/(t^e+f), each with the exact dP/dt that the Chicago storm needs.

**Stochastic point rainfall** (continuous-time pulses aggregated exactly into any time step):

* `PoissonRectangularPulse`: Poisson storms, each a rectangular pulse.
* `NeymanScottRectangularPulse`: clustered rain cells (NSRP).

Both have analytical `mean`, `variance`, `autocovariance` and `prob_dry` for any aggregation interval h.

**Space–time:** `MovingGaussianStorm` is an elliptical Gaussian cell advected across a 2-D grid, integrated in time with Gauss–Legendre quadrature.

## UK storm types: convective and frontal (`uk_storms.py`)

UK flood design separates two storm types. **Summer convective** storms are short, intense, localised and sharply peaked. **Winter frontal** storms are long, widespread, lower intensity and smoother. They are represented three ways:

| view | convective (summer) | frontal (winter) | source |
|---|---|---|---|
| design profile `fsr_profile_storm(season=...)` | 50% summer profile, a = 0.100, b = 0.815 | 75% winter profile, a = 0.060, b = 1.026 | FSR/FEH profiles as given in Defra/EA (2005) FD1913/TR §5.3, Eq. 5.6 and Table 5.3: y = (1−a^z)/(1−a), z = x^b |
| seasonal depth `seasonal_correction_factor` | λ = α·SAAR + β | λ = [1 − exp(−φ·SAAR)]^ψ | FD1913/TR Eq. 5.4–5.5, Table 5.2, App. G (1 h, 2 h, 6 h, 1 day) |
| stochastic `SuperposedNSRP`, `uk_season_model` | short (~25 min), intense (~10 mm/h) cells in tight clusters | long storms (~12 h spread), many weak (~1.2 mm/h) cells | Proc. R. Soc. A 447 (1994): one Neyman–Scott process per storm type, superposed |
| space–time | `ConvectiveCellField`: Poisson births of small, short-lived cells drifting with the steering wind | `FrontalRainBand`: long band with Gaussian cross-section sweeping across the area | exact erf integration of moving Gaussians |

The design profiles are symmetric and single-peaked and keep the same shape for every duration. In ReFH the winter profile is used for rural catchments (URBEXT < 0.125) and the summer profile for urbanised ones. Block depths come from exact integration of the mass curve, so the summer profile's unbounded instantaneous peak (b < 1) still gives finite blocks. Use an odd number of blocks, as in FSR practice, so that one block sits on the peak.

Field types can be added together, for example a frontal band with embedded convective cells; `demo_patterns.py` produces `figures/patterns_uk_storm_types.png` this way.

## Calibration to real UK rainfall (`calibrate.py`)

### Data
* **Gauge:** Cosford, Shropshire (EA gauge 435510), a lowland Midlands site. 15-min totals from a 0.2 mm tipping bucket, 1 Jan 2005 – 31 Dec 2024 (20 years, 701,280 values). Source: Environment Agency Hydrology API, Open Government Licence v3.
* **Quality control (98.4% of values kept):** each step was checked against the daily 09:00–09:00 totals of three neighbouring gauges, Willey, Barnhurst and The Bratch (11–14 km away, correlation 0.92).
  * Rejected an EA "Suspect" block, 13 Jul – 11 Sep 2018, that recorded 2.07× the neighbours' rain. This points to a gauge fault (over-recording). The Jan–Jul 2020 Suspect block agreed with the neighbours (ratio 0.91) and was kept.
  * Rejected three dry runs during which the neighbours recorded 35–41 mm, a sign of a blocked funnel: Jul 2005 (20 d), Oct 2005 (10 d) and Oct 2020 (24 d).
  * Genuine droughts, such as summer 2018, were kept.

### What is fitted
* **Seasons:** summer (May–Oct) and winter (Nov–Apr), the FEH/ReFH seasonal definition, each fitted separately.
* **Statistics:** 19 per season. The mean, plus variance, lag-1 autocovariance and proportion dry at 0.25, 1, 3, 6, 12 and 24 h.
* **Method:** generalised method of moments (J. Hydrol. 175, 1996). The objective is Σ(model/observed − 1)². The search uses two differential-evolution runs followed by least-squares polishing.
* **Tipping-bucket correction:** a 0.2 mm bucket records drizzle as dry, which raises the observed dry proportion by +0.016 to +0.052. This is 2–9 times the sampling standard error. Model statistics are therefore compared as the gauge would record them. The bias is estimated by simulating the model through a virtual tipping bucket and is iterated to convergence.
* **Structural benchmark:** a one-type NSRP (5 parameters) is fitted alongside the two-type model.
* **Physical constraints (modelling assumptions):**
  * Mean cell duration ≥ 10 min (η ≤ 6 h⁻¹). The data are at 15-min resolution, and unconstrained fits ran to unphysical 25-second cells.
  * Cells of one storm spread over ≤ ~100 h (β ≥ 0.01 h⁻¹). Without this the frontal type became a weeks-long "wet season".
  * The convective type has shorter cells, more intense cells and more compact storms than the frontal type.

### Calibrated parameters (Cosford, two-type model; 90% bootstrap intervals in `calibration/calibration_report.md`)

| | | λ storms h⁻¹ | 1/β cell spread (h) | μc cells/storm | 1/η cell duration | μx intensity (mm/h) | share of rain |
|---|---|---:|---:|---:|---:|---:|---:|
| summer | convective | 0.0201 | 4.5 | 6.3 | 10 min (at bound) | 3.36 | 83% (80–87%) |
| summer | frontal | 0.00027 | 100 (at bound) | 6.4 | 2.4 h | 3.36 | 17% (13–20%) |
| winter | convective | 0.0207 | 4.2 | 7.2 | 10 min (at bound) | 1.71 | 56% (50–69%) |
| winter | frontal | 0.0031 | 47 | 5.1 | 2.4 h | 0.91 | 44% (31–50%) |

Parameters marked *at bound* are set by the physical constraints, not by the data. In summer the frontal intensity equals the convective one because the ordering constraint (convective ≥ frontal) is binding. Load them with `uk_storms.load_calibrated_season_model("summer")`. They replace the illustrative presets (`uk_season_model`).

### Uncertainty
1. **Sampling uncertainty of the observed statistics.** A block bootstrap resamples whole season-years (100 resamples), which keeps the dependence within each season. The observed 90% bands are the grey areas in `calibration/fit_statistics.png`.
2. **Parameter uncertainty.** The model is refitted to every bootstrap sample, from two starting points each. This gives the 90% parameter intervals and the interval on the convective/frontal share.
3. **Natural (stochastic) variability.** For validation, 200 ensembles of 17–19 seasons are simulated. Each member uses a different bootstrap parameter set, so the bands combine parameter uncertainty and natural variability.
4. **Structural uncertainty.** The one-type and two-type models are compared. The two-type fit is 16× (summer) and 45× (winter) better on the fitted statistics.
5. **Measurement uncertainty.** The tipping-bucket bias is modelled explicitly. Gauge under-catch, from wind and evaporation, is not corrected.

### Validation on data not used in fitting (seasonal maxima, `calibration/validation_extremes.png`)

| | 1-h maxima | 6-h maxima | 24-h maxima |
|---|---|---|---|
| summer, two-type: observed inside 90% band / median sim÷obs | 6% / 0.76 | 76% / 0.91 | 88% / 0.79 |
| winter, two-type | 89% / 0.90 | 68% / 1.09 | 68% / 1.18 |
| summer, one-type | 6% / 0.72 | 35% / 0.89 | 41% / 0.83 |
| winter, one-type | 16% / 0.83 | 100% / 0.95 | 100% / 1.02 |

* **Summer hourly extremes are underestimated by about 25%.** Thunderstorm bursts are more intense than exponentially distributed cell intensities and 10-min-minimum cells can produce. This is a known weakness of NSRP models. Do not use the model for short-duration summer design rainfall without fixing it, for example with heavier-tailed cell intensities.
* **Winter 6–24 h extremes are slightly over-predicted by the two-type model** (×1.1–1.2), but they remain within its wide parameter-uncertainty band.

### Update: heavier-tailed convective cells and skewness fitting
The model's hourly tail was too light, so summer 1-h extremes came out about 25% too low. Two changes fix this:
1. **Skewness fitted.** The skewness of 1-h and 24-h totals was added to the fitted statistics. Its model value comes from the third moment, derived with Campbell's theorem and checked by Monte Carlo in verification benchmark B14.
2. **Weibull convective intensities.** The convective cell intensity can be Weibull-distributed with a fitted shape k, where k = 1 is the usual exponential and k < 1 gives a heavier tail.

**Results:** for summer 1-h maxima, coverage by the 90% band rose from 6% to 100%, and the median simulated/observed ratio from 0.76 to 0.91. All other season and duration combinations also have 100% coverage.

**What did the work (tested by holding k fixed and refitting):**
* **Summer:** the skewness statistics account for most of the 1-h improvement; with k = 1 the 1-h coverage is already 100%. The fitted shape, k = 0.59 (90% CI 0.48–1.41), mainly improves the 6-h maxima, with coverage 88% against 76% at k = 1 in a point-estimate check. k is only weakly determined: its CI includes 1, and the change in the objective (0.018 to 0.014) is far below the sampling noise of the objective (median 0.18 under a season-year bootstrap).
* **Winter: shape not identified, so exponential is used.** With k free, the winter objective keeps decreasing as k grows, all the way to k = 10, which is almost constant cell intensity. The skewness residuals stay at about 1% throughout, so k is only trading off against the other parameters, not fitting the tail. The whole gain from k = 1 to k = 1.5 is 0.0005, against sampling noise of 0.06, and the extremes validation is the same at both values. `calibrate.py` therefore applies a general rule: **if the fitted shape lands on a bound, the tail is not identified, and the season is refitted with exponential intensities (k = 1)**. This rule triggered for winter. The report records it in `shape_selection_note`.

**Bounds that are still active:** two physically motivated bounds remain active in both seasons, frontal β = 0.01 /h (storms ≤ about 4 days) and convective η = 6 /h (cells ≥ 10 min, the limit of what 15-min data can resolve). Both are deliberate; see the parameter section above.

The validation table above shows the earlier exponential-intensity results, kept in `calibration/previous_exponential/`; current results are in `calibration/`.

### Data
* **Gauge:** Cosford, Shropshire (EA gauge 435510), a lowland Midlands site. 15-min totals from a 0.2 mm tipping bucket, 1 Jan 2005 – 31 Dec 2024 (20 years, 701,280 values). Source: Environment Agency Hydrology API, Open Government Licence v3.
* **Quality control (98.4% of values kept):** each step was checked against the daily 09:00–09:00 totals of three neighbouring gauges, Willey, Barnhurst and The Bratch (11–14 km away, correlation 0.92).
  * Rejected an EA "Suspect" block, 13 Jul – 11 Sep 2018, that recorded 2.07× the neighbours' rain. This points to a gauge fault (over-recording). The Jan–Jul 2020 Suspect block agreed with the neighbours (ratio 0.91) and was kept.
  * Rejected three dry runs during which the neighbours recorded 35–41 mm, a sign of a blocked funnel: Jul 2005 (20 d), Oct 2005 (10 d) and Oct 2020 (24 d).
  * Genuine droughts, such as summer 2018, were kept.

### What is fitted
* **Seasons:** summer (May–Oct) and winter (Nov–Apr), the FEH/ReFH seasonal definition, each fitted separately.
* **Statistics:** 19 per season. The mean, plus variance, lag-1 autocovariance and proportion dry at 0.25, 1, 3, 6, 12 and 24 h.
* **Method:** generalised method of moments (J. Hydrol. 175, 1996). The objective is Σ(model/observed − 1)². The search uses two differential-evolution runs followed by least-squares polishing.
* **Tipping-bucket correction:** a 0.2 mm bucket records drizzle as dry, which raises the observed dry proportion by +0.016 to +0.052. This is 2–9 times the sampling standard error. Model statistics are therefore compared as the gauge would record them. The bias is estimated by simulating the model through a virtual tipping bucket and is iterated to convergence.
* **Structural benchmark:** a one-type NSRP (5 parameters) is fitted alongside the two-type model.
* **Physical constraints (modelling assumptions):**
  * Mean cell duration ≥ 10 min (η ≤ 6 h⁻¹). The data are at 15-min resolution, and unconstrained fits ran to unphysical 25-second cells.
  * Cells of one storm spread over ≤ ~100 h (β ≥ 0.01 h⁻¹). Without this the frontal type became a weeks-long "wet season".
  * The convective type has shorter cells, more intense cells and more compact storms than the frontal type.

### Calibrated parameters (Cosford, two-type model; 90% bootstrap intervals in `calibration/calibration_report.md`)

| | | λ storms h⁻¹ | 1/β cell spread (h) | μc cells/storm | 1/η cell duration | μx intensity (mm/h) | share of rain |
|---|---|---:|---:|---:|---:|---:|---:|
| summer | convective | 0.0201 | 4.5 | 6.3 | 10 min (at bound) | 3.36 | 83% (80–87%) |
| summer | frontal | 0.00027 | 100 (at bound) | 6.4 | 2.4 h | 3.36 | 17% (13–20%) |
| winter | convective | 0.0207 | 4.2 | 7.2 | 10 min (at bound) | 1.71 | 56% (50–69%) |
| winter | frontal | 0.0031 | 47 | 5.1 | 2.4 h | 0.91 | 44% (31–50%) |

Parameters marked *at bound* are set by the physical constraints, not by the data. In summer the frontal intensity equals the convective one because the ordering constraint (convective ≥ frontal) is binding. Load them with `uk_storms.load_calibrated_season_model("summer")`. They replace the illustrative presets (`uk_season_model`).

### Uncertainty
1. **Sampling uncertainty of the observed statistics.** A block bootstrap resamples whole season-years (100 resamples), which keeps the dependence within each season. The observed 90% bands are the grey areas in `calibration/fit_statistics.png`.
2. **Parameter uncertainty.** The model is refitted to every bootstrap sample, from two starting points each. This gives the 90% parameter intervals and the interval on the convective/frontal share.
3. **Natural (stochastic) variability.** For validation, 200 ensembles of 17–19 seasons are simulated. Each member uses a different bootstrap parameter set, so the bands combine parameter uncertainty and natural variability.
4. **Structural uncertainty.** The one-type and two-type models are compared. The two-type fit is 16× (summer) and 45× (winter) better on the fitted statistics.
5. **Measurement uncertainty.** The tipping-bucket bias is modelled explicitly. Gauge under-catch, from wind and evaporation, is not corrected.

### Validation on data not used in fitting (seasonal maxima, `calibration/validation_extremes.png`)

| | 1-h maxima | 6-h maxima | 24-h maxima |
|---|---|---|---|
| summer, two-type: observed inside 90% band / median sim÷obs | 6% / 0.76 | 76% / 0.91 | 88% / 0.79 |
| winter, two-type | 89% / 0.90 | 68% / 1.09 | 68% / 1.18 |
| summer, one-type | 6% / 0.72 | 35% / 0.89 | 41% / 0.83 |
| winter, one-type | 16% / 0.83 | 100% / 0.95 | 100% / 1.02 |

* **Summer hourly extremes are underestimated by about 25%.** Thunderstorm bursts are more intense than exponentially distributed cell intensities and 10-min-minimum cells can produce. This is a known weakness of NSRP models. Do not use the model for short-duration summer design rainfall without fixing it, for example with heavier-tailed cell intensities.
* **Winter 6–24 h extremes are slightly over-predicted by the two-type model** (×1.1–1.2), but they remain within its wide parameter-uncertainty band.

### Update: heavier-tailed convective cells (Weibull intensities)
The model's hourly tail was too light, so summer 1-h extremes came out about 25% too low. To fix this, the convective cell intensity is now Weibull-distributed with a fitted shape k (k = 1 is exponential). Skewness at 1 h and 24 h was added to the fitted statistics so that k can be identified; the third moment comes from Campbell's theorem and is checked by Monte Carlo in verification benchmark B14. Results:
* **Summer 1-h maxima:** coverage of the observed values by the 90% band rose from 6% to 100%, and the median simulated/observed ratio from 0.76 to 0.91.
* **Summer 6-h and 24-h maxima:** both now have 100% coverage.
* **Fitted shape:** summer k = 0.59 (90% CI 0.48–1.41), a heavier tail. Winter k sits at the upper bound of 1.5, a lighter tail.

The validation table above shows the earlier exponential-intensity results, which are kept in `calibration/previous_exponential/`. Current results are in `calibration/`.

### Data
The gauge data are not included. They are public and free from the Environment Agency (Open Government Licence v3, no login); run `python fetch_ea_rainfall.py` to download them.

### Scale and resolution
* **Calibrated simulation:** point scale, meaning one gauge. Time is continuous, with output at any step. It is calibrated and validated at 15 min to 24 h, and the 15-min gauge interval is the finest resolution the data support. Seasonal parameters are stationary within each season.
* **Record:** 20 years from one site, so these parameters describe Cosford and the West Midlands lowlands only. Other UK regions, such as the wetter west or upland areas, need their own fit with `fetch_ea_rainfall.py <measure-id> …`.
* **Spatial fields** (`FrontalRainBand`, `ConvectiveCellField`, `MovingGaussianStorm`, demo grid 0.5 km over 100 × 60 km at 15-min steps) are **not calibrated**. A single gauge cannot constrain spatial correlation. That needs a gauge network or radar.
* **Design storms** (FSR/FEH profiles, Chicago, etc.) use whatever block length is chosen. They are deterministic, so they carry no stochastic uncertainty.

## Verification (151 / 151 checks pass)

| | benchmark | reference | what is compared | result |
|---|---|---|---|---|
| B1 | NRCS Type II duration ratios | NEH 630 ch. 4, Fig. 4-31 | max 5-min … 24-h depths of the generated storm vs the 10 published ratios (0.114 … 1.000) | all 10 match to < 1e-15 |
| B2 | NRCS Type II hourly mass curve | NEH 630 ch. 4, Fig. 4-36 col. 6 | nested storm vs published P(t)/P24 at each hour; also cross-checks the two published tables against each other | max error 0.005, RMSE ≈ 0.002 (hour 12 excluded, see below) |
| B3 | Chicago storm | Chicago storm method (ASCE, 1957) | quadrature of the analytic intensity over windows of 0.25–3 h at r = 0.3/0.5/0.7 equals the IDF depth; kernel = dP/dt; discrete max-window depths | rel. error ≤ 1e-11 |
| B4 | Alternating block | Applied Hydrology (1988) | every k-block max depth equals P(k·dt); placement order (peak in middle, 2nd right, 3rd left); converges to the Chicago storm as dt → 0 | exact; order 0.75, 1.2 % at dt = 1 min |
| B5 | Triangular hyetograph | ASCE (1980) | total, peak 2P/Td, centroid (1+r)Td/3 | ≤ 0.03 % |
| B6 | Poisson rectangular pulses | Proc. R. Soc. A 410 (1987) | 1000 simulated years vs theoretical mean, variance, lag-1 autocovariance, P(dry), at h = 1 h and 24 h | all \|z\| < 2.1, rel. error ≤ 2 % |
| B7 | Neyman–Scott rectangular pulses | Proc. R. Soc. A 410 (1987); Water Resour. Res. 27(7) (1991); J. Hydrol. 175 (1996) | same statistics; autocorrelation up to lag 5 plotted | all \|z\| < 1, rel. error ≤ 1.5 % |
| B8 | Moving storm | Gaussian integrals | total volume I0·2πσxσy·T, point depth I0σx√(2π)/v, centroid path | rel. error ≤ 1e-6 |
| B9 | UK summer/winter design profiles and seasonal correction factors | Defra/EA (2005) FD1913/TR Eq. 5.6, Tables 5.2–5.3, App. G | centred and maximum windows of the generated storms vs Eq. 5.6 for x = 0.1…1; symmetry; summer more peaked than winter; summer SCF = 1 at SAAR 500 mm (published constraint); SCF trends with SAAR | Eq. 5.6 reproduced to 1e-15; constraint within 0.005 |
| B10 | Convective + frontal superposed NSRP | Proc. R. Soc. A 447 (1994) | 2 × 800 simulated seasons vs theoretical mean, variance, lag-1 autocovariance, P(dry) (h = 1 h and 24 h); storm-type signatures | all \|z\| < 2.4, rel. error ≤ 2.7 % |
| B11 | Frontal band and convective field | closed form | frontal total I0σ√(2π)/V at every grid point; single-cell volume I0·2πσ²·L; Poisson-field mean intensity rate·E[I0]·2πσ²·E[life] (60 realisations) | ≤ 1e-9; ≤ 1e-6; \|z\| = 0.7 |
| B12 | Fast dry probability used in calibration | Water Resour. Res. 27(7) (1991) form | vs adaptive quadrature over 30 random parameter sets | ≤ 1e-7 |
| B13 | Calibration parameter recovery | synthetic data, known parameters | fit 200 simulated seasons: one-type parameters recovered within 2%; two-type fit reproduces its statistics within 1.1% and the convective share within 0.06. Frontal parameters recover only within ~40%, so they are weakly identifiable, which the bootstrap intervals reflect | pass |
| B14 | Third moment and Weibull cell intensities | Campbell's theorem; Monte Carlo | Campbell-theorem variance equals the closed form (≤ 2e-7); third central moment at 1, 6 and 24 h matches 1,500 simulated years for exponential, Weibull (k = 0.6) and long-storm cells (all \|z\| < 2.4); sample Weibull moments match the formulas | pass |

Full numbers are in `verification_report.md`.

### Notes and limitations

* **Interpolating NRCS ratios.** `nested_ratio_storm` interpolates the duration ratios linearly in duration. Linear interpolation keeps intensity non-increasing away from the peak whenever the ratios are concave, as the Type II ratios are, so the centred window of every duration is the maximum window. An earlier log-linear version broke this and missed the 6-h and 12-h ratios by about 0.0007. The function warns if user ratios are not concave.
* **Hour 12 of Type II.** The published Type II curve places its peak just before hour 12 (P/P24 = 0.663 at 12 h). Central nesting puts it exactly at 12 h (0.500 at 12 h). Away from the peak hour the two agree within 0.005.
* **Parameter values.** The IDF coefficients and the PRP/NSRP/moving-storm parameters are illustrative. The preset UK convective and frontal sets in `uk_storms.uk_season_model` are illustrative. Calibrated Cosford parameters are in `calibration/` (see above). B3–B8, B10 and B11 verify the implementation against closed-form published theory, which holds for any parameter values. B1, B2 and B9 compare against published numbers.
* **Summer vs winter profile.** FD1913/TR describes the 50% summer profile as more peaked than the 75% winter one, and it is over the central half of the storm (the central 10% of the duration holds 33% of the depth in summer and 25% in winter). The two curves cross at x ≈ 0.7, beyond which the winter curve is higher by at most 0.002, so B9 tests peakedness only for x ≤ 0.5 and on the peak block.
* **FSR profile limitations.** FD1913/TR notes that the profiles are based on 24-h storms, are criticised as too simple and too peaked (FEH 1999 review), and that Eq. 5.6 gives unrealistically large summer peak values. This code keeps the published model as it is.
* **Applied Hydrology Example 14.4.1.** The Denver example in Applied Hydrology (1988) is not used as a numeric benchmark because its table could not be checked against an accessible copy. B4 checks the method's defining properties instead.
* **NSRP formulas.** The NSRP moment formulas in `rainfall_sim.py` were derived from the cell-overlap covariance and agree with J. Hydrol. 175 (1996). The NSRP dry probability is evaluated by numerical integration of the Water Resour. Res. 27(7) (1991) expression.

## References

Sources are listed by title and publication only.

* *Applied Hydrology* (1988), McGraw-Hill, ch. 14 (design storms, alternating block method).
* *Synthetic storm pattern for drainage design* (1957), J. Hydraul. Div. ASCE 83(HY4) (Chicago storm).
* *Design hyetographs for small drainage structures* (1980), J. Hydraul. Div. ASCE 106(HY6) (triangular hyetograph).
* *Some models for rainfall based on stochastic point processes* (1987), Proc. R. Soc. Lond. A 410 (PRP and NSRP models).
* *Further developments of the Neyman–Scott clustered point process for modeling rainfall* (1991), Water Resour. Res. 27(7) (NSRP dry probability).
* *A generalized point process model for rainfall* (1994), Proc. R. Soc. Lond. A 447 (superposed storm types).
* *Stochastic point process modelling of rainfall. I. Single-site fitting and validation* (1996), J. Hydrol. 175 (NSRP moments, method-of-moments fitting).
* *Revitalisation of the FSR/FEH rainfall runoff method* (2005), Defra/Environment Agency R&D Technical Report FD1913/TR (summer/winter profiles, seasonal correction factors).
* *Flood Studies Report* (1975), NERC, Vol. II (storm profiles, seasonal rainfall).
* *National Engineering Handbook Part 630 Hydrology, Chapter 4: Storm Rainfall Depth and Distribution* (2019), USDA-NRCS, 210-630-H, Amend. 88.
* Environment Agency Hydrology API (sub-daily rainfall), https://environment.data.gov.uk/hydrology/ — contains public sector information licensed under the Open Government Licence v3.0.
