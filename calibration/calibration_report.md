# Calibration report: Cosford (EA 435510)

Data: Cosford (EA 435510), 15-min, 0.2 mm tipping bucket, 2005-01-01 to 2024-12-31. Environment Agency Hydrology API, Open Government Licence v3.

Quality control:

* rejected EA-Suspect block 2018-07-13..2018-09-11: gauge/neighbour ratio 2.07
* kept EA-Suspect block 2020-01-08..2020-07-09: ratio 0.91
* rejected dry run 2005-07-13..2005-08-01 (20 d): neighbours 40.6 mm
* rejected dry run 2005-10-25..2005-11-03 (10 d): neighbours 34.8 mm
* rejected dry run 2020-10-06..2020-10-29 (24 d): neighbours 38.8 mm
* valid 15-min values: 98.44% of 701280

## Summer (20 season-years)

### two-type model (objective 0.0138)

Convective cell intensities: Weibull, fitted shape.

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| convective | lam | 0.007135 | 0.002273 - 0.01096 |
| convective | beta | 0.1415 | 0.06723 - 0.3418 |
| convective | mu_c | 8.307 | 4.054 - 29.53 |
| convective | eta | 6 | 6 - 6 |
| convective | mu_x | 3.351 | 2.033 - 8.812 |
| convective | x_shape | 0.5881 | 0.482 - 1.409 |
| frontal | lam | 0.004502 | 0.003082 - 0.01981 |
| frontal | beta | 0.01 | 0.01 - 0.03511 |
| frontal | mu_c | 4.866 | 1 - 13.78 |
| frontal | eta | 0.3979 | 0.3465 - 0.664 |
| frontal | mu_x | 1.015 | 0.5671 - 1.204 |

Share of seasonal rainfall: convective 37% (90% CI 31%-47%), frontal 63% (90% CI 53%-69%)

### one-type model (objective 0.4294)

Convective cell intensities: exponential.

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| single | lam | 0.0119 | 0.01006 - 0.01539 |
| single | beta | 0.1023 | 0.07272 - 0.1412 |
| single | mu_c | 5.516 | 4.018 - 7.058 |
| single | eta | 1.623 | 1.136 - 2.165 |
| single | mu_x | 2.132 | 1.729 - 2.679 |

Model statistics are shown as a 0.2 mm tipping-bucket gauge would record them (exact model statistic + simulated gauge bias).

| statistic | observed | bootstrap SE | two-type | one-type | gauge bias (two-type) |
|---|---:|---:|---:|---:|---:|
| mean 24h | 2.031 | 0.099 | 2.135 | 2.069 | -0.0005 |
| var 0.25h | 0.02736 | 0.0026 | 0.02719 | 0.02235 | +0.0005 |
| var 1h | 0.2474 | 0.022 | 0.2453 | 0.2592 | +0.0008 |
| var 3h | 1.296 | 0.11 | 1.274 | 1.339 | +0.0016 |
| var 6h | 3.499 | 0.31 | 3.46 | 3.378 | +0.0024 |
| var 12h | 9.183 | 0.87 | 8.718 | 8.321 | +0.0044 |
| var 24h | 20.95 | 2.1 | 20.48 | 19.99 | +0.0042 |
| acov1 0.25h | 0.01432 | 0.0012 | 0.015 | 0.01727 | -0.0002 |
| acov1 1h | 0.1033 | 0.0091 | 0.1028 | 0.1183 | -0.0002 |
| acov1 3h | 0.4332 | 0.053 | 0.4558 | 0.3505 | -0.0003 |
| acov1 6h | 0.9302 | 0.13 | 0.8983 | 0.783 | -0.0007 |
| acov1 12h | 1.487 | 0.32 | 1.522 | 1.671 | -0.0016 |
| acov1 24h | 2.829 | 0.79 | 2.816 | 2.699 | -0.0008 |
| pdry 0.25h | 0.9534 | 0.0022 | 0.9514 | 0.9635 | +0.0288 |
| pdry 1h | 0.9081 | 0.0034 | 0.9118 | 0.9322 | +0.0300 |
| pdry 3h | 0.8382 | 0.0049 | 0.8458 | 0.871 | +0.0390 |
| pdry 6h | 0.7641 | 0.0064 | 0.7723 | 0.8084 | +0.0426 |
| pdry 12h | 0.6562 | 0.0088 | 0.6622 | 0.7247 | +0.0417 |
| pdry 24h | 0.5112 | 0.0099 | 0.5135 | 0.614 | +0.0387 |
| skew 1h | 16.77 | 2.3 | 16.8 | 10.36 | -0.0386 |
| skew 24h | 4.286 | 0.31 | 4.386 | 3.543 | +0.0012 |

Validation, seasonal maxima (not fitted):

* one-type: observed maxima inside the 90% band: 1h 35%, 6h 82%, 24h 94%; median simulated/observed: 1h 0.77, 6h 0.99, 24h 0.88
* two-type: observed maxima inside the 90% band: 1h 100%, 6h 100%, 24h 100%; median simulated/observed: 1h 0.91, 6h 1.02, 24h 0.94

## Winter (21 season-years)

### two-type model (objective 0.0041)

Convective cell intensities: exponential (k = 1). Note: free Weibull shape reached its bound (k = 1.50, objective 0.0035); tail not identified, refitted with exponential cell intensities (k = 1), objective 0.0041.

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| convective | lam | 0.003613 | 0.002223 - 0.007109 |
| convective | beta | 0.1063 | 0.04167 - 0.2588 |
| convective | mu_c | 12.36 | 4.865 - 23.12 |
| convective | eta | 6 | 6 - 6 |
| convective | mu_x | 3.021 | 2.292 - 3.507 |
| frontal | lam | 0.007234 | 0.004722 - 0.03058 |
| frontal | beta | 0.01 | 0.01 - 0.03905 |
| frontal | mu_c | 5.834 | 1.114 - 11.97 |
| frontal | eta | 0.4516 | 0.3911 - 0.5856 |
| frontal | mu_x | 0.6102 | 0.5461 - 0.6397 |

Share of seasonal rainfall: convective 28% (90% CI 25%-36%), frontal 72% (90% CI 64%-75%)

### one-type model (objective 0.1510)

Convective cell intensities: exponential.

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| single | lam | 0.01719 | 0.01406 - 0.02052 |
| single | beta | 0.06517 | 0.05073 - 0.08476 |
| single | mu_c | 4.966 | 3.912 - 6.402 |
| single | eta | 0.8701 | 0.7473 - 1.03 |
| single | mu_x | 0.8069 | 0.7561 - 0.8756 |

Model statistics are shown as a 0.2 mm tipping-bucket gauge would record them (exact model statistic + simulated gauge bias).

| statistic | observed | bootstrap SE | two-type | one-type | gauge bias (two-type) |
|---|---:|---:|---:|---:|---:|
| mean 24h | 1.829 | 0.085 | 1.908 | 1.9 | -0.0006 |
| var 0.25h | 0.01111 | 0.00063 | 0.01093 | 0.00877 | +0.0007 |
| var 1h | 0.1091 | 0.0065 | 0.1083 | 0.1095 | +0.0010 |
| var 3h | 0.6303 | 0.039 | 0.6281 | 0.6663 | +0.0016 |
| var 6h | 1.758 | 0.11 | 1.775 | 1.797 | +0.0017 |
| var 12h | 4.562 | 0.3 | 4.595 | 4.516 | +0.0014 |
| var 24h | 11.15 | 0.7 | 11.13 | 11.02 | -0.0007 |
| acov1 0.25h | 0.006337 | 0.00038 | 0.006458 | 0.006864 | -0.0003 |
| acov1 1h | 0.05817 | 0.0036 | 0.05734 | 0.06743 | -0.0004 |
| acov1 3h | 0.2604 | 0.018 | 0.2596 | 0.2322 | -0.0006 |
| acov1 6h | 0.534 | 0.038 | 0.5227 | 0.4598 | -0.0009 |
| acov1 12h | 0.953 | 0.083 | 0.9688 | 0.9946 | -0.0025 |
| acov1 24h | 1.942 | 0.22 | 1.928 | 1.924 | -0.0000 |
| pdry 0.25h | 0.944 | 0.0024 | 0.9393 | 0.94 | +0.0496 |
| pdry 1h | 0.8854 | 0.0045 | 0.8857 | 0.8918 | +0.0399 |
| pdry 3h | 0.7989 | 0.0071 | 0.8049 | 0.8082 | +0.0461 |
| pdry 6h | 0.7087 | 0.009 | 0.7157 | 0.7176 | +0.0519 |
| pdry 12h | 0.5815 | 0.011 | 0.5864 | 0.5964 | +0.0562 |
| pdry 24h | 0.4191 | 0.014 | 0.4202 | 0.4507 | +0.0519 |
| skew 1h | 8 | 0.34 | 8.051 | 6.851 | -0.0788 |
| skew 24h | 3.203 | 0.24 | 3.228 | 3.035 | -0.0013 |

Validation, seasonal maxima (not fitted):

* one-type: observed maxima inside the 90% band: 1h 16%, 6h 100%, 24h 100%; median simulated/observed: 1h 0.83, 6h 1.00, 24h 1.04
* two-type: observed maxima inside the 90% band: 1h 100%, 6h 100%, 24h 100%; median simulated/observed: 1h 1.00, 6h 0.97, 24h 1.05

