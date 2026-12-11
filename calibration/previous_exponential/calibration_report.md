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

### two-type model (objective 0.0113)

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| convective | lam | 0.02012 | 0.01787 - 0.02336 |
| convective | beta | 0.2211 | 0.181 - 0.3359 |
| convective | mu_c | 6.27 | 5.178 - 7.4 |
| convective | eta | 6 | 6 - 6 |
| convective | mu_x | 3.363 | 2.885 - 3.853 |
| frontal | lam | 0.0002743 | 0.0001564 - 0.0009206 |
| frontal | beta | 0.01 | 0.01 - 0.05461 |
| frontal | mu_c | 6.438 | 2.247 - 10.91 |
| frontal | eta | 0.4166 | 0.3438 - 0.5827 |
| frontal | mu_x | 3.363 | 2.826 - 3.853 |

Share of seasonal rainfall: convective 83% (90% CI 80%-87%), frontal 17% (90% CI 13%-20%)

### one-type model (objective 0.1839)

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| single | lam | 0.01412 | 0.0121 - 0.01661 |
| single | beta | 0.135 | 0.09396 - 0.2062 |
| single | mu_c | 7.582 | 6.274 - 10.36 |
| single | eta | 2.008 | 1.554 - 2.79 |
| single | mu_x | 1.857 | 1.548 - 2.303 |

Model statistics are shown as a 0.2 mm tipping-bucket gauge would record them (exact model statistic + simulated gauge bias).

| statistic | observed | bootstrap SE | two-type | one-type | gauge bias (two-type) |
|---|---:|---:|---:|---:|---:|
| mean 24h | 2.031 | 0.099 | 2.039 | 2.375 | -0.0005 |
| var 0.25h | 0.02736 | 0.0026 | 0.02708 | 0.02271 | +0.0003 |
| var 1h | 0.2474 | 0.022 | 0.2456 | 0.2523 | +0.0007 |
| var 3h | 1.296 | 0.11 | 1.275 | 1.282 | +0.0006 |
| var 6h | 3.499 | 0.31 | 3.466 | 3.315 | +0.0006 |
| var 12h | 9.183 | 0.87 | 8.744 | 8.403 | -0.0017 |
| var 24h | 20.95 | 2.1 | 20.52 | 20.31 | -0.0070 |
| acov1 0.25h | 0.01432 | 0.0012 | 0.01512 | 0.01677 | -0.0001 |
| acov1 1h | 0.1033 | 0.0091 | 0.1028 | 0.1087 | -0.0002 |
| acov1 3h | 0.4332 | 0.053 | 0.4584 | 0.376 | -0.0004 |
| acov1 6h | 0.9302 | 0.13 | 0.9066 | 0.8851 | -0.0010 |
| acov1 12h | 1.487 | 0.32 | 1.518 | 1.751 | -0.0001 |
| acov1 24h | 2.829 | 0.79 | 2.816 | 2.474 | +0.0062 |
| pdry 0.25h | 0.9534 | 0.0022 | 0.9667 | 0.9538 | +0.0160 |
| pdry 1h | 0.9081 | 0.0034 | 0.9195 | 0.9114 | +0.0255 |
| pdry 3h | 0.8382 | 0.0049 | 0.839 | 0.8382 | +0.0319 |
| pdry 6h | 0.7641 | 0.0064 | 0.7636 | 0.7707 | +0.0319 |
| pdry 12h | 0.6562 | 0.0088 | 0.6593 | 0.6854 | +0.0285 |
| pdry 24h | 0.5112 | 0.0099 | 0.5096 | 0.5678 | +0.0228 |

Validation, seasonal maxima (not fitted):

* one-type: observed maxima inside the 90% band: 1h 6%, 6h 35%, 24h 41%; median simulated/observed: 1h 0.72, 6h 0.89, 24h 0.83
* two-type: observed maxima inside the 90% band: 1h 6%, 6h 76%, 24h 88%; median simulated/observed: 1h 0.76, 6h 0.91, 24h 0.79

## Winter (21 season-years)

### two-type model (objective 0.0026)

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| convective | lam | 0.02074 | 0.01776 - 0.02645 |
| convective | beta | 0.2357 | 0.2037 - 0.3251 |
| convective | mu_c | 7.174 | 6.029 - 9.039 |
| convective | eta | 6 | 6 - 6 |
| convective | mu_x | 1.71 | 1.411 - 1.854 |
| frontal | lam | 0.003089 | 0.0008727 - 0.004932 |
| frontal | beta | 0.02146 | 0.01 - 0.05021 |
| frontal | mu_c | 5.1 | 3.697 - 11.07 |
| frontal | eta | 0.422 | 0.3694 - 0.5043 |
| frontal | mu_x | 0.9095 | 0.7868 - 1.301 |

Share of seasonal rainfall: convective 56% (90% CI 50%-69%), frontal 44% (90% CI 31%-50%)

### one-type model (objective 0.1159)

| component | parameter | value | 90% bootstrap CI |
|---|---|---:|---|
| single | lam | 0.01822 | 0.01531 - 0.02186 |
| single | beta | 0.08121 | 0.05763 - 0.1041 |
| single | mu_c | 5.795 | 4.477 - 7.342 |
| single | eta | 0.9672 | 0.8298 - 1.142 |
| single | mu_x | 0.7616 | 0.7169 - 0.8337 |

Model statistics are shown as a 0.2 mm tipping-bucket gauge would record them (exact model statistic + simulated gauge bias).

| statistic | observed | bootstrap SE | two-type | one-type | gauge bias (two-type) |
|---|---:|---:|---:|---:|---:|
| mean 24h | 1.829 | 0.093 | 1.832 | 1.994 | -0.0006 |
| var 0.25h | 0.01111 | 0.00072 | 0.01093 | 0.008886 | +0.0005 |
| var 1h | 0.1091 | 0.0075 | 0.1083 | 0.1091 | +0.0010 |
| var 3h | 0.6303 | 0.043 | 0.6259 | 0.6547 | +0.0016 |
| var 6h | 1.758 | 0.12 | 1.777 | 1.767 | +0.0020 |
| var 12h | 4.562 | 0.33 | 4.613 | 4.499 | +0.0031 |
| var 24h | 11.15 | 0.78 | 11.14 | 11.09 | +0.0033 |
| acov1 0.25h | 0.006337 | 0.00044 | 0.006549 | 0.006843 | -0.0002 |
| acov1 1h | 0.05817 | 0.0039 | 0.05669 | 0.06546 | -0.0003 |
| acov1 3h | 0.2604 | 0.02 | 0.2627 | 0.2289 | -0.0007 |
| acov1 6h | 0.534 | 0.043 | 0.5288 | 0.482 | -0.0006 |
| acov1 12h | 0.953 | 0.091 | 0.955 | 1.044 | -0.0024 |
| acov1 24h | 1.942 | 0.22 | 1.942 | 1.86 | -0.0028 |
| pdry 0.25h | 0.944 | 0.0026 | 0.948 | 0.934 | +0.0354 |
| pdry 1h | 0.8854 | 0.0048 | 0.8894 | 0.8811 | +0.0432 |
| pdry 3h | 0.7989 | 0.0079 | 0.797 | 0.7917 | +0.0517 |
| pdry 6h | 0.7087 | 0.011 | 0.7067 | 0.7001 | +0.0512 |
| pdry 12h | 0.5815 | 0.013 | 0.5832 | 0.5826 | +0.0465 |
| pdry 24h | 0.4191 | 0.016 | 0.4188 | 0.4425 | +0.0375 |

Validation, seasonal maxima (not fitted):

* one-type: observed maxima inside the 90% band: 1h 16%, 6h 100%, 24h 100%; median simulated/observed: 1h 0.83, 6h 0.95, 24h 1.02
* two-type: observed maxima inside the 90% band: 1h 89%, 6h 68%, 24h 68%; median simulated/observed: 1h 0.90, 6h 1.09, 24h 1.18

