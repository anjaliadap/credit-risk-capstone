# Validation report - CreditMetrics simulator (Person 1)

## 1. Rating thresholds (start rating BBB)
| cut-point | D|CCC | CCC|B | B|BB | BB|BBB | BBB|A | A|AA | AA|AAA |
|---|---|---|---|---|---|---|---|
| value | -2.97 | -2.81 | -2.47 | -1.74 | 1.84 | 3.19 | inf |
**PASS** - matrix rows sum to 1 and cut-points are non-decreasing

## 2. Simulated one-year transition frequencies vs. the matrix
Each start rating: 4000 years x 250 obligors = 1,000,000 transitions per rho. Standard errors are computed from year-level frequencies, so they allow for the clustering caused by the common factor Z.

| rho | largest abs. difference (pp) | largest abs. z-score | zero cells hit |
|---|---|---|---|
| 0.00 | 0.152 | 3.07 | 0 |
| 0.15 | 0.064 | 2.06 | 0 |
| 0.45 | 0.442 | 3.84 | 0 |
**PASS** - each obligor's transition frequencies match the matrix for every rho

## 3. Year-to-year volatility of the default rate grows with rho
20000 years of 100 obligors with the same start rating. Theory (Vasicek + binomial): Var(k/N) = Phi2(a,a;rho) - p^2 + (p - Phi2(a,a;rho))/N.

| start rating | rho | mean default rate | theory | st.dev of default rate | theory | rel. diff |
|---|---|---|---|---|---|---|
| BB | 0.00 | 0.6219% | 0.6200% | 0.7860% | 0.7850% | +0.1% |
| BB | 0.10 | 0.6225% | 0.6200% | 1.0241% | 1.0145% | +1.0% |
| BB | 0.20 | 0.6218% | 0.6200% | 1.3445% | 1.3143% | +2.3% |
| BB | 0.35 | 0.6144% | 0.6200% | 1.9354% | 1.8899% | +2.4% |
| BB | 0.45 | 0.6278% | 0.6200% | 2.3857% | 2.3571% | +1.2% |
| B | 0.00 | 3.3629% | 3.3500% | 1.7966% | 1.7994% | -0.2% |
| B | 0.10 | 3.2764% | 3.3500% | 3.0682% | 3.1164% | -1.5% |
| B | 0.20 | 3.3663% | 3.3500% | 4.3458% | 4.2829% | +1.5% |
| B | 0.35 | 3.3790% | 3.3500% | 5.9916% | 6.0081% | -0.3% |
| B | 0.45 | 3.3327% | 3.3500% | 7.1689% | 7.1954% | -0.4% |
**PASS** - default-rate st.dev matches theory within 6%

## 4. Generated datasets: first-year default rate vs. starting average PD
| portfolio | rho | starting avg PD | mean first-year default rate | z-score |
|---|---|---|---|---|
| IG | 0.15 | 0.502% | 0.491% | -0.39 |
| IG | 0.30 | 0.502% | 0.518% | +0.40 |
| IG | 0.45 | 0.502% | 0.502% | -0.00 |
| SG | 0.10 | 2.504% | 2.603% | +1.17 |
| SG | 0.20 | 2.504% | 2.612% | +0.96 |
| SG | 0.35 | 2.504% | 2.439% | -0.41 |
**PASS** - first-year default rate matches the starting average PD

## 4b. Generated datasets: 30-year cumulative defaults vs. the matrix power P^30
With D absorbing, the expected number of defaults over 30 years is sum_i n_i * (P^30)[i, D] whatever rho is; rho only changes the spread around it.

| portfolio | rho | expected defaults (matrix) | simulated mean | z-score |
|---|---|---|---|---|
| IG | 0.15 | 26.12 | 25.82 | -1.14 |
| IG | 0.30 | 26.12 | 26.09 | -0.07 |
| IG | 0.45 | 26.12 | 26.20 | +0.18 |
| SG | 0.10 | 61.67 | 61.81 | +0.50 |
| SG | 0.20 | 61.67 | 62.16 | +1.28 |
| SG | 0.35 | 61.67 | 61.55 | -0.23 |
**PASS** - 30-year cumulative defaults match the matrix power

## 5. Bookkeeping of the generated datasets
**PASS** - shape (1000, 30, 3), N_t and k_t whole numbers, N_1 = 100, N_t+1 = N_t - k_t, 0 <= k_t <= N_t, rating counts consistent with defaults, pbar_1 = starting average PD, 0 < pbar_t < 1

## 6a. Q4.2 homogeneous version (N constant, every obligor has PD p)
Pooled over all datasets and years. E[k/N] = p and E[k(k-1)/(N(N-1))] = E[p(Z)^2] = Phi2(a,a;rho), the term that carries rho.

| portfolio | N | mean k/N (p) | z | mean k(k-1)/(N(N-1)) | theory | z |
|---|---|---|---|---|---|---|
| IG | 5 | 0.5140% (0.50%) | +0.74 | 1.000e-04 | 7.610e-05 | +1.11 |
| IG | 10 | 0.4943% (0.50%) | -0.42 | 7.185e-05 | 7.610e-05 | -0.52 |
| IG | 25 | 0.5069% (0.50%) | +0.76 | 7.589e-05 | 7.610e-05 | -0.04 |
| IG | 100 | 0.4924% (0.50%) | -1.35 | 7.112e-05 | 7.610e-05 | -2.06 |
| SG | 5 | 2.5127% (2.50%) | +0.31 | 9.667e-04 | 1.037e-03 | -1.07 |
| SG | 10 | 2.4603% (2.50%) | -1.31 | 9.763e-04 | 1.037e-03 | -1.61 |
| SG | 25 | 2.4996% (2.50%) | -0.02 | 1.035e-03 | 1.037e-03 | -0.07 |
| SG | 100 | 2.5111% (2.50%) | +0.75 | 1.054e-03 | 1.037e-03 | +1.08 |
**PASS** - shape (1000, 30, 3), N_t = N, pbar_t = p, default rate and default pairs match p and rho

## 6b. Q4.2 migration version (Q1 model with N obligors)
| portfolio | N | starting avg PD | first-year default rate | z | 30-yr defaults (P^30) | simulated | z |
|---|---|---|---|---|---|---|---|
| IG | 5 | 0.790% | 0.660% | -1.12 | 1.52 | 1.48 | -1.34 |
| IG | 10 | 0.470% | 0.380% | -1.41 | 2.56 | 2.64 | +1.77 |
| IG | 25 | 0.534% | 0.508% | -0.55 | 6.65 | 6.81 | +1.73 |
| IG | 100 | 0.502% | 0.548% | +1.63 | 26.12 | 26.86 | +2.72 |
| SG | 5 | 2.258% | 2.240% | -0.08 | 2.98 | 3.01 | +0.98 |
| SG | 10 | 2.531% | 2.500% | -0.18 | 6.19 | 6.25 | +1.00 |
| SG | 25 | 2.476% | 2.532% | +0.47 | 15.36 | 15.46 | +1.02 |
| SG | 100 | 2.504% | 2.446% | -0.79 | 61.67 | 61.39 | -0.97 |
**PASS** - shape (1000, 30, 3), N_1 = N, N_t+1 = N_t - k_t, pbar_1 = starting average PD, first-year default rate and 30-year defaults match the matrix

**Overall: ALL CHECKS PASSED**
