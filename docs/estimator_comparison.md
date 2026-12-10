# Q4.1–Q4.2: estimator comparison

The direct Vasicek experiment follows lecture slides 243–248. Given independent standard normal systematic factors Z, generate conditional default probabilities X = Phi((Phi inverse(p) - sqrt(rho) Z)/sqrt(1-rho)). These are latent continuous probabilities, not realized finite-portfolio default fractions.

## Estimators

- DMM: estimate p by the sample mean of X; solve E[X²] = Phi_2(Phi inverse(p), Phi inverse(p); rho) using the empirical second raw moment.
- IMM: transform Y = Phi inverse(X), estimate its mean m and variance v (denominator n), then recover rho = v/(1+v) and p = Phi(m/sqrt(1+v)).
- QBE: estimate normal location and scale from the empirical first and third quartiles of Y, using linear interpolation, then apply the same inverse mapping.
- MLE: for continuous X the Jacobian is parameter independent, so normal MLE on Y is exactly IMM.

## Design and interpretation

Q4.1 uses 100 independent datasets of length 30 per portfolio/correlation scenario, matching the number of annual observations and Monte Carlo repetitions of Q1. Compare the three direct estimators to Q1's Markov count MLE; they use different data-generating mechanisms, so this is not a same-data estimator ranking.

Q4.2 uses the existing 1,000 continuous datasets for each portfolio and sample length (5, 10, 25, 100). This reproduces the lecture experiment. The professor clarified that N denotes number of obligors in the project; the original continuous lecture example instead varies observation count. Accordingly the Q4.2 comparison here is explicitly a lecture-replication benchmark, not a claim that these are finite-obligor count estimates. the finite-portfolio experiment below supplies the professor’s requested obligor sizes.

St.Error is RMSE relative to the true parameter; SD uses the sample standard deviation across replications; MCSE is SD divided by the square root of the number of replications.

## Numerical checks

The independent bivariate normal CDF benchmark agrees with the DMM second-moment formula; DMM moment residuals and parameter bounds pass; IMM equals continuous MLE, and all 16 pre-existing MLE summary rows reproduce. See results/comparison/validation.txt and Presentation_tables.md.

IMM/MLE has lower correlation RMSE than DMM and QBE in all eight direct Q4.2 scenarios. The correlation RMSE declines with sample length for each estimator in these experiments.

## Primary finite-obligor experiment (professor's definition of N)

Q42_finite_obligors.csv uses the existing homogeneous portfolios, with replacement, 1,000 datasets per N and 30 annual observations per dataset. No new simulations were necessary. This is a distinct count-data experiment; it does not reproduce the exact continuous estimators.

- PD for count MLE and factorial DMM is total defaults divided by total exposure.
- Count MLE integrates the conditional binomial probability with 512-node Gaussian quadrature, maximizing on a grid from 0 to 0.99 in increments of 0.005. The cap and grid resolution are explicit numerical design choices.
- DMM matches the factorial moment E[k(k-1)/(N(N-1))], which removes conditional binomial sampling noise. Infeasible sample moments are mapped to the correlation boundary.
- IMM and QBE use the continuity-corrected fraction (k+0.5)/(N+1) to avoid infinite probit values. These are heuristic adaptations and may be biased, especially for small portfolios.
- All-zero and all-default paths cannot identify rho with the empirical plug-in PD; their rho estimates are excluded for all four methods. The valid column reports the number of estimates contributing to each statistic. PD statistics retain all paths.

These results should be interpreted alongside the continuous lecture benchmark, not pooled with it.
