# Part 2 — MLE estimation (Anjali)
From the repository root: run `python estimation/src/run.py`, then `python estimation/src/validate.py` and `python estimation/src/tables.py`.
Dependencies: numpy, scipy, pandas, matplotlib. Input data are unchanged Yichen's V2 chains and original continuous Q4.2 files. Q1 uses paths 1–100 of each scenario; Q4.2 uses all 1000 samples.

## Method
Q1 follows assignment p.2 and lecture slides 238–241. For each year use the third column (start-of-year rating-implied expected PD), not the realized k/N or baseline PD. Conditional on z, approximate the default count by a binomial with common conditional probability Phi((Phi^-1(pbar_t)-sqrt(rho)*z)/sqrt(1-rho)). Integrate over z using 128-node Gauss-Hermite quadrature in log space for the initial search; all fits are refined with 256 nodes and adaptive integration above 0.9; sum annual log likelihoods. Search rho in [0, 0.99], including boundaries, using a grid and local bounded optimization. Score is the numerical first derivative of log likelihood; Fisher information column uses observed information (negative second derivative). Model SE = 1/sqrt(observed information) for interior positive-curvature estimates. A successful interior fit requires distance > 1e-4 from the bounds, positive curvature and absolute score < 0.01. Boundary fits are valid constrained estimates, not necessarily numerical failures. Means, SD and RMSE include all paths; score, information and model SE average successful interior fits only. MC SE is SD/sqrt(M). RMSE uses the true rho. Plot curves normalized to each fitted maximum, with labels for first ten paths per scenario (six plots).

The heterogeneous portfolio induces a Poisson-binomial conditional count distribution, not an exact homogeneous binomial. Averaging ratings before the nonlinear conditional PD function is an approximation required by the assignment likelihood. This, finite samples, rare defaults and survivor composition can explain bias; the results alone do not establish each cause. A fixed or pooled empirical PD would be a different specification. Slide 238 distinguishes expected PD from observed default rate; the provided expected PD is used as the primary interpretation.

## Q4.2
Replicate slides 243–248 using original direct continuous Vasicek samples, not discrete k/N. Let y=Phi^-1(x), mu=mean(y), v=mean((y-mu)^2). Then p=Phi(mu/sqrt(1+v)), rho=v/(1+v). This is exactly IMM and the joint continuous Vasicek MLE because the transformation Jacobian is parameter independent. The professor's email describes N as obligor count, whereas slide 246 treats n as the number of observations. These tables are the direct lecture replication, not a finite-portfolio count experiment; the distinction is documented in the comparison methodology. Q4.2 'St.Error' is reported as RMSE in line with the provided lecture table interpretation. SD uses ddof=1. The other estimators and Q4.1 are documented in [estimator comparison](estimator_comparison.md).

## Deliverables
- Q1_summary.csv: all required statistics, plus RMSE and MC SE.
- Q1_*_paths.csv: per-path results and diagnostic status; dataset numbers are one-based.
- Q2_*.png: first ten likelihood curves for each scenario.
- Q42_MLE_summary.csv and Q42_*_paths.csv: MLE rows and underlying estimates.
- quadrature_checks.csv and validation.txt: numerical checks.
- estimation/src/mle.py: reusable loglik(N,k,pbar,rho) and vasicek_mle(x).

## Results
All six mean Markov-chain estimates fall below the true correlations. All non-success statuses are boundary estimates. The SG estimates are less dispersed than IG at comparable true correlation, consistent with more frequent defaults. Direct continuous Vasicek estimation shows the expected decrease in RMSE with sample length and notably less downward bias at n=100. MLE and IMM must agree if both use these same observations and divide variance by n.
