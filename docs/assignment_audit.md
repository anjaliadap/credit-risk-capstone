# Assignment compliance and conclusions

Sources: five-page final project handout, professor's clarifications on initial rating mix, N, conditional probability and empirical PD, and lecture slides 238–248.

## Requirement-by-requirement reconciliation

| Requirement | Implementation | Verification |
|---|---|---|
| Initial 100 obligors, IG target 0.5%, SG target 2.5% | 89 BBB + 11 B; 31 BB + 69 B | 0.502% and 2.504%, within 0.004 percentage points; professor explicitly allowed choice of mix |
| Historical S&P 1981–2024 RTM | All 56 entries transcribed; row normalization for published rounding; default absorbing | Independent comparison of all cells and reconstructed threshold intervals |
| 30 years, 1,000 Monte Carlo histories | Six scenarios, 1,000 histories each | 180,000 annual records; independent reconciliation of counts and rating-implied PD |
| Shared Gaussian factor / idiosyncratic draws | Independent year/path factors; shared across obligors within year | Marginal rating and default-rate dispersion tests vs theory; 30-year matrix power |
| Q1: 100 simulated datasets in each scenario | First 100 of 1,000, six scenarios | All 600 fits independently re-optimized; original output reproduced |
| Q1: PD function and likelihood | Annual rating-implied PD, conditional binomial mixture, log likelihood sum | Independent quadratures and binomial limit; empirical pooled PD sensitivity reported separately |
| Q1: required statistics | Mean, SD, score, observed Fisher information, model SE, success ratio | Summary reconciliation; separate RMSE and Monte Carlo SE supplied |
| Q2: likelihood graphs for 10 samples | First ten for each of six scenarios; normalized log likelihood, fitted rho labels | Six figures, common true-rho marker |
| Q3: bias, dispersion, convergence | See answers below | Actual path results, boundary conditions and simulation diagnostics |
| Q4.1: uniform draws, T=30 | 100 independent continuous Vasicek samples for each scenario | Exact slide formulas; three paired tables |
| Q4.2: N=5,10,25,100 obligors | Homogeneous count experiment with 1,000 replications, T=30, per scenario | Four methods, both parameters, actual obligor sizes and valid-count denominator |
| Q4.2: lecture comparison | Separate continuous sample-length benchmark, 1,000 replications | Exact slide 243–245 estimators; 8,000 samples; MLE equals IMM |
| Accuracy and bias comparison | Q4.1 matched scenario summary and Q4.2 paired tables | RMSE and bias from known inputs |

## Formula and interpretation decisions

- The assignment p.1 rating intervals appear to rank high latent scores as worse while using tail probabilities; this is inconsistent with its p.2 conditional PD formula. We use the conventional low-score default threshold, which exactly reproduces all RTM cells and the specified conditional PD. Reversing the sign of all Gaussian factors leaves the unconditional joint law unchanged.
- The handout p.3 writes the IMM variance in an inconsistent form, but slides 243–245 and its own inverse formula imply variance rho/(1-rho). We use this correct identity.
- For Q1, annual PD is computed from surviving ratings before migration (known to the simulated portfolio), not from realized same-year default fractions. The binomial likelihood is the assignment's homogeneous approximation even though the portfolio is heterogeneous. The exact heterogeneous conditional distribution would be Poisson-binomial. The pooled empirical rate sensitivity uses total defaults over total obligor-years and does not replace the primary annual-PD specification; one no-default path cannot identify correlation using p=0. See Q1_empirical_pd_sensitivity.csv.
- The professor specified N as obligor count, whereas slide 246 varies the number of continuous default-probability observations. Q4.2 presents actual N as primary and continuous sample size as a clearly identified separate lecture benchmark. The homogeneous finite experiment assumes replacement, so a fixed starting p and N are meaningful. A migrating portfolio instead has changing PD and survivors.
- Q4.1 follows the explicit T=30 independent uniform draw requirement, interpreting 100 as the number of independent replications. No separate N-obligor simulation is needed for a direct draw from the continuous distribution.
- Q4.2 count MLE estimates p by the observed pooled default rate and optimizes rho. Direct continuous MLE estimates both jointly, matching IMM exactly, as slide 244 states. The finite transformations are continuity-corrected adaptations, not exact continuous estimators; the DMM factorial moment corrects finite-count binomial noise. Quartile choices for QBE are 25% and 75%, which the lecture leaves open.
- Q1 St.Error is inverse-square-root observed information for successful interior fits; Q4 St.Error is estimation RMSE, as in the lecture comparison. Neither is the same as Monte Carlo standard error of a mean.

## Q3 answers

| Portfolio | True rho | Mean rho | Bias | SD | Mean model SE | Interior success |
|---|---:|---:|---:|---:|---:|---:|
| IG | 0.15 | 0.0729 | -0.0771 | 0.0692 | 0.0706 | 82% |
| IG | 0.30 | 0.1699 | -0.1301 | 0.0967 | 0.0933 | 100% |
| IG | 0.45 | 0.2472 | -0.2028 | 0.1528 | 0.1066 | 98% |
| SG | 0.10 | 0.0517 | -0.0483 | 0.0365 | 0.0398 | 92% |
| SG | 0.20 | 0.1062 | -0.0938 | 0.0508 | 0.0514 | 100% |
| SG | 0.35 | 0.2158 | -0.1342 | 0.0788 | 0.0749 | 100% |

1. All six mean correlation estimates are materially below the true population values, consistent with the downward bias discussed on slide 240. This is not proof of a single cause: rare defaults, finite 30-year histories, and the heterogeneous-to-homogeneous likelihood approximation can all matter. Empirical pooled-PD sensitivity also yields downward bias in all six scenarios.
2. Across independent datasets, the SD ranges from 0.0365 to 0.1528. Mean interior model SE ranges from 0.0398 to 0.1066. At comparable scenarios the lower-PD IG portfolios have more zero-default years (51–63% versus 25–41% for SG) and less default information. SG correlation levels are not identical to IG levels, so this comparison also reflects different true rho.
3. Of 600 fits, 572 (95.33%) satisfy the interior score and positive information criteria. The other 28 are constrained optima (27 at zero, one at 0.99), not demonstrated numerical optimizer failures. One IG high-correlation path has no defaults, causing weak identification and an upper-bound optimum with the annual expected PD. The independent optimizer confirmed all 600 constrained maxima. Do not report 28 numerical failures; report 28 nonregular/boundary estimates and zero detected numerical failures. Score, Fisher information and model SE are aggregated over regular interior fits only.

## Q4 conclusions

In Q4.1, IMM has the lowest correlation RMSE for every scenario, and all three direct estimators beat the Markov MLE in RMSE. This does not establish a universal ranking: the continuous experiment observes latent conditional probabilities, whereas Markov MLE observes noisy finite default counts with migration.

For the continuous Q4.2 lecture benchmark, the exact MLE/IMM result is the most efficient among these methods by correlation RMSE in all eight scenarios. The estimation error falls with increasing observation count. DMM and QBE rankings vary across parameter settings, so the lecture's qualitative ranking should not be asserted universally.

For the actual obligor-count experiment, small N creates sparse default data. At IG N=5, 468 of 1,000 paths have no defaults and cannot identify rho using empirical PD. At N=100 every path identifies a plug-in PD strictly between zero and one. The smoothed IMM/QBE transforms materially overstate PD for small portfolios; for example IG N=5 mean smoothed IMM PD is 8.75% against 0.5%. QBE often produces zero correlation when both quartiles coincide. Increasing N generally reduces the finite-count errors, but the ranking differs from the direct continuous experiment. Report the exclusion rate explicitly and do not confuse the conditional RMSE among identifiable paths with an unconditional risk measure.

## Reproduction

Run `python run_all.py` to regenerate everything; `python audit/triple_check.py` independently checks the matrix, annual PDs, all 600 MLE optima and continuous method equations. `python audit/pd_sensitivity.py` regenerates the alternate pooled-PD sensitivity. See the independent audit and assignment-format tables in results/comparison.
