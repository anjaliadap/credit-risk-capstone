# Independent numerical audit

## Part 1
- PASS: independent transcription of all 56 RTM cells; normalized row totals and exact inverse-threshold interval probabilities.
- PASS: all 180,000 annual portfolio records reconciled to survivor rating counts and PDs; max PD difference 5.55e-17.

## Part 2
- PASS: independently re-optimized all 600 paths using Gauss–Legendre quadrature and a global grid; max likelihood discrepancy 0.000108, maximum optimality gap 3.86e-09, max rho difference 1.42e-05.
- PASS: max independent interior score 0.000545; 27 lower-bound and 1 upper-bound optima satisfy the one-sided conditions.
- PASS: all six Q1 summary rows reconcile to underlying estimates, including RMSE and success ratio.

## Part 3
- PASS: all 8,600 continuous datasets independently satisfy DMM second moment (max error 3.75e-15), IMM transformed moments and QBE quantile equations (max error 2.22e-15).
- PASS: independent finite-binomial grid optimization on 40 representative paths (max log-likelihood gap 0); all eight scenario valid-count denominators verified; 512 vs 768-node grid estimates max difference 0 across all identifiable paths.

All independent audit assertions passed.
