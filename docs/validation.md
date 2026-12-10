# Assembly checks

- All Python source compiled successfully.
- Simulation runner completed and produced its validation report and Q3 diagnostic plots.
- All six regenerated Markov-chain arrays matched the estimation input copies exactly.
- All eight continuous Vasicek datasets were reproduced from their original seeds within numerical tolerance.
- The existing fitted results passed the estimation validation script (binomial limit, quadrature convergence, adaptive integration and normal MLE checks).
- Full estimation results were retained from the completed Part 2 run; the combined orchestration script was not rerun end-to-end during assembly.

## Triple-check audit

The combined full simulation/estimation runner was subsequently executed end-to-end, reproducing the original committed data and primary estimates. A separate independent Gauss–Legendre quadrature optimizer checks all 600 Markov MLE paths rather than merely reusing the original Gauss–Hermite integration. See [assignment audit](assignment_audit.md), [independent audit](../results/comparison/independent_audit.md), and [assignment-format tables](../results/comparison/Assignment_tables.md).
