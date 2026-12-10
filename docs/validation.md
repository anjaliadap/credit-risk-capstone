# Assembly checks

- All Python source compiled successfully.
- Simulation runner completed and produced its validation report and Q3 diagnostic plots.
- All six regenerated Markov-chain arrays matched the estimation input copies exactly.
- All eight continuous Vasicek datasets were reproduced from their original seeds within numerical tolerance.
- The existing fitted results passed the estimation validation script (binomial limit, quadrature convergence, adaptive integration and normal MLE checks).
- Full estimation results were retained from the completed Part 2 run; the combined orchestration script was not rerun end-to-end during assembly.
