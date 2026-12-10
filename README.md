# Credit Risk Management | Final Group Project

Fordham University · MS in Quantitative Finance · Fall 2026

A Monte Carlo study of correlated credit defaults, rating migration and asset-correlation estimation using a one-factor Gaussian credit model.

## Repository layout

| Directory | Contents |
|---|---|
| [simulation/src](simulation/src) | Rating transition model, Monte Carlo simulation, Q3 diagnostics and validation |
| [estimation/src](estimation/src) | Maximum-likelihood estimation, likelihood curves and numerical checks |
| [data](data) | Shared synthetic input datasets, with a data dictionary |
| [results/simulation](results/simulation) | Simulation diagnostic figures and tables |
| [results/estimation](results/estimation) | Q1 estimates, Q2 likelihood curves and Q4.2 MLE results |
| [docs](docs) | Estimation methodology, assumptions and validation notes |

## Reproduce the results

Python 3 with NumPy, SciPy, pandas and Matplotlib is required.

```bash
python -m pip install -r requirements.txt
python run_all.py
```

To validate the committed results without rerunning the full MLE fit:

```bash
python run_all.py --validate-only
```

## Results

- [Q1 summary](results/estimation/Q1_summary.csv)
- [Presentation tables](results/estimation/Presentation_tables.md)
- [Q4.2 MLE summary](results/estimation/Q42_MLE_summary.csv)
- [Simulation validation](results/validation_simulation/validation_report.md)

## Methodology and scope

Q1 fits the correlation parameter on the first 100 simulated paths for each portfolio and correlation scenario, using annual rating-implied expected PD. Q4.2 includes the original continuous Vasicek lecture-replication samples; alternative finite-portfolio simulations are retained separately. See the [methodology](docs/estimation.md) for limitations and the distinction between sample length and portfolio size.

Simulation contribution: Yichen. MLE contribution: Anjali. Q4.1 and remaining moment/quantile estimator comparisons are pending the third contribution. All datasets are synthetic.
