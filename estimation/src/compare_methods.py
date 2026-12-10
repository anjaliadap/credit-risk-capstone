"""Complete Q4.1 and Q4.2 using the continuous Vasicek lecture experiment."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri
from scipy.stats import multivariate_normal

from mle import vasicek_mle
from moment_methods import dmm, imm, qbe, second_moment

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "comparison"
METHODS = {"MLE": vasicek_mle, "DMM": dmm, "IMM": imm, "QBE": qbe}
SCENARIOS = {"IG": (0.005, (0.15, 0.30, 0.45)),
             "SG": (0.025, (0.10, 0.20, 0.35))}


def simulate(p, rho, repetitions, length, seed):
    """Inverse transform using independently drawn uniform variates."""
    u = np.random.default_rng(seed).uniform(size=(repetitions, length))
    return ndtr((ndtri(p) - np.sqrt(rho) * ndtri(u)) / np.sqrt(1 - rho))


def summarize(x, portfolio, p, rho, question):
    assert np.all((x > 0) & (x < 1))
    rows = []
    fits = {name: method(x) for name, method in METHODS.items()}
    np.testing.assert_allclose(fits["MLE"], fits["IMM"], atol=1e-14)
    pd_dmm, rho_dmm = fits["DMM"]
    np.testing.assert_allclose(second_moment(pd_dmm, rho_dmm),
                               (x**2).mean(axis=1), atol=1e-11)
    for name, (p_hat, rho_hat) in fits.items():
        assert np.all((p_hat > 0) & (p_hat < 1))
        assert np.all((rho_hat >= 0) & (rho_hat < 1))
        for parameter, estimates, true in [("PD", p_hat, p), ("rho", rho_hat, rho)]:
            rows.append(dict(question=question, portfolio=portfolio, n=x.shape[1],
                             repetitions=len(x), method=name, parameter=parameter,
                             true=true, mean=estimates.mean(),
                             sd=estimates.std(ddof=1),
                             rmse=np.sqrt(np.mean((estimates - true)**2)),
                             mc_se=estimates.std(ddof=1)/np.sqrt(len(x)),
                             bias=estimates.mean()-true))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # Check the equal-threshold identity independently against SciPy's CDF.
    for p in (0.005, 0.025):
        for r in (0, .1, .3, .45, .8):
            h = ndtri(p)
            ref = multivariate_normal.cdf([h, h], cov=[[1, r], [r, 1]])
            np.testing.assert_allclose(second_moment(p, r), ref, atol=1e-6)
    q41, q42 = [], []
    for idx, (port, (p, correlations)) in enumerate(SCENARIOS.items(), 1):
        for rho in correlations:
            x = simulate(p, rho, 100, 30, [20261210, 41, idx, round(rho*1000)])
            q41.extend(summarize(x, port, p, rho, "Q4.1"))
        for n in (5, 10, 25, 100):
            x = np.load(ROOT / "data" / "continuous_vasicek" / f"vasicek_{port}_n{n}.npy")
            assert x.shape == (1000, n)
            q42.extend(summarize(x, port, p, correlations[0], "Q4.2"))
    a, b = pd.DataFrame(q41), pd.DataFrame(q42)
    old = pd.read_csv(ROOT / "results" / "estimation" / "Q42_MLE_summary.csv")
    new = b[b.method == "MLE"].merge(old, on=["portfolio", "n", "parameter"])
    assert len(new) == 16
    for field in ("mean", "sd", "rmse"):
        np.testing.assert_allclose(new[field+"_x"], new[field+"_y"], atol=1e-14)
    a.to_csv(OUT / "Q41_summary.csv", index=False)
    b.to_csv(OUT / "Q42_summary.csv", index=False)
    q1 = pd.read_csv(ROOT / "results" / "estimation" / "Q1_summary.csv")
    q1 = q1.rename(columns={"rho_true":"true", "mean_rho":"mean", "sd_rho":"sd"})
    q1["method"] = "Markov MLE"
    q1["n"] = 30
    q1["repetitions"] = 100
    columns = ["portfolio","true","method","mean","sd","rmse","n","repetitions"]
    combined = pd.concat([q1[columns], a[(a.parameter=="rho") & (a.method!="MLE")][columns]])
    combined.to_csv(OUT / "Q41_markov_comparison.csv", index=False)
    lines = ["# Q4.1: correlation estimates (100 samples, T=30)",
             "St.Error = RMSE; SD uses denominator M-1.",
             "| Portfolio | True rho | Method | Mean | SD | St.Error |",
             "|---|---:|---|---:|---:|---:|"]
    for r in combined.sort_values(["portfolio","true","method"]).itertuples():
        lines.append(f"| {r.portfolio} | {r.true:.2f} | {r.method} | {r.mean:.5f} | {r.sd:.5f} | {r.rmse:.5f} |")
    for (port, parameter), group in b.groupby(["portfolio","parameter"]):
        lines += ["", f"## Q4.2: {port} {parameter} (1,000 samples)",
                  "| Sample length | Method | Mean | SD | St.Error |",
                  "|---:|---|---:|---:|---:|"]
        for r in group.itertuples():
            lines.append(f"| {r.n} | {r.method} | {r.mean:.6f} | {r.sd:.6f} | {r.rmse:.6f} |")
    (OUT / "Presentation_tables.md").write_text("\n".join(lines)+"\n")
    (OUT / "validation.txt").write_text(
        "PASS: independent bivariate CDF checks; DMM moment residuals; parameter bounds; "
        "MLE/IMM equality; all 16 pre-existing MLE summary rows reproduced.\n")
    print("Q4.1 and Q4.2 comparisons complete; all checks passed.")


if __name__ == "__main__":
    main()
