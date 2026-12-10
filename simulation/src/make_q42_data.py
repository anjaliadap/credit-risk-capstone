"""Generate the Q4.2 datasets: portfolios of N = 5, 10, 25, 100 obligors.

N is the number of obligors (professor, 2026-12-09). Two versions, so the team can pick one:

  homog  Every obligor has one-year PD p every year, all sharing the yearly factor Z_t.
         Defaulted names are replaced, so N_t = N in every year. Given Z_t,
         k_t ~ Binomial(N, p(Z_t)) with p(Z) = Phi[(Phi^-1(p) - sqrt(rho) Z) / sqrt(1 - rho)];
         this is the same as drawing each obligor's X and comparing it with Phi^-1(p).
  migr   Same model as Q1 (rating migration with the transition matrix, defaults leave the
         portfolio), with N obligors drawn from Q1's two ratings (config.Q42_MIGR_MIX).

Parameters: IG p = 0.5%, rho = 15%; SG p = 2.5%, rho = 10%. 1000 datasets x 30 years each.

Output: data/finite_portfolio/q42_{homog|migr}_{IG|SG}_N{n}.npy, float64 (1000, 30, 3), the same
layout as the Q1 chains: [..., 0] = N_t, [..., 1] = k_t, [..., 2] = pbar_t.
  homog: pbar_t = p (the true value).
  migr:  pbar_t = average one-year PD of the survivors at the start of year t (NaN if N_t = 0).

Run:  python code/make_q42_data.py
"""
import numpy as np
from scipy.stats import norm

import config as C
from ratings import thresholds
from simulate import diagnostics, initial_ratings, simulate_chain


def conditional_pd(p, rho, z):
    return norm.cdf((norm.ppf(p) - np.sqrt(rho) * z) / np.sqrt(1 - rho))


def homogeneous(p, rho, n, m, t_years, rng):
    z = rng.standard_normal((m, t_years))
    k = rng.binomial(n, conditional_pd(p, rho, z))
    return np.stack([np.full((m, t_years), float(n)), k.astype(float),
                     np.full((m, t_years), p)], axis=-1)


def migrating(composition, n, rho, m, t_years, rng, thr):
    nk, counts, _ = simulate_chain(initial_ratings(composition, n), rho, m, t_years, rng, thr)
    avg_pd = diagnostics(nk, counts)["avg_pd"]
    return np.concatenate([nk.astype(float), avg_pd[..., None]], axis=-1)


def run_all(verbose=True):
    C.Q42_DIR.mkdir(parents=True, exist_ok=True)
    for old in C.Q42_DIR.glob("vasicek_*.npy"):      # withdrawn files (N read as sample length)
        old.unlink()
    thr = thresholds()
    for name, par in C.Q42_PARAMS.items():
        p, rho = par["p"], par["rho"]
        for n in C.Q42_SIZES:
            for version in C.Q42_VERSIONS:
                rng = np.random.default_rng(C.q42_seed(version, name, n))
                if version == "homog":
                    data = homogeneous(p, rho, n, C.Q42_M, C.Q42_T, rng)
                else:
                    data = migrating(C.Q42_MIGR_MIX[name][n], n, rho, C.Q42_M, C.Q42_T, rng, thr)
                np.save(C.Q42_DIR / C.q42_filename(version, name, n), data)
                if verbose:
                    k = data[..., 1]
                    print(f"{version:5s} {name} N={n:3d}: mean default rate year 1 = "
                          f"{(k[:, 0] / data[:, 0, 0]).mean():.3%}, zero-default years = "
                          f"{(k == 0).mean():.0%}")


if __name__ == "__main__":
    run_all()
