"""Simulate the 6 Markov-chain datasets (CLAUDE.md §5 step 2).

Output per (portfolio, rho):
  data/chains/chain_{IG|SG}_rho{rho}.npy   float64 (M, T, 3): [..., 0] = N_t, [..., 1] = k_t,
      [..., 2] = pbar_t = average one-year PD of the obligors alive at the start of year t
      (from their ratings; slide 238 "Default probabilities"). N_t and k_t are whole numbers.
  data/diagnostics/diag_{IG|SG}_rho{rho}.npz  extra arrays for Q3 (see save_diagnostics)

Run:  python code/simulate.py
"""
import numpy as np

import config as C
from ratings import D, N_STATES, RATINGS, one_year_pd, step, thresholds


def initial_ratings(composition, n_obligors):
    init = np.concatenate([np.full(cnt, RATINGS.index(r)) for r, cnt in composition.items()])
    if init.size != n_obligors:
        raise ValueError(f"composition has {init.size} obligors, expected {n_obligors}")
    return init.astype(np.int8)


def rating_counts(ratings):
    """(M, N) ratings -> (M, 8) number of obligors in each state."""
    return (ratings[..., None] == np.arange(N_STATES)).sum(axis=1)


def simulate_chain(init, rho, m, t_years, rng, thr):
    """Simulate m independent 30-year histories of one portfolio.

    Returns
      nk     (m, T, 2)    N_t = alive at start of year t, k_t = defaults during year t
      counts (m, T+1, 8)  rating distribution at the start of each year (t = 0..T)
      z      (m, T)       systematic factor drawn for each year
    """
    n = init.size
    ratings = np.tile(init, (m, 1))
    nk = np.zeros((m, t_years, 2), dtype=np.int64)
    counts = np.zeros((m, t_years + 1, N_STATES), dtype=np.int16)
    z_all = np.zeros((m, t_years))
    counts[:, 0] = rating_counts(ratings)
    for t in range(t_years):
        z = rng.standard_normal(m)
        eps = rng.standard_normal((m, n))
        alive = ratings < D
        new = step(ratings, z, eps, rho, thr)
        nk[:, t, 0] = alive.sum(axis=1)
        nk[:, t, 1] = (alive & (new == D)).sum(axis=1)
        ratings = new
        counts[:, t + 1] = rating_counts(ratings)
        z_all[:, t] = z
    return nk, counts, z_all


def diagnostics(nk, counts):
    """Per-path quantities for Q3."""
    pd_by_rating = one_year_pd()                                   # (8,)
    alive = counts[:, :-1, :D].sum(axis=-1)                         # (m, T) = N_t
    expected_defaults = (counts[:, :-1, :] * pd_by_rating).sum(-1)  # (m, T)
    with np.errstate(invalid="ignore", divide="ignore"):
        avg_pd = np.where(alive > 0, expected_defaults / alive, np.nan)
    k = nk[..., 1]
    return {
        "avg_pd": avg_pd,                               # mean one-year PD of survivors, start of year t
        "total_defaults": k.sum(axis=1),                 # defaults over 30 years, per path
        "zero_default_year_frac": (k == 0).mean(axis=1),  # share of years with no default, per path
    }


def run_all(verbose=True):
    thr = thresholds()
    C.CHAIN_DIR.mkdir(parents=True, exist_ok=True)
    C.DIAG_DIR.mkdir(parents=True, exist_ok=True)
    for name, spec in C.PORTFOLIOS.items():
        init = initial_ratings(spec["composition"], C.N_OBLIGORS)
        for rho in spec["rhos"]:
            rng = np.random.default_rng(C.chain_seed(name, rho))
            nk, counts, z = simulate_chain(init, rho, C.M_SIMS, C.T_YEARS, rng, thr)
            diag = diagnostics(nk, counts)
            # handed to Person 2: float64 (M, T, 3) = (N_t, k_t, pbar_t); N_t, k_t are whole numbers
            chain = np.concatenate([nk.astype(float), diag["avg_pd"][..., None]], axis=-1)
            np.save(C.CHAIN_DIR / C.chain_filename(name, rho), chain)
            np.savez_compressed(
                C.DIAG_DIR / f"diag_{name}_rho{rho:.2f}.npz",
                rating_counts=counts, z=z, seed=np.array(C.chain_seed(name, rho)), **diag,
            )
            if verbose:
                k = nk[..., 1]
                print(f"{name} rho={rho:.2f}: mean defaults/path={k.sum(1).mean():6.2f}  "
                      f"mean N_30={nk[:, -1, 0].mean():6.1f}  "
                      f"zero-default years={diag['zero_default_year_frac'].mean():.1%}")


if __name__ == "__main__":
    run_all()
