"""Transition matrix, CreditMetrics thresholds and the one-year rating step.

Convention (CLAUDE.md §3.3): low X = worse. D occupies the lowest interval.
For a starting rating i the cut-points on X are, from low to high,
    Phi^-1(p_iD), Phi^-1(p_iD + p_iCCC), ..., Phi^-1(p_iD + ... + p_iAA)
and X above the last cut-point means AAA.
"""
import numpy as np
from scipy.stats import norm

from config import RATINGS, TRANSITION_PCT

D = RATINGS.index("D")          # 7
N_STATES = len(RATINGS)          # 8


def transition_matrix():
    """(7, 8) one-year transition probabilities, each row normalised to sum to 1."""
    P = np.asarray(TRANSITION_PCT, dtype=float) / 100.0
    return P / P.sum(axis=1, keepdims=True)


def one_year_pd(P=None):
    """(8,) one-year default probability by current rating; D itself gets 0 (it has left)."""
    P = transition_matrix() if P is None else P
    return np.append(P[:, D], 0.0)


def thresholds(P=None):
    """(8, 7) ascending cut-points on X for each current rating.

    Row i, column k is the upper edge of bucket k, where bucket 0 = D, 1 = CCC, ..., 6 = AA
    and bucket 7 (above every cut-point) = AAA. With b = number of cut-points below X,
    the new rating index is 7 - b. Row 7 (already in default) is all +inf, so b = 0 and
    the obligor stays in D.
    """
    P = transition_matrix() if P is None else P
    thr = np.full((N_STATES, N_STATES - 1), np.inf)
    for i in range(P.shape[0]):
        worse_or_equal = np.cumsum(P[i, ::-1])[:-1]          # P(new <= D), P(new <= CCC), ...
        # probability of ending strictly better than bucket k, summed from the AAA side so
        # that rows with exact zeros give exactly 0 (and the cut-point becomes +inf)
        strictly_better = np.array([P[i, : D - k].sum() for k in range(N_STATES - 1)])
        cut = norm.ppf(np.clip(worse_or_equal, 0.0, 1.0))
        cut[strictly_better == 0.0] = np.inf
        thr[i] = cut
    return thr


def step(ratings, z, eps, rho, thr):
    """Move every obligor forward one year.

    ratings : (M, N) int, current ratings (7 = already defaulted)
    z       : (M,)   systematic factor, one per simulated world per year
    eps     : (M, N) idiosyncratic factors
    returns   (M, N) new ratings
    """
    x = np.sqrt(rho) * z[:, None] + np.sqrt(1.0 - rho) * eps
    b = (x[..., None] > thr[ratings]).sum(axis=-1)
    return (D - b).astype(ratings.dtype)
