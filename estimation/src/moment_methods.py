"""Vasicek estimators from lecture slides 243–245.

All estimators take continuous conditional default probabilities, not counts.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri, owens_t


def second_moment(p, rho):
    """Equal-threshold bivariate normal CDF via Owen's T function."""
    h = ndtri(p)
    return p - 2 * owens_t(h, np.sqrt((1 - rho) / (1 + rho)))


def dmm(x):
    """Direct matching of first and second raw moments."""
    p = np.mean(x, axis=-1)
    m2 = np.mean(x**2, axis=-1)
    rho = np.array([
        brentq(lambda r: second_moment(pi, r) - mi, 0, 1, xtol=1e-12)
        if mi > pi**2 + 1e-15 else 0.0
        for pi, mi in zip(p, m2)
    ])
    return p, rho


def imm(x):
    """Indirect moment matching, using population-denominator variance."""
    y = ndtri(x)
    mu, var = y.mean(axis=-1), y.var(axis=-1)
    return ndtr(mu / np.sqrt(1 + var)), var / (1 + var)


def qbe(x, alpha=(0.25, 0.75)):
    """Fit two transformed sample quantiles (linear interpolation)."""
    y = ndtri(x)
    q1, q2 = np.quantile(y, alpha, axis=-1, method="linear")
    z1, z2 = ndtri(alpha)
    sigma = (q2 - q1) / (z2 - z1)
    mu = q1 - sigma * z1
    var = sigma**2
    return ndtr(mu / np.sqrt(1 + var)), var / (1 + var)
