"""Validation checks for the simulator and the generated data (CLAUDE.md §5 step 3).

Writes results/validation_simulation/validation_report.md and exits with status 1 if any check fails.
Run:  python code/validate.py            (all checks; data checks are skipped if data is missing)
"""
import sys

import numpy as np
from scipy.stats import norm

import config as C
from ratings import D, N_STATES, RATINGS, one_year_pd, step, thresholds, transition_matrix
from simulate import initial_ratings

Z_MAX = 4.5          # |z-score| above this fails (about 150 cells are tested in check 2)
REL_TOL_SD = 0.06    # relative tolerance for the default-rate dispersion check

lines, failures = [], []


def out(s=""):
    lines.append(s)
    print(s)


def verdict(name, ok, detail=""):
    out(f"**{'PASS' if ok else 'FAIL'}** - {name}{(': ' + detail) if detail else ''}")
    if not ok:
        failures.append(name)


def vasicek_moments(p, rho, n_grid=4001):
    """E[p(Z)] and E[p(Z)^2] = Phi_2(a, a; rho) by quadrature over Z."""
    z = np.linspace(-10, 10, n_grid)
    w = norm.pdf(z) * (z[1] - z[0])
    pz = norm.cdf((norm.ppf(p) - np.sqrt(rho) * z) / np.sqrt(1 - rho))
    return (w * pz).sum(), (w * pz ** 2).sum()


# ------------------------------------------------------------------ check 1: thresholds
def check_thresholds():
    out("## 1. Rating thresholds (start rating BBB)")
    thr = thresholds()[RATINGS.index("BBB")]
    labels = ["D|CCC", "CCC|B", "B|BB", "BB|BBB", "BBB|A", "A|AA", "AA|AAA"]
    out("| cut-point | " + " | ".join(labels) + " |")
    out("|---" * 8 + "|")
    out("| value | " + " | ".join(f"{v:.2f}" for v in thr) + " |")
    P = transition_matrix()
    thr_all = thresholds()[:D]
    ok = np.allclose(P.sum(1), 1.0) and np.all(thr_all[:, 1:] >= thr_all[:, :-1])  # inf >= inf ok
    verdict("matrix rows sum to 1 and cut-points are non-decreasing", ok)
    out()


# ------------------------------------------------------------------ check 2: marginal transitions
def check_marginal_transitions(n_years=4000, n_obl=250, rhos=(0.0, 0.15, 0.45)):
    out("## 2. Simulated one-year transition frequencies vs. the matrix")
    out(f"Each start rating: {n_years} years x {n_obl} obligors = {n_years * n_obl:,} transitions "
        "per rho. Standard errors are computed from year-level frequencies, so they allow for "
        "the clustering caused by the common factor Z.")
    out()
    P, thr = transition_matrix(), thresholds()
    out("| rho | largest abs. difference (pp) | largest abs. z-score | zero cells hit |")
    out("|---|---|---|---|")
    all_ok = True
    for r_i, rho in enumerate(rhos):
        max_diff, max_z, zero_hits = 0.0, 0.0, 0
        for i in range(D):
            rng = np.random.default_rng([C.BASE_SEED, C.STREAM_VALIDATE, 2, r_i, i])
            ratings = np.full((n_years, n_obl), i, dtype=np.int8)
            new = step(ratings, rng.standard_normal(n_years),
                       rng.standard_normal((n_years, n_obl)), rho, thr)
            freq = (new[..., None] == np.arange(N_STATES)).mean(axis=1)    # (years, 8)
            mean, se = freq.mean(0), freq.std(0, ddof=1) / np.sqrt(n_years)
            pos = P[i] > 0
            zero_hits += int((mean[~pos] > 0).sum())
            max_diff = max(max_diff, np.abs(mean - P[i]).max())
            max_z = max(max_z, np.abs((mean[pos] - P[i][pos]) / se[pos]).max())
        ok = max_z < Z_MAX and zero_hits == 0
        all_ok &= ok
        out(f"| {rho:.2f} | {100 * max_diff:.3f} | {max_z:.2f} | {zero_hits} |")
    verdict("each obligor's transition frequencies match the matrix for every rho", all_ok)
    out()


# ------------------------------------------------------------------ check 3: default-rate dispersion
def check_default_dispersion(n_years=20000, n_obl=100, rhos=(0.0, 0.10, 0.20, 0.35, 0.45)):
    out("## 3. Year-to-year volatility of the default rate grows with rho")
    out(f"{n_years} years of {n_obl} obligors with the same start rating. Theory (Vasicek + "
        "binomial): Var(k/N) = Phi2(a,a;rho) - p^2 + (p - Phi2(a,a;rho))/N.")
    out()
    P, thr = transition_matrix(), thresholds()
    out("| start rating | rho | mean default rate | theory | st.dev of default rate | theory | rel. diff |")
    out("|---|---|---|---|---|---|---|")
    all_ok = True
    for rating in ("BB", "B"):
        i = RATINGS.index(rating)
        p = P[i, D]
        for r_i, rho in enumerate(rhos):
            rng = np.random.default_rng([C.BASE_SEED, C.STREAM_VALIDATE, 3, r_i, i])
            ratings = np.full((n_years, n_obl), i, dtype=np.int8)
            new = step(ratings, rng.standard_normal(n_years),
                       rng.standard_normal((n_years, n_obl)), rho, thr)
            dr = (new == D).mean(axis=1)
            _, e2 = vasicek_moments(p, rho)
            sd_theory = np.sqrt(e2 - p ** 2 + (p - e2) / n_obl)
            rel = dr.std(ddof=1) / sd_theory - 1
            all_ok &= abs(rel) < REL_TOL_SD
            out(f"| {rating} | {rho:.2f} | {dr.mean():.4%} | {p:.4%} | {dr.std(ddof=1):.4%} | "
                f"{sd_theory:.4%} | {rel:+.1%} |")
    verdict(f"default-rate st.dev matches theory within {REL_TOL_SD:.0%}", all_ok)
    out()


# ------------------------------------------------------------------ check 4 + 5: generated chains
def check_chains():
    out("## 4. Generated datasets: first-year default rate vs. starting average PD")
    pd = one_year_pd()
    out("| portfolio | rho | starting avg PD | mean first-year default rate | z-score |")
    out("|---|---|---|---|---|")
    ok4, ok5, missing = True, True, []
    for name, spec in C.PORTFOLIOS.items():
        init = initial_ratings(spec["composition"], C.N_OBLIGORS)
        pbar0 = pd[init].mean()
        for rho in spec["rhos"]:
            f = C.CHAIN_DIR / C.chain_filename(name, rho)
            if not f.exists():
                missing.append(f.name)
                continue
            nk = np.load(f)
            dr1 = nk[:, 0, 1] / nk[:, 0, 0]
            z = (dr1.mean() - pbar0) / (dr1.std(ddof=1) / np.sqrt(len(dr1)))
            ok4 &= abs(z) < Z_MAX
            out(f"| {name} | {rho:.2f} | {pbar0:.3%} | {dr1.mean():.3%} | {z:+.2f} |")
            # bookkeeping: shapes, N_1 = 100, N_{t+1} = N_t - k_t, 0 <= k_t <= N_t
            n_t, k_t, pbar_t = nk[..., 0], nk[..., 1], nk[..., 2]
            ok5 &= (nk.shape == (C.M_SIMS, C.T_YEARS, 3) and np.all(n_t[:, 0] == C.N_OBLIGORS)
                    and np.all(n_t == np.round(n_t)) and np.all(k_t == np.round(k_t))
                    and np.all(n_t[:, 1:] == n_t[:, :-1] - k_t[:, :-1])
                    and np.all((k_t >= 0) & (k_t <= n_t)))
            diag = np.load(C.DIAG_DIR / f"diag_{name}_rho{rho:.2f}.npz")
            # pbar_t: equals the diagnostics, starts at the portfolio's average PD, stays in (0, 1)
            ok5 &= (np.array_equal(pbar_t, diag["avg_pd"]) and np.allclose(pbar_t[:, 0], pbar0)
                    and np.all((pbar_t > 0) & (pbar_t < 1)))
            cnt = diag["rating_counts"]
            ok5 &= (np.all(cnt.sum(-1) == C.N_OBLIGORS)
                    and np.all(cnt[:, 1:, D] == np.cumsum(k_t, axis=1)))
    if missing:
        verdict("generated datasets present", False, "missing " + ", ".join(missing))
        return
    verdict("first-year default rate matches the starting average PD", ok4)
    out()

    out("## 4b. Generated datasets: 30-year cumulative defaults vs. the matrix power P^30")
    out("With D absorbing, the expected number of defaults over 30 years is "
        "sum_i n_i * (P^30)[i, D] whatever rho is; rho only changes the spread around it.")
    out()
    P8 = np.vstack([transition_matrix(), np.eye(N_STATES)[D]])     # 8x8 with D absorbing
    PT = np.linalg.matrix_power(P8, C.T_YEARS)
    out("| portfolio | rho | expected defaults (matrix) | simulated mean | z-score |")
    out("|---|---|---|---|---|")
    ok4b = True
    for name, spec in C.PORTFOLIOS.items():
        init = initial_ratings(spec["composition"], C.N_OBLIGORS)
        expected = PT[init, D].sum()
        for rho in spec["rhos"]:
            tot = np.load(C.CHAIN_DIR / C.chain_filename(name, rho))[..., 1].sum(axis=1)
            z = (tot.mean() - expected) / (tot.std(ddof=1) / np.sqrt(len(tot)))
            ok4b &= abs(z) < Z_MAX
            out(f"| {name} | {rho:.2f} | {expected:.2f} | {tot.mean():.2f} | {z:+.2f} |")
    verdict("30-year cumulative defaults match the matrix power", ok4b)
    out()
    out("## 5. Bookkeeping of the generated datasets")
    verdict("shape (1000, 30, 3), N_t and k_t whole numbers, N_1 = 100, N_t+1 = N_t - k_t, "
            "0 <= k_t <= N_t, rating counts consistent with defaults, pbar_1 = starting average "
            "PD, 0 < pbar_t < 1", ok5)
    out()


# ------------------------------------------------------------------ check 6: Q4.2 datasets
def zscore(x, target):
    return (x.mean() - target) / (x.std(ddof=1) / np.sqrt(x.size))


def check_q42():
    files = {(v, name, n): C.Q42_DIR / C.q42_filename(v, name, n)
             for v in C.Q42_VERSIONS for name in C.Q42_PARAMS for n in C.Q42_SIZES}
    missing = [f.name for f in files.values() if not f.exists()]
    if missing:
        verdict("Q4.2 files present", False, "missing " + ", ".join(missing))
        return
    shape = (C.Q42_M, C.Q42_T, 3)

    out("## 6a. Q4.2 homogeneous version (N constant, every obligor has PD p)")
    out("Pooled over all datasets and years. E[k/N] = p and E[k(k-1)/(N(N-1))] = "
        "E[p(Z)^2] = Phi2(a,a;rho), the term that carries rho.")
    out()
    out("| portfolio | N | mean k/N (p) | z | mean k(k-1)/(N(N-1)) | theory | z |")
    out("|---|---|---|---|---|---|---|")
    ok = True
    for name, par in C.Q42_PARAMS.items():
        p, rho = par["p"], par["rho"]
        _, e2 = vasicek_moments(p, rho)
        for n in C.Q42_SIZES:
            d = np.load(files[("homog", name, n)])
            k = d[..., 1].ravel()
            dr, pair = k / n, k * (k - 1) / (n * (n - 1))
            z1, z2 = zscore(dr, p), zscore(pair, e2)
            ok &= (d.shape == shape and np.all(d[..., 0] == n) and np.all(d[..., 2] == p)
                   and np.all(k == np.round(k)) and np.all((k >= 0) & (k <= n))
                   and abs(z1) < Z_MAX and abs(z2) < Z_MAX)
            out(f"| {name} | {n} | {dr.mean():.4%} ({p:.2%}) | {z1:+.2f} | {pair.mean():.3e} | "
                f"{e2:.3e} | {z2:+.2f} |")
    verdict("shape (1000, 30, 3), N_t = N, pbar_t = p, default rate and default pairs "
            "match p and rho", ok)
    out()

    out("## 6b. Q4.2 migration version (Q1 model with N obligors)")
    pd = one_year_pd()
    P8 = np.vstack([transition_matrix(), np.eye(N_STATES)[D]])
    PT = np.linalg.matrix_power(P8, C.Q42_T)
    out("| portfolio | N | starting avg PD | first-year default rate | z | 30-yr defaults "
        "(P^30) | simulated | z |")
    out("|---|---|---|---|---|---|---|---|")
    ok = True
    for name in C.Q42_PARAMS:
        for n in C.Q42_SIZES:
            init = initial_ratings(C.Q42_MIGR_MIX[name][n], n)
            pbar0, expected = pd[init].mean(), PT[init, D].sum()
            d = np.load(files[("migr", name, n)])
            n_t, k_t, pbar_t = d[..., 0], d[..., 1], d[..., 2]
            dr1, tot = k_t[:, 0] / n, k_t.sum(axis=1)
            z1, z2 = zscore(dr1, pbar0), zscore(tot, expected)
            alive = n_t > 0
            ok &= (d.shape == shape and np.all(n_t[:, 0] == n)
                   and np.all(n_t[:, 1:] == n_t[:, :-1] - k_t[:, :-1])
                   and np.all((k_t >= 0) & (k_t <= n_t)) and np.allclose(pbar_t[:, 0], pbar0)
                   and np.all((pbar_t[alive] > 0) & (pbar_t[alive] < 1))
                   and np.all(np.isnan(pbar_t[~alive])) and abs(z1) < Z_MAX and abs(z2) < Z_MAX)
            out(f"| {name} | {n} | {pbar0:.3%} | {dr1.mean():.3%} | {z1:+.2f} | {expected:.2f} | "
                f"{tot.mean():.2f} | {z2:+.2f} |")
    verdict("shape (1000, 30, 3), N_1 = N, N_t+1 = N_t - k_t, pbar_1 = starting average PD, "
            "first-year default rate and 30-year defaults match the matrix", ok)
    out()


if __name__ == "__main__":
    out("# Validation report - CreditMetrics simulator (Person 1)")
    out()
    check_thresholds()
    check_marginal_transitions()
    check_default_dispersion()
    check_chains()
    check_q42()
    out(f"**Overall: {'ALL CHECKS PASSED' if not failures else 'FAILED: ' + '; '.join(failures)}**")
    C.VALID_DIR.mkdir(parents=True, exist_ok=True)
    (C.VALID_DIR / "validation_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    sys.exit(1 if failures else 0)
