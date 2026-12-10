"""All parameters and choices for Person 1's part live here.

Change a value here and rerun; nothing else hard-codes these numbers.
"""
from pathlib import Path

# ---------------------------------------------------------------- paths
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results"
CHAIN_DIR = ROOT / "data" / "chains"          # 6 Markov-chain datasets for Person 2
DIAG_DIR = ROOT / "data" / "diagnostics"      # extra per-path data for Q3
Q42_DIR = ROOT / "data" / "finite_portfolio"               # Q4.2 datasets (two versions)
FIG_DIR = OUT / "simulation"
VALID_DIR = OUT / "validation_simulation"

# ---------------------------------------------------------------- rating matrix
RATINGS = ["AAA", "AA", "A", "BBB", "BB", "B", "CCC", "D"]   # index 7 = D (absorbing)

# S&P historical average one-year transitions 1981-2024, in %.
# Rows: from AAA..CCC. Columns: to AAA..D. Rows are normalised to sum to 1 in code.
TRANSITION_PCT = [
    # AAA    AA     A      BBB    BB     B      CCC    D
    [90.05, 9.20, 0.53, 0.03, 0.10, 0.03, 0.05, 0.00],   # AAA
    [0.47, 91.15, 7.79, 0.46, 0.05, 0.06, 0.02, 0.02],   # AA
    [0.02, 1.54, 93.18, 4.84, 0.25, 0.10, 0.01, 0.05],   # A
    [0.00, 0.07, 3.23, 92.62, 3.40, 0.42, 0.10, 0.15],   # BBB
    [0.01, 0.02, 0.11, 4.89, 86.91, 6.89, 0.55, 0.62],   # BB
    [0.00, 0.02, 0.07, 0.16, 5.10, 85.83, 5.47, 3.35],   # B
    [0.00, 0.00, 0.08, 0.15, 0.47, 15.51, 53.04, 30.74],  # CCC
]

# ---------------------------------------------------------------- Monte-Carlo set-up
M_SIMS = 1000        # simulated datasets per parameter set
N_OBLIGORS = 100     # obligors at t = 0
T_YEARS = 30         # years per dataset

# Starting portfolios (CLAUDE.md §4 items 1-2). Average starting one-year PD:
#   IG: (89*0.15% + 11*3.35%)/100 = 0.502%     SG: (31*0.62% + 69*3.35%)/100 = 2.504%
PORTFOLIOS = {
    "IG": {"pbar": 0.005, "rhos": [0.15, 0.30, 0.45], "composition": {"BBB": 89, "B": 11}},
    "SG": {"pbar": 0.025, "rhos": [0.10, 0.20, 0.35], "composition": {"BB": 31, "B": 69}},
}

# ---------------------------------------------------------------- random seeds
# Every random stream is np.random.default_rng([BASE_SEED, STREAM, ...]) so that each
# dataset can be regenerated on its own, independent of run order.
BASE_SEED = 20261210
STREAM_CHAIN = 1       # + [portfolio_id, rho_in_thousandths]
STREAM_Q42 = 2         # + [version_id, portfolio_id, n_obligors]
STREAM_VALIDATE = 3    # + [check_id, ...]
PORTFOLIO_ID = {"IG": 1, "SG": 2}


def chain_seed(portfolio, rho):
    return [BASE_SEED, STREAM_CHAIN, PORTFOLIO_ID[portfolio], int(round(rho * 1000))]


def chain_filename(portfolio, rho):
    return f"chain_{portfolio}_rho{rho:.2f}.npy"


# ---------------------------------------------------------------- Q4.2 portfolios of N obligors
# N = number of obligors (professor, 2026-12-09). Two versions, teammates pick one:
#   homog: every obligor has PD p each year, defaulted names are replaced (N constant)
#   migr:  like Q1 - rating migration with the transition matrix, defaults leave (N_t shrinks)
Q42_M = 1000                  # datasets per (portfolio, N); use the first 100 if the team wants 100
Q42_T = 30                    # years per dataset, same as Q1
Q42_SIZES = [5, 10, 25, 100]
Q42_PARAMS = {"IG": {"p": 0.005, "rho": 0.15}, "SG": {"p": 0.025, "rho": 0.10}}
Q42_VERSIONS = {"homog": 1, "migr": 2}
# migr starting mix: Q1's two ratings, counts chosen so the average PD is closest to p.
# Starting average PD: IG 0.790% / 0.470% / 0.534% / 0.502%; SG 2.258% / 2.531% / 2.476% / 2.504%
# (IG with N = 5 cannot get closer with BBB and B only).
Q42_MIGR_MIX = {
    "IG": {5: {"BBB": 4, "B": 1}, 10: {"BBB": 9, "B": 1}, 25: {"BBB": 22, "B": 3},
           100: {"BBB": 89, "B": 11}},
    "SG": {5: {"BB": 2, "B": 3}, 10: {"BB": 3, "B": 7}, 25: {"BB": 8, "B": 17},
           100: {"BB": 31, "B": 69}},
}


def q42_seed(version, portfolio, n):
    return [BASE_SEED, STREAM_Q42, Q42_VERSIONS[version], PORTFOLIO_ID[portfolio], n]


def q42_filename(version, portfolio, n):
    return f"q42_{version}_{portfolio}_N{n}.npy"
