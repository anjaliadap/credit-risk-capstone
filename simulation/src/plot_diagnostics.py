"""Q3 diagnostic figures from Person 1's own simulated data (no MLE results needed).

results/simulation/q3/q3_avg_pd_over_time.png   - average one-year PD of survivors (pbar_t) over 30
    years: mean (line) and 10th-90th percentile band across the 1000 paths, middle rho of each
    portfolio, with the starting average PD as a reference line.
results/simulation/q3/q3_avg_pd_over_time.csv   - table view (all six set-ups)
results/simulation/q3/q3_total_defaults.png     - distribution over the 1000 paths of the number of
    defaults in 30 years, for all six set-ups: rho leaves the mean unchanged and widens the spread.
results/simulation/q3/q3_total_defaults.csv     - table view (summary statistics)

Run:  python code/plot_diagnostics.py   (after simulate.py)
"""
import csv

import numpy as np

import config as C
from ratings import D, N_STATES, transition_matrix
from simulate import initial_ratings
from style import INK, INK_2, SERIES, SURFACE, plt  # also applies the shared chart style

Q3_DIR = C.FIG_DIR / "q3"


def avg_pd_figure():
    years = np.arange(1, C.T_YEARS + 1)
    table = []
    fig, axes = plt.subplots(1, 2, figsize=(13.33, 5.2))
    for ax, (name, spec) in zip(axes, C.PORTFOLIOS.items()):
        for rho in spec["rhos"]:
            pd = np.load(C.DIAG_DIR / f"diag_{name}_rho{rho:.2f}.npz")["avg_pd"]
            mean = np.nanmean(pd, axis=0)
            p10, p90 = np.nanpercentile(pd, [10, 90], axis=0)
            table += [[name, f"{rho:.2f}", t, f"{m:.5f}", f"{a:.5f}", f"{b:.5f}"]
                      for t, m, a, b in zip(years, mean, p10, p90)]
            if rho != spec["rhos"][1]:
                continue
            ax.fill_between(years, 100 * p10, 100 * p90, color=SERIES, alpha=0.12, lw=0)
            ax.plot(years, 100 * mean, color=SERIES, lw=2, solid_capstyle="round")
            ax.plot([years[-1]], [100 * mean[-1]], "o", ms=8, color=SERIES, mec=SURFACE, mew=2)
            ax.annotate(f"{100 * mean[-1]:.2f}%", (years[-1], 100 * mean[-1]), xytext=(0, 9),
                        textcoords="offset points", ha="center", fontsize=9.5, color=INK,
                        bbox=dict(boxstyle="square,pad=0.15", fc=SURFACE, ec="none"), zorder=4)
            start = 100 * mean[0]
            ax.axhline(start, color=INK_2, lw=1.0)
            ax.annotate(f"starting average PD {start:.2f}%", (1, start), xytext=(2, -13),
                        textcoords="offset points", fontsize=9, color=INK_2)
            ax.set_title(f"{name} portfolio (true ρ = {rho:.2f})", loc="left", fontsize=11, color=INK)
            ax.set_xlabel("year")
            ax.set_xlim(0.5, C.T_YEARS + 1)
            ax.set_ylim(0, None)
        ax.set_ylabel("average one-year PD of survivors (%)")
    fig.suptitle("Rating migration moves the portfolio's average PD away from its starting value",
                 x=0.01, ha="left", fontsize=13, color=INK, y=0.995)
    fig.text(0.01, 0.925, "Line = mean over 1000 simulated paths; shaded band = 10th to 90th "
             "percentile of paths. The other two ρ values give almost the same mean path "
             "(table view in the CSV).", fontsize=9.5, color=INK_2)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    fig.savefig(Q3_DIR / "q3_avg_pd_over_time.png")
    plt.close(fig)
    with open(Q3_DIR / "q3_avg_pd_over_time.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["portfolio", "true_rho", "year", "mean_avg_pd", "p10", "p90"])
        w.writerows(table)


def total_defaults_figure():
    P8 = np.vstack([transition_matrix(), np.eye(N_STATES)[D]])      # D absorbing
    PT = np.linalg.matrix_power(P8, C.T_YEARS)
    rows = []
    fig, axes = plt.subplots(2, 3, figsize=(13.33, 6.4), sharey="row")
    for r, (name, spec) in enumerate(C.PORTFOLIOS.items()):
        expected = PT[initial_ratings(spec["composition"], C.N_OBLIGORS), D].sum()
        tots = {rho: np.load(C.CHAIN_DIR / C.chain_filename(name, rho))[..., 1].sum(axis=1)
                for rho in spec["rhos"]}
        hi = max(t.max() for t in tots.values())
        bins = np.arange(0, hi + 3, 2) - 0.5
        for c, rho in enumerate(spec["rhos"]):
            ax, tot = axes[r, c], tots[rho]
            zero = (np.load(C.CHAIN_DIR / C.chain_filename(name, rho))[..., 1] == 0).mean()
            ax.hist(tot, bins=bins, color=SERIES, edgecolor=SURFACE, linewidth=0.8)
            ax.axvline(expected, color=INK_2, lw=1.0)
            ax.set_title(f"{name}, true ρ = {rho:.2f}", loc="left", fontsize=10.5, color=INK)
            # put the stats on the side away from the bars (IG bars sit left, SG bars sit right)
            x_txt, ha = (0.98, "right") if expected < (hi + 2) / 2 else (0.02, "left")
            ax.text(x_txt, 0.95, f"mean {tot.mean():.1f} · st.dev {tot.std(ddof=1):.1f}\n"
                    f"5th–95th pct {np.percentile(tot, 5):.0f}–{np.percentile(tot, 95):.0f}\n"
                    f"years with no default {zero:.0%}", transform=ax.transAxes, ha=ha,
                    va="top", fontsize=9, color=INK, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.2", fc=SURFACE, ec="none"))
            ax.set_xlim(0, hi + 2)
            if r == 1:
                ax.set_xlabel("defaults in 30 years (per simulated path)")
            if c == 0:
                ax.set_ylabel("number of paths")
            rows.append([name, f"{rho:.2f}", f"{expected:.2f}", f"{tot.mean():.2f}",
                         f"{tot.std(ddof=1):.2f}", int(np.percentile(tot, 5)),
                         int(np.percentile(tot, 95)), int(tot.min()), int(tot.max()), f"{zero:.4f}"])
    fig.suptitle("Correlation does not change how many defaults happen on average, only how much "
                 "that number varies", x=0.01, ha="left", fontsize=13, color=INK, y=0.995)
    fig.text(0.01, 0.935, "Each panel: 1000 simulated 30-year paths of a 100-obligor portfolio. "
             "Gray line = expected number of defaults from the transition matrix (P^30), which "
             "does not depend on ρ.", fontsize=9.5, color=INK_2)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(Q3_DIR / "q3_total_defaults.png")
    plt.close(fig)
    with open(Q3_DIR / "q3_total_defaults.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["portfolio", "true_rho", "expected_from_matrix", "mean", "sd", "p5", "p95",
                    "min", "max", "share_of_years_with_no_default"])
        w.writerows(rows)


def run_all():
    Q3_DIR.mkdir(parents=True, exist_ok=True)
    avg_pd_figure()
    total_defaults_figure()


if __name__ == "__main__":
    run_all()
