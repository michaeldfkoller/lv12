"""Consistency checker for the exam fruef_ws_27 (Task 2).

It does NOT contain the solution and does not tell you the 'right' numbers. It only tests whether your own
numbers are consistent with each other and with theory (a failed check almost always means a bug).

Usage:
    1. generate your portfolio:   python generate_portfolio.py <legi number without dashes>
    2. fill in my_results_template.json (copy it to my_results.json); entries you have not computed may stay null
    3. python check_my_results.py my_results.json [portfolio.csv]

Checks (each prints PASS / FAIL / SKIP):
    * portfolio.csv is exactly the portfolio generated from your legi number
    * reserves lie in the possible range  [sum R, sum R/d]  and  [0, 0.6 sum R_partner / d]   (d = i/(1+i), i = 2%)
    * mean of the grid distributions equals the reserves (mean preserving rounding), mean S_{A+W} = V_A + V_W
    * the naive convolution and the Poisson model have the same mean but a LARGER standard deviation than the exact result
    * stop-loss premiums: non-negative, non-increasing in alpha, exact <= naive, exact <= Poisson, premium(0) <= sd/2
    * the additional 2% improvement increases the reserve
"""
import json
import sys

import numpy as np

from generate_portfolio import generate_portfolio, read_portfolio

INTEREST = 0.02
DISCOUNT_RATE = INTEREST / (1.0 + INTEREST)
results_table = []


def report(name, passed, detail=""):
    status = "SKIP" if passed is None else ("PASS" if passed else "FAIL")
    results_table.append(status)
    print("%-4s  %-70s %s" % (status, name, detail))


def has(values, *keys):
    return all(values.get(key) is not None for key in keys)


def close(a, b, relative):
    return abs(a - b) <= relative * max(abs(a), abs(b), 1.0)


def main(results_path, portfolio_path="portfolio.csv"):
    results = json.load(open(results_path))
    for key, value in list(results.items()):          # entries that are still null are skipped
        if isinstance(value, dict):
            results[key] = {a: v for a, v in value.items() if v is not None} or None
    portfolio = read_portfolio(portfolio_path)

    # 1. portfolio belongs to the legi number
    if results.get("legi"):
        expected = generate_portfolio(results["legi"])
        report("portfolio.csv equals the portfolio of legi number " + str(results["legi"]), expected.equals(portfolio))
    else:
        report("portfolio.csv equals the portfolio of the legi number", None, "(legi missing)")

    total_annuity = float(portfolio.annuity.sum())
    total_annuity_with_partner = float(portfolio[portfolio.partner == 1].annuity.sum())

    # 2. range of the reserves
    if has(results, "reserve_A"):
        report("reserve_A in [sum R, sum R/d]", total_annuity <= results["reserve_A"] <= total_annuity / DISCOUNT_RATE,
               "sum R = %.0f, sum R/d = %.0f" % (total_annuity, total_annuity / DISCOUNT_RATE))
    if has(results, "reserve_W"):
        report("reserve_W in [0, 0.6 sum R_partner / d]",
               0.0 <= results["reserve_W"] <= 0.6 * total_annuity_with_partner / DISCOUNT_RATE)

    # 3. means
    if has(results, "reserve_A", "mean_S_A"):
        report("mean of grid distribution S_A = reserve_A", close(results["mean_S_A"], results["reserve_A"], 1e-4))
    if has(results, "reserve_W", "mean_S_W"):
        report("mean of grid distribution S_W = reserve_W", close(results["mean_S_W"], results["reserve_W"], 1e-4))
    if has(results, "reserve_A", "reserve_W", "mean_S_AW"):
        report("mean S_{A+W} = reserve_A + reserve_W", close(results["mean_S_AW"], results["reserve_A"] + results["reserve_W"], 1e-4))
    if has(results, "mean_S_AW", "mean_S_AW_poisson"):
        report("Poisson model preserves the mean (tolerance 1e-3)", close(results["mean_S_AW_poisson"], results["mean_S_AW"], 1e-3))

    # 4. standard deviations
    if has(results, "sd_S_AW_exact", "sd_S_AW_naive"):
        report("sd naive convolution > sd exact  (Cov(A_i,W_i) <= 0)", results["sd_S_AW_naive"] > results["sd_S_AW_exact"],
               "ratio %.2f" % (results["sd_S_AW_naive"] / results["sd_S_AW_exact"]))
    if has(results, "sd_S_AW_exact", "sd_S_AW_poisson"):
        report("sd Poisson model > sd exact", results["sd_S_AW_poisson"] > results["sd_S_AW_exact"],
               "ratio %.2f" % (results["sd_S_AW_poisson"] / results["sd_S_AW_exact"]))

    # 5. stop-loss premiums
    exact = results.get("stoploss_AW_exact")
    naive = results.get("stoploss_AW_naive")
    poisson = results.get("stoploss_AW_poisson")
    if exact:
        alphas = sorted(exact, key=float)
        values = [exact[a] for a in alphas]
        report("stop-loss (exact) >= 0 and non-increasing in alpha", all(v >= 0 for v in values) and all(np.diff(values) <= 1e-9))
        if "0.0" in exact and has(results, "sd_S_AW_exact"):
            report("stop-loss at alpha=0 <= sd/2  (E|S-mu| <= sd)", exact["0.0"] <= results["sd_S_AW_exact"] / 2 + 1e-6)
        for label, other in [("naive", naive), ("Poisson", poisson)]:
            if other:
                common = [a for a in alphas if a in other]
                report("stop-loss %s >= exact for all alpha" % label, all(other[a] >= exact[a] - 1e-6 for a in common))

    # 6. additional improvement
    if has(results, "reserve_A", "reserve_W", "reserve_with_additional_2pct"):
        report("additional 2% improvement increases the reserve",
               results["reserve_with_additional_2pct"] > results["reserve_A"] + results["reserve_W"])

    failed = results_table.count("FAIL")
    print("\n%d checks: %d PASS, %d FAIL, %d SKIP" % (len(results_table), results_table.count("PASS"), failed, results_table.count("SKIP")))
    print("A PASS only means 'consistent', not 'correct'.")
    return 1 if failed else 0


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else "portfolio.csv"))
