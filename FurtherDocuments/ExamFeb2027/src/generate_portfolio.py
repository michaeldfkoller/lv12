"""Portfolio generator for the exam fruef_ws_27 (annuity portfolio with widow's pensions).

Every student generates his/her OWN portfolio, using the legi number
(Immatrikulationsnummer) WITHOUT dashes or spaces as the random seed:

    python generate_portfolio.py 12345678            # writes portfolio.csv

e.g. the legi number 16-123-456 is entered as 16123456.  The same legi number always gives the
same portfolio (numpy's PCG64 generator, numpy >= 1.17), different numbers give different portfolios.

Structure of every portfolio (50 annuitants):
  * 28 men and 22 women (the order is shuffled),
  * age x of the annuitant uniformly distributed on {50, ..., 80},
  * annual annuity R = 500 * u, u uniform on {24, ..., 96}  (CHF 12'000 ... 48'000),
  * a man has a partner (woman) with probability 85 %, a woman has a partner (man) with probability 60 %,
  * age of the partner: age of the annuitant -/+ a difference d, uniform on {-3, ..., 8} (the man is older by d,
    the woman is younger by d for a male annuitant; the reverse for a female annuitant), clipped to {45, ..., 85}.

Columns of portfolio.csv: id, sex (M/F), age, annuity, partner (0/1), partner_sex ('' if none), partner_age (0 if none).

Self test: the legi number 20261211 must give a portfolio with total annual annuity CHF 1'408'500
(28 men, 22 women, 40 partners).
"""
import sys
import numpy as np
import pandas as pd

NUMBER_OF_POLICIES = 50
NUMBER_OF_MEN = 28


def seed_from_legi(legi_text):
    """'16-123-456' or '16123456' -> 16123456 (all non-digits are removed)."""
    digits = "".join(character for character in str(legi_text) if character.isdigit())
    if digits == "":
        raise ValueError("The legi number must contain digits.")
    return int(digits)


def generate_portfolio(seed):
    """Return the portfolio as a pandas DataFrame (see module docstring for the rules)."""
    rng = np.random.default_rng(seed_from_legi(seed))
    sexes = np.array(["M"] * NUMBER_OF_MEN + ["F"] * (NUMBER_OF_POLICIES - NUMBER_OF_MEN))
    rng.shuffle(sexes)
    rows = []
    for index, sex in enumerate(sexes, start=1):
        age = int(rng.integers(50, 81))
        annuity = float(500 * rng.integers(24, 97))
        has_partner_probability = 0.85 if sex == "M" else 0.60
        has_partner = rng.random() < has_partner_probability
        if has_partner:
            age_difference = int(rng.integers(-3, 9))
            partner_age = age - age_difference if sex == "M" else age + age_difference
            partner_age = int(min(max(partner_age, 45), 85))
            partner_sex = "F" if sex == "M" else "M"
        else:
            partner_age, partner_sex = 0, ""
        rows.append(dict(id=index, sex=sex, age=age, annuity=annuity,
                         partner=int(has_partner), partner_sex=partner_sex, partner_age=partner_age))
    return pd.DataFrame(rows)


def read_portfolio(path="portfolio.csv"):
    """Read a portfolio.csv (keep_default_na=False: the empty partner_sex of singles stays an empty string)."""
    portfolio = pd.read_csv(path, keep_default_na=False)
    portfolio["partner_sex"] = portfolio["partner_sex"].astype(str)
    return portfolio


if __name__ == "__main__":
    legi = sys.argv[1] if len(sys.argv) > 1 else "20261211"
    portfolio = generate_portfolio(legi)
    portfolio.to_csv("portfolio.csv", index=False)
    print(portfolio.head(5).to_string(index=False))
    print("\nseed = %d | policies = %d | men = %d | women = %d | with partner = %d | total annual annuity = CHF %s"
          % (seed_from_legi(legi), len(portfolio), (portfolio.sex == "M").sum(), (portfolio.sex == "F").sum(),
             portfolio.partner.sum(), format(int(portfolio.annuity.sum()), ",")))
    print("written: portfolio.csv")
