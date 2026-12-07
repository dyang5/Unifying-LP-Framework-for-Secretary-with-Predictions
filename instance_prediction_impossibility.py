#!/usr/bin/env python3
"""Verify the Table 2 dual certificate for Lemma 12 in Appendix C.3 at n = 500.

Run from the repository root:
    python3 instance_prediction_impossibility.py

A state (t, j) records arrival position t and the number j of earlier
high candidates. The allowed indices are 1 <= t <= n and 0 <= j < min(m, t),
where m is the largest high-candidate count. Both the backward construction
and the feasibility check use exact rational arithmetic. Decimal arithmetic
is for display only.
"""

from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from math import comb


N = 500
MAX_HIGH_COUNT = 25
WEIGHTS = {
    1: Fraction(251, 1000),
    4: Fraction(547, 1000),
    5: Fraction(17, 1000),
    11: Fraction(84, 1000),
    12: Fraction(89, 1000),
    24: Fraction(10, 1000),
    25: Fraction(2, 1000),
}
OBJECTIVE_BOUND = Fraction("0.306968")
PAPER_BOUND = Fraction("0.307")
ZERO = Fraction(0)


@lru_cache(maxsize=None)
def binomial(a, b):
    """Return C(a,b), with zero for out-of-range choices."""
    return comb(a, b) if 0 <= b <= a else 0


def get_A(t, j, s, ell):
    """Return the transition coefficient A[t,j -> s,ell] from Equation (6)."""
    return Fraction(
        binomial(t - 1, j) * binomial(s - t - 1, ell - j - 1),
        (j + 1) * binomial(s - 1, ell),
    )


def get_w(n, k, t, j):
    """Return the coefficient w^k[t,j] of lambda[k] from Equation (5)."""
    return Fraction(
        binomial(t - 1, j) * binomial(n - t, k - j - 1),
        k * binomial(n, k),
    )


def get_F(n, t, j):
    """Return F[t,j], the forced acceptance probability from Equation (7)."""
    return Fraction(t - j - 1, n * (j + 1))


def weighted_demand(n, m, t, j, lambda_vars):
    """Return the constraint's right-hand side, sum_k w^k[t,j]*lambda[k]."""
    demand = ZERO
    for k in range(1, m + 1):
        weight = lambda_vars.get(k, ZERO)
        if weight:
            demand += get_w(n, k, t, j) * weight
    return demand


def future_contribution(n, m, t, j, mu_vars):
    """Evaluate the successor sum directly using Equation (6)."""
    total = ZERO
    for s in range(t + 1, n + 1):
        for ell in range(j + 1, min(m, s)):
            later_mu = mu_vars.get((s, ell), ZERO)
            if later_mu:
                coefficient = get_A(t, j, s, ell)
                if coefficient:
                    total += coefficient * later_mu
    return total


def _advance_future_sums(future_sums, normalized_row):
    """Shift the successor sums from arrival position t to t - 1.

    Write z[s,ell] = mu[s,ell] / C(s-1,ell), with zero at invalid states.
    In Equation (6), the sum over successors of (t,j) equals
    C(t-1,j)/(j+1) times the normalized sum
        B_t[j] = sum_{s>t, ell>j} C(s-t-1,ell-j-1) z[s,ell].

    Pascal's identity splits each old term into contributions to B_t[j]
    and B_t[j+1]. The new position s=t adds only z[t,j+1], so
        B_{t-1}[j] = B_t[j] + B_t[j+1] + z[t,j+1].
    The largest j has no successors.
    """
    return [
        future_sums[j] + future_sums[j + 1] + normalized_row[j + 1]
        for j in range(len(future_sums) - 1)
    ] + [ZERO]


def construct_dual_variables(n, m, lambda_vars):
    """Choose the smallest nonnegative mu[t,j] that satisfies its constraint."""
    mu_vars = {}
    future_sums = [ZERO] * m
    for t in range(n, 0, -1):
        normalized_row = [ZERO] * m
        for j in range(min(m, t)):
            state_scale = binomial(t - 1, j)
            demand = weighted_demand(n, m, t, j, lambda_vars)
            future = future_sums[j] * state_scale / (j + 1)
            mu = max(ZERO, demand - future)
            mu_vars[t, j] = mu
            normalized_row[j] = mu / state_scale
        future_sums = _advance_future_sums(future_sums, normalized_row)
    return mu_vars


def check_feasibility(n, m, mu_vars, lambda_vars):
    """Recompute all constraints and return (feasible, exact_objective).

    Missing variables represent zero. Supplied values must be integers or
    Fractions to keep the check exact.
    """
    if not 1 <= m < n:
        raise ValueError("Require 1 <= m < n.")
    valid_states = {(t, j) for t in range(1, n + 1) for j in range(min(m, t))}
    if set(mu_vars) - valid_states or set(lambda_vars) - set(range(1, m + 1)):
        raise ValueError("A variable has an index outside the dual LP.")
    for variables in (mu_vars, lambda_vars):
        if any(not isinstance(value, (int, Fraction)) for value in variables.values()):
            raise TypeError("Use int or Fraction values, not floating-point values.")

    feasible = (
        sum(lambda_vars.values(), ZERO) >= 1
        and all(weight >= 0 for weight in lambda_vars.values())
        and all(mu >= 0 for mu in mu_vars.values())
    )
    objective = ZERO
    future_sums = [ZERO] * m
    for t in range(n, 0, -1):
        normalized_row = [ZERO] * m
        for j in range(min(m, t)):
            state_scale = binomial(t - 1, j)
            mu = mu_vars.get((t, j), ZERO)
            future = future_sums[j] * state_scale / (j + 1)
            demand = weighted_demand(n, m, t, j, lambda_vars)
            if mu + future < demand:
                feasible = False
            objective += (1 - get_F(n, t, j)) * mu
            normalized_row[j] = Fraction(mu, state_scale)
        future_sums = _advance_future_sums(future_sums, normalized_row)
    return feasible, objective


def main():
    print(f"Constructing the dual solution at n={N}, m={MAX_HIGH_COUNT}...", flush=True)
    mu_vars = construct_dual_variables(N, MAX_HIGH_COUNT, WEIGHTS)

    print("Checking all dual constraints with exact arithmetic...", flush=True)
    feasible, objective = check_feasibility(N, MAX_HIGH_COUNT, mu_vars, WEIGHTS)
    if not feasible:
        raise ArithmeticError("The supplied dual solution is not feasible.")
    with localcontext() as context:
        context.prec = 10
        approximation = Decimal(objective.numerator) / Decimal(objective.denominator)
    if not objective < OBJECTIVE_BOUND < PAPER_BOUND:
        raise ArithmeticError(f"The claimed upper bound failed (approximate objective: {approximation}).")

    print(f"Feasible: {feasible}")
    print(f"State constraints checked: {len(mu_vars)}")
    print(f"Dual objective (approx.): {approximation}")
    print("Verified: dual objective < 0.306968 < 0.307")


if __name__ == "__main__":
    main()
