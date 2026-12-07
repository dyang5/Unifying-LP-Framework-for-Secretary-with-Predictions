#!/usr/bin/env python3
"""Certify S_m > 0.30607 for every m = |M| >= 1 in Appendix C.2.3.

Evaluate Lemma 46 exactly for m = 1,...,139 and check the endpoint of
Lemma 45's monotone lower bound for m >= 140. This verifies the bound
S_m > 0.306 in Lemma 44. The verifier uses only the Python standard
library. Decimal arithmetic is for display only.
"""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb


# The printed thresholds in Table 1, interpreted as exact decimals.
FIRST_THRESHOLDS = tuple(map(Fraction, (
    "0.21759801", "0.22283098", "0.16962946", "0.23107101", "0.19195329",
    "0.16999554", "0.18886903", "0.21290227", "0.20089357", "0.15284718",
    "0.15611480", "0.17143672", "0.19171331", "0.21432903",
)))
LATER_THRESHOLD = Fraction(1, 4)
TAIL_START = 140
EARLY_TIME = Fraction(3, 20)
TARGET = Fraction("0.30607")


def finite_success_values(thresholds):
    """Return the exact S_m values for 1 <= m <= len(thresholds).

    For the paper's function f_j, store the integrals
        M_j(k, a) = integral_a^1 (1-u)^k f_j(u) du.
    Lemma 46 gives S_m by summing binom(m-1,j-1) M_j(m-j, tau_j)
    over j. To advance to f_{j+1}, first account for rejection at j:
        R_j(k, a) = j M_j(k, a) - M_j(k, max(a, tau_j)).
    In the integral for M_{j+1}(k, a), swapping the order of integration
    and splitting at a gives
        M_{j+1}(k, a) = ((1-a)^(k+1) f_{j+1}(a) + R_j(k+1, a))/(k+1),
    where f_{j+1}(a) = R_j(0, 0) - R_j(0, a).
    """
    thresholds = tuple(Fraction(threshold) for threshold in thresholds)
    maximum_count = len(thresholds)
    zero = Fraction(0)
    endpoints = {zero, *thresholds}
    powers = {
        endpoint: [(1 - endpoint) ** exponent for exponent in range(maximum_count + 2)]
        for endpoint in endpoints
    }
    # f_1(u) = 1 - u, so M_1(k, a) = (1-a)^(k+2)/(k+2).
    moments = {
        endpoint: [powers[endpoint][k + 2] / (k + 2) for k in range(maximum_count)]
        for endpoint in endpoints
    }
    success_values = [zero] * maximum_count

    for j, threshold in enumerate(thresholds, start=1):
        for m, moment in enumerate(moments[threshold], start=j):
            success_values[m - 1] += comb(m - 1, j - 1) * moment
        if j == maximum_count:
            break

        total_rejection_moment = j * moments[zero][0] - moments[threshold][0]
        next_moments = {}
        # The next row needs zero and the thresholds for later arrivals.
        for endpoint in {zero, *thresholds[j:]}:
            moments_at_endpoint = moments[endpoint]
            late_moments = moments[max(endpoint, threshold)]
            rejection_moments = [
                j * moment - late_moment
                for moment, late_moment in zip(moments_at_endpoint, late_moments)
            ]
            next_f_at_endpoint = total_rejection_moment - rejection_moments[0]
            # Moment k for f_{j+1} uses rejection moment k+1 for f_j.
            next_moments[endpoint] = [
                (powers[endpoint][exponent] * next_f_at_endpoint + rejection_moment) / exponent
                for exponent, rejection_moment in enumerate(rejection_moments[1:], start=1)
            ]
        moments = next_moments

    return success_values


def tail_lower_bound():
    """Return a rational lower bound for every m >= 140 using Lemma 45."""
    if min(FIRST_THRESHOLDS + (LATER_THRESHOLD,)) <= EARLY_TIME:
        raise ValueError("Lemma 45 requires every threshold to exceed 3/20.")
    # log(4)/4 = sum_{k>=0} 1/((2k+1)*3**(2k+1)); omitted terms are positive.
    log_quarter_lower = sum(
        Fraction(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(3)
    )
    too_few_early_arrivals = sum(
        comb(TAIL_START, count) * EARLY_TIME**count * (1 - EARLY_TIME)**(TAIL_START - count)
        for count in range(len(FIRST_THRESHOLDS))
    )
    # Both subtracted terms decrease with m, the binomial CDF by Bernoulli coupling.
    return log_quarter_lower - Fraction(1, TAIL_START + 1) - too_few_early_arrivals


def decimal_string(value, precision=45):
    with localcontext() as context:
        context.prec = precision
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--show-values", action="store_true", help="Print each finite S_m.")
    args = parser.parse_args()

    thresholds = FIRST_THRESHOLDS + (LATER_THRESHOLD,) * (TAIL_START - 1 - len(FIRST_THRESHOLDS))
    values = finite_success_values(thresholds)
    minimizing_m, minimum = min(enumerate(values, start=1), key=lambda entry: entry[1])
    tail_bound = tail_lower_bound()

    if args.show_values:
        for m, value in enumerate(values, start=1):
            print(f"S_{m} = {decimal_string(value)}")
    minimum_approximation = decimal_string(minimum, precision=10)
    tail_approximation = decimal_string(tail_bound, precision=10)
    print(f"Minimum over m=1,...,{TAIL_START - 1}: S_{minimizing_m} ~ {minimum_approximation}")
    print(f"Lower bound for m >= {TAIL_START} (approx.): {tail_approximation}")
    if min(minimum, tail_bound) <= TARGET:
        print(f"Verification failed: the bounds do not certify S_m > {decimal_string(TARGET)}.")
        return 1
    print(f"Verified S_m > {decimal_string(TARGET)} for every m >= 1.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
