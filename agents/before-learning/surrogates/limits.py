"""Bound the largest hidden two-action mean squared excess with a channel revealed.

All bound calculations use exact arithmetic. The JSON decimal strings are
rounded outward. See saturation.tex for the model. Intended for modest caps.
"""

import argparse
import json
from fractions import Fraction as F
from functools import cache


def hyperbolic(r, power):
    """tanh(power*x/2) at r=exp(-x)."""
    z = r**power
    return (1 - z) / (1 + z)


@cache
def oracle_interval(degree, target_known):
    """Rational enclosure for A_e or C_d. Degree zero can hide risk one."""
    if degree < 0:
        raise ValueError("Measurement degrees must be nonnegative")
    if degree == 0:
        return F(1), F(1)
    if degree == 1:
        y = F(1, 4) if target_known else F(1, 16)
        return y, y
    # Half the log derivative with respect to x increases with r=exp(-x).
    lo, hi = F(0), F(1)
    for _ in range(54):
        mid = (lo + hi) / 2
        slope = (
            1 / hyperbolic(mid, 2 if target_known else 1)
            - hyperbolic(mid, 2)
            - degree * hyperbolic(mid, 2 * degree)
        )
        if slope < 0:
            lo = mid
        else:
            hi = mid

    def decreasing(r):
        return (hyperbolic(r, 2) if target_known else 1 - 2 * r / (1 + r * r)) ** 2

    def increasing(r):
        z = r**degree
        return (2 * z / (1 + z * z)) ** 2

    return decreasing(hi) * increasing(lo), decreasing(lo) * increasing(hi)


def display(interval, places=14):
    scale = 10**places
    low, high = interval
    a = low * scale
    b = high * scale

    def decimal(j):
        return f"{j // scale}.{j % scale:0{places}d}"

    return [
        decimal(a.numerator // a.denominator),
        decimal(-((-b.numerator) // b.denominator)),
    ]


@cache
def thresholds(s):
    """Enclose the first t at fixed s giving exact equality with A_e."""
    e = s // 2
    if e == 0:
        return 1, 1
    if e == 1:
        return 10, 10
    # If C_d > A_e, no d this small can suffice. C_d decreases in d.
    upper = 8 * e**2 + e
    low = 0
    ahigh = oracle_interval(e, False)[1]
    high = upper
    while low + 1 < high:
        d = (low + high) // 2
        if oracle_interval(d, True)[0] > ahigh:
            low = d
        else:
            high = d
    return 2 * (low + 1), 2 * upper


def report(t, s):
    if min(t, s) < 1:
        raise ValueError("Use positive integer reading counts")
    d, e = t // 2, s // 2
    known_p = oracle_interval(e, False)
    known_q = oracle_interval(d, True)
    first = thresholds(s)
    result = {
        "source_readings": t,
        "target_readings": s,
        "hidden_given_source": display(known_p),
        "hidden_given_target": display(known_q),
        "first_source_budget_bounds": list(first),
    }
    if not d or not e:
        joint = F(1), F(1)
        status = "one channel has at most one reading"
    elif t >= first[1]:
        joint = known_p
        status = "equals known-source limit"
    elif e >= 2 * d or d == 1:
        joint = known_q
        status = "equals known-target limit"
    else:
        # M_{d,e} is nonincreasing in both degrees.
        lower = max(known_p[0], known_q[0])
        if e == 1 and d <= 4:
            lower = max(lower, F(534247, 8446684))
        joint = lower, F(1, 4) if d < 5 else F(1, 16)
        status = "bounds only"
    result["hidden_both_unknown"] = display(joint)
    result["claim"] = status
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=int)
    p.add_argument("--target", type=int)
    args = p.parse_args()
    if (args.source is None) != (args.target is None):
        p.error("Supply both budgets, or neither for the examples.")
    if args.source is None:
        result = [
            report(t, s)
            for t, s in [
                (9, 2),
                (10, 2),
                (4, 8),
                (18, 4),
                (68, 4),
                (150, 6),
                (264, 8),
                (410, 10),
            ]
        ]
    else:
        result = report(args.source, args.target)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
