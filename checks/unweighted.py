#!/usr/bin/env python3
"""Exact independent check for the constant-weight, no-tie oracle size.

All weak cell occupancies are equiprobable: in the pooled ordering every
choice of the m test positions is equally likely. Within each cell this
script integrates the ordered uniform jitters by multinomial probabilities.
It uses no latent partition, Hessian, or leave-one-out representation.
"""
from fractions import Fraction as F
from math import comb
import json


def safe(count, previous, cell, slope):
    """Probability all order statistics in this cell stay above their cuts."""
    if count == 0:
        return F(1)
    if (previous + count) * slope - cell >= 1:
        return F(0)
    # after cut j, at most j-1 of the jitters can have landed below it
    last = F(0)
    weights = [F(1)]
    for j in range(1, count + 1):
        cut = max(F(0), (previous + j) * slope - cell)
        new = [F(0)] * j
        for used, mass in enumerate(weights):
            for add in range(j - used):
                new[used + add] += (mass * comb(count - used, add)
                                    * (cut - last) ** add)
        last, weights = cut, new
    return sum(v * (1 - last) ** (count - u) for u, v in enumerate(weights))


def size(m, N, q):
    # Sum safe probabilities over all weak compositions by the prefix count.
    states = [F(1)] + [F(0)] * m
    for cell in range(N):
        nxt = [F(0)] * (m + 1)
        for before, mass in enumerate(states):
            if not mass:
                continue
            for add in range(m - before + 1):
                nxt[before + add] += mass * safe(add, before, cell, N*q/m)
        states = nxt
    return 1 - states[m] / comb(m + N - 1, m)


def check():
    counts = dict(cases=0, exact=0, strict=0, upper_attained=0, pairs=0)
    # The adaptive levels include grid alignment, integer Nq not divisible
    # by m, a half-integer Nq, and thresholds on both sides of the first cell.
    for m in range(2, 8):
        for N in range(2, 13):
            levels = {F(1,20), F(1,10), F(1,5), F(1,3), F(1,2), F(4,5),
                      F(1,N), F(3,2*N), F(2,N), F(3,N), F(m,N), F(2*m,N)}
            for q in sorted(x for x in levels if x < 1):
                gap = q - size(m, N, q)
                bound = F(m*(m-1), 8*N*(N+1))
                equal = N*q <= 1 or (N*q/(1 if m == 2 else m)).denominator == 1
                if not 0 <= gap <= bound or (gap == 0) != equal:
                    raise ArithmeticError((m, N, q, gap, bound, equal))
                if m == 2 and N*q > 1:
                    theta = (N*q) % 1
                    if gap != theta*(1-theta)/(N*(N+1)):
                        raise ArithmeticError(("two-test formula", N, q, gap))
                    counts["pairs"] += 1
                counts["cases"] += 1
                counts["exact" if not gap else "strict"] += 1
                counts["upper_attained"] += int(gap == bound)
    if not counts["upper_attained"]:
        raise ArithmeticError("Sharpness example missing")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    check()
