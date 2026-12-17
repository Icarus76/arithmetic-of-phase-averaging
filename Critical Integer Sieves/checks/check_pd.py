"""Exact checks for Proposition 2.2 and a finite analogue of Theorem 4.4.

Run with Python 3.10+ using -I -B -S -X utf8. No network or file I/O.
The permutation experiment tests the combinatorics of the proof. It does
not numerically approximate the limiting constant or the PD distribution.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, isqrt, lcm, prod
import json

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def gap_comparison():
    lo = 2 * (Q(1, 3) + Q(1, 3**3 * 3))
    hi = lo + Q(2, 5 * 3**5) / (1 - Q(1, 9))
    harmonic = sum(Q(1, j) for j in range(1, 16))
    g = Q("0.53")
    exp_lower = sum(g**j / factorial(j) for j in range(4))
    assert Q(".69") < lo < hi < Q(".695")
    assert harmonic > Q("3.31") and harmonic - 4 * hi > g
    assert exp_lower > Q("1.69") and 2 / Q("1.69") < Q("1.19") < Q(1, 2) + lo
    return dict(log2_bounds=[lo, hi], harmonic_15=harmonic,
                gamma_lower=g, exp_gamma_lower=exp_lower)


def split_energy():
    # Squarefree labels are used only in the real lower bound.
    # The original coefficient vector ranges over all labels 1,...,N.
    counts = {}
    for n in range(2, 9):
        labels = range(1, n + 1)
        primes = [p for p in range(2, n + 1)
                  if all(p % m for m in range(2, isqrt(p) + 1))]
        large = [p for p in primes if p * p > n]
        small = [j for j in labels if all(j % p for p in large)]
        w = {j: Q(1, prod(p-1 for p in primes if j % p == 0))
             if all(j % (p*p) for p in primes) else Q(0) for j in labels}
        T = [sum(w[j] for j in range(1, k+1)) for k in range(n+1)]
        S = sum(w[j] for j in small)
        assert S == T[n] - sum(T[n//p] / (p-1) for p in large)
        period = lcm(*labels)
        num = [[period // lcm(i, j) for j in labels] for i in labels]
        small_period = lcm(*small)
        count = 0
        for row in product((-1, 0, 1), repeat=n-1):
            c = (0, 1) + row
            energy = Q(sum(c[i] * c[j] * num[i-1][j-1]
                           for i in labels for j in labels), period)
            split = 0
            for t in range(small_period):
                A = sum(c[j] for j in small if t % j == 0)
                B = {p: sum(c[p*j] for j in range(1, n//p+1) if t % j == 0)
                     for p in large}
                split += (A + sum(Q(B[p], p) for p in large))**2
                split += sum(Q((p-1) * B[p]**2, p*p) for p in large)
            assert energy == split / small_period
            z = sum(Q(c[p], p) for p in large)
            base = (1 + z)**2 / S
            sharp = base + sum(Q((p-1) * c[p]**2, p*p) / T[n//p] for p in large)
            beta = (1 - Q(1, min(large))) / T[isqrt(n)]
            assert energy >= sharp >= base + beta * abs(z)
            count += 1
        counts[str(n)] = count
    return dict(rows_by_N=counts, total=sum(counts.values()))


# A cycle of length j is a point marked j/4. Only j=2,3,4 are retained.
# Cutting at mark 1 permits singletons and two distinct cycles of length 2.
LENGTHS = (2, 3, 4)


@cache
def permutation(n):
    # The cycle of a given element has uniform length. The remainder
    # is a uniform permutation, independently conditional on that length.
    if n == 0:
        return {(0, 0, 0): Q(1)}
    weights = defaultdict(Q)
    for j in range(1, n+1):
        for x, mass in permutation(n-j).items():
            y = tuple(k + int(i == j) for i, k in zip(LENGTHS, x))
            weights[y] += mass / n
    assert sum(weights.values()) == 1
    return dict(weights)


def amplitude(x, row):
    return 1 + sum(t * k for t, k in zip(row[:3], x)) + row[3] * comb(x[0], 2)


def perm_moment(n, row, r):
    return sum(weight * amplitude(x, row)**r for x, weight in permutation(n).items())


def poisson_moment(row, r):
    # Interpolate F^r exactly in the product binomial basis. The degree
    # bound 2*r follows from degree(F)<=2. The weighted-degree bound 4*r
    # is checked separately, so terms of larger weight are tested as well.
    grid = [x for x in product(range(2*r+1), repeat=3) if sum(x) <= 2*r]
    values = {x: amplitude(x, row)**r for x in grid}
    answer = Q(0)
    for k in grid:
        coefficient = 0
        for x in product(*(range(v+1) for v in k)):
            term = values[x] * prod(comb(v, u) for u, v in zip(x, k))
            coefficient += (-1)**(sum(k) - sum(x)) * term
        if coefficient:
            assert sum(i*v for i, v in zip(LENGTHS, k)) <= 4*r
            # E binomial(Z_i,k_i) = (1/i)^k_i / k_i! under Poisson(1/i).
            answer += Q(coefficient, prod(i**v * factorial(v)
                                          for i, v in zip(LENGTHS, k)))
    return answer


def finite_scaling():
    record = {}
    for r in (2, 4):
        total = 0
        changed = 0
        for row in product((-1, 0, 1), repeat=4):
            exact = poisson_moment(row, r)
            assert perm_moment(4*r, row, r) == exact
            changed += int(perm_moment(4, row, r) != exact)
            total += 1
        assert changed > 0
        record[str(r)] = dict(rows=total, permutation_size=4*r,
                              changed_if_unscaled=changed)
    row = (0, 0, -1, 0)
    assert perm_moment(4, row, 2) == Q(3, 4)
    assert perm_moment(8, row, 2) == Q(13, 16)
    return dict(model="cycle counts of lengths 2,3,4 versus independent Poisson(1/j)",
                moments=record, one_minus_count_4=dict(unscaled=Q(3, 4), doubled=Q(13, 16)))


if __name__ == "__main__":
    print(json.dumps(dict(elementary=gap_comparison(), split=split_energy(),
                          finite_analogue=finite_scaling()), indent=2, default=str))
