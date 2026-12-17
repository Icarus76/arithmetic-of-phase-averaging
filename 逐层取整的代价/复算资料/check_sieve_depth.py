"""Finite rational checks for Theorem 8.1 and Corollary C.2. Python 3.10+."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm
import json

if not __debug__:
    raise SystemExit("Do not disable assertions")


def primes(n):
    return [p for p in range(2, n + 1) if all(p % j for j in range(2, isqrt(p) + 1))]


def ceil_log_inverse(probability):
    assert 0 < probability <= 1
    return ((probability.denominator - 1) // probability.numerator).bit_length()


def greedy(n):
    blocks = []
    prob = F(1)
    all_miss = F(1)
    for p in primes(n):
        q = F(p - 1, p)
        if 2 * prob * q < 1:
            assert 2 * prob >= 1
            prob = F(1)
        if prob == 1:
            blocks.append([])
        blocks[-1].append(p)
        prob *= q
        all_miss *= q
        assert 2 * prob >= 1
        low = ceil_log_inverse(all_miss)
        assert low <= len(blocks) <= low + 1
    return blocks, all_miss


def grouped_moduli(n):
    blocks, prob = greedy(n)
    current = lcm(*range(1, n + 1))
    path = [current]
    for block in blocks:
        for p in block:
            while not current % p:
                current //= p
        assert path[-1] > current
        path.append(current)
    assert path[-1] == 1
    return path, prob


@cache
def divisors(m):
    return tuple(d for d in range(1, m + 1) if not m % d)


@cache
def counts(m):
    # Count residue classes directly, without using the formula with phi.
    out = dict.fromkeys(divisors(m), 0)
    for n in range(m):
        out[gcd(n, m)] += 1
    return out


@cache
def transition(old, new):
    assert old > new and not old % new
    groups = {d: [] for d in divisors(new)}
    for i, (a, weight) in enumerate(counts(old).items()):
        groups[gcd(a, new)].append((i, weight))
    rows = []
    for d, row in groups.items():
        size = sum(w for _, w in row)
        assert size == counts(new)[d] * (old // new)
        rows.append((row, size))
    return rows


def step(old, new, x, up=True):
    result = []
    for row, size in transition(old, new):
        raw = sum(x[i] * w for i, w in row)
        result.append((2 * raw + size - int(not up)) // (2 * size))
    return tuple(result)


def least_depth(m, x, upper, up=True):
    # Exhaust shorter chains first. Equal pairs (modulus, states) have equal futures.
    frontier = {(m, x)}
    for h in range(1, upper + 1):
        following = set()
        for old, current in frontier:
            if step(old, 1, current, up)[0] != 0:
                return h
            if h < upper:
                for new in divisors(old)[1:-1]:
                    following.add((new, step(old, new, current, up)))
        frontier = following
    return None


def short_sieves(n):
    path, prob = grouped_moduli(n)
    m = path[0]
    weights = list(counts(m).values())
    assert prob == F(weights[0], m)
    pattern = [[d % q == 0 for q in range(2, n + 1)] for d in divisors(m)]
    stats = dict(N=n, moduli=path, no_hit=str(prob), tested=0,
                 nonnegative=0, least_depth={}, greedy_longer=0)
    for coeff in product((-1, 0, 1), repeat=n - 1):
        x = tuple(1 + sum(a for a, hit in zip(coeff, row) if hit) for row in pattern)
        assert x[0] == 1
        energy = sum(w * z**2 for w, z in zip(weights, x))
        mass = sum(w * abs(z) for w, z in zip(weights, x))
        assert energy == sum((m // lcm(i, j)) * a * b
                             for i, a in enumerate((1, *coeff), 1)
                             for j, b in enumerate((1, *coeff), 1))
        assert energy >= mass > 0
        stats["tested"] += 1
        nonnegative = min(x) >= 0
        values = x
        for h, (old, new) in enumerate(zip(path, path[1:]), 1):
            values = step(old, new, values)
            current_mass = sum(w * abs(z) for w, z in zip(counts(new).values(), values))
            assert current_mass * m <= (1 << h) * mass * new
            if nonnegative:
                assert values[0] >= 1 and min(values) >= 0
        if not nonnegative:
            continue
        stats["nonnegative"] += 1
        depth = least_depth(m, x, len(path) - 1)
        assert depth and mass * (1 << depth) >= m
        assert depth <= len(path) - 1 <= ceil_log_inverse(prob) + 1
        stats["least_depth"][depth] = 1 + stats["least_depth"].get(depth, 0)
        stats["greedy_longer"] += int(depth < len(path) - 1)
    return stats


def boundary_examples():
    m = 420
    x = tuple(int(gcd(d, 6) == 1) for d in divisors(m))
    assert len(grouped_moduli(7)[0]) == 4
    assert least_depth(m, x, 3) == 2
    assert step(35, 1, step(m, 35, x)) == (0,)
    assert step(105, 1, step(m, 105, x)) == (1,)
    odd = tuple(int(d % 2 != 0) for d in divisors(m))
    signed = tuple(2 * z - 1 for z in odd)
    assert least_depth(m, odd, 5) == 1
    assert least_depth(m, odd, 5, up=False) is None
    assert least_depth(m, signed, 5) is None
    return dict(modulus=m, depth_coprime_to_six=2, greedy_steps=3,
                odd_half_up=1, odd_half_down=0, signed_final=0)


def allocation_check(points):
    # Independent finite check of the fixed-L formula. For each terminal
    # state choose a piece of its single-state curve, then maximize on
    # the resulting box by taking the largest marginal slopes first.
    # The units of x and y are 1/64. Slopes here are multiplied by 55.
    risk = [(0, 0, 0, 0), (1, 62, 9, 110), (10, 224, 38, 220),
            (48, 396, 22, 330), (70, 528, 21, 110), (91, 570, 5, 66)]
    energy = [(int(64*p["e"]), int(64*p["w"]), 0, 0) for p in points[:6]]
    energy.append((661, 570, 11, 30))

    # Check both tables on all partition points and interval midpoints
    # of a second evaluation directly from Theorem C.1.
    def phi(t):
        k = (2*t + 1) // 2
        return 2*k*t - k*k

    segments = []
    probes = {F(0), F(1)}
    for row, nxt in zip(points, points[1:]):
        a, b = row["mu"], nxt["mu"]
        nodes = [a] + [F(k, 2) for k in range(1, 7, 2) if a < F(k, 2) < b] + [b]
        def v(t):
            return row["nu"] + (t-a)*(nxt["nu"]-row["nu"])/(b-a)
        for lo, hi in zip(nodes, nodes[1:]):
            for table, cost in ((risk, lambda t: v(t)-phi(t)), (energy, v)):
                x, y = cost(lo), cost(hi)
                probes.update([x, y])
                segments.append((table, x, y, phi(lo), phi(hi)))
    probes.update(p["e"] for p in points)
    grid = sorted(probes)
    probes.update((x+y)/2 for x, y in zip(grid, grid[1:]))
    for budget in probes:
        for table in [energy, risk]:
            exact = max([F(0)] + [p["w"] for p in points
                                    if table is energy and p["e"] < budget])
            for kind, x, y, low, high in segments:
                if kind is not table or min(x, y) >= budget:
                    continue
                edge = high if y <= budget else low+(budget-x)*(high-low)/(y-x)
                exact = max(exact, edge)
            calc = max([F(0)] + [F(y,64)+F(s,55)*min(budget-F(x,64), F(w,64))
                                  for x,y,w,s in table if x < 64*budget])
            assert exact == calc, (budget, table, exact, calc)

    def optimum(m, weights, table):
        best = 0
        for cells in product(table, repeat=len(weights)):
            spare = 64*m - sum(a*c[0] for a,c in zip(weights, cells))
            if spare <= 0:
                continue
            value = 55*sum(a*c[1] for a,c in zip(weights, cells))
            for slope, width in sorted(((c[3], a*c[2]) for a,c in zip(weights, cells)
                                         if c[2]), reverse=True):
                take = min(spare, width)
                value += slope*take
                spare -= take
            best = max(best, value)
        return F(best, 55*64*m)

    rows = []
    for m in range(1, 129):
        weights = list(counts(m).values())
        if len(weights) > 4 and m != 16:
            continue
        masses = {0}
        for a in weights:
            masses |= {i+a for i in masses}
        risk_opt = optimum(m, weights, risk)
        energy_opt = optimum(m, weights, energy)
        j = (8*m-1)//51
        deficit = min(max(F(9,10)-F(i,m), F(7,8)*(F(i,m)-F(9,10))) for i in masses)
        assert risk_opt == F(311,40)-deficit
        cap = F(99,16)+F(33*j,16*m)
        assert energy_opt <= cap <= F(1771,272)-F(11,272*m)
        assert (energy_opt == cap) == (j in masses)
        rows.append([m,risk_opt,energy_opt])
    return dict(single_budgets=len(probes), terminal_cases=len(rows),
                examples=[r for r in rows if r[0] in (1, 10, 16, 51, 77)])

def fixed_terminal():
    # Reconstruct the six-step data from the 64 bit strings.
    pts = []
    for d in range(7):
        u = [min(d, sum(bits)) for bits in product((0, 1), repeat=6)]
        mu = F(sum(u), 64)
        nu = F(sum(v * v for v in u), 64)
        r = min(F(sum((v - j)**2 for v in u), 64) for j in range(7))
        e = F(sum((v - d)**2 for v in u), 64)
        pts.append(dict(mu=mu, nu=nu, r=r, e=e, w=nu-r))
    lines = {}
    for name, a, b in (("r", 2, 4), ("e", 3, 4)):
        left, right = pts[a], pts[b]
        slope = (right["w"] - left["w"]) / (right[name] - left[name])
        intercept = left["w"] - slope * left[name]
        gap = [slope * v[name] + intercept - v["w"] for v in pts]
        assert min(gap) == 0
        assert [d for d in range(7) if gap[d] == 0] == [a, b]
        assert slope + intercept == (F(311, 40) if name == "r" else F(1771, 272))
        lines[name] = dict(slope=slope, intercept=intercept, gaps=gap)
    assert pts[3]["mu"] > F(5, 2) and pts[4]["mu"] < F(7, 2)
    assert all(pts[d]["nu"] > pts[d]["e"] for d in (3, 4))
    for j in range(1, 20):
        eps = F(1, 2**j)
        t = pts[4]["mu"] - eps / 4
        assert pts[3]["mu"] < t < pts[4]["mu"]
        f = pts[4]["nu"] - 7 * (pts[4]["mu"] - t) - (6 * t - 9)
        assert f == pts[4]["r"] - eps / 4
        assert (pts[2]["r"] + eps + 9 * f) / 10 < 1
    possible = []
    for m in range(1, 513):
        mask = 1
        for count in counts(m).values():
            mask |= mask << count
        hits = [k for k in range(m+1) if 10*k == m and (mask >> k) & 1]
        assert bool(hits) == (m % 10 == 0)
        if hits:
            assert sum(w for d, w in counts(m).items() if d % 10 == 0) == hits[0]
            possible.append(m)
    return dict(lines=lines, moduli_tested=512, admitting_one_tenth=possible,
                allocations=allocation_check(pts))


if __name__ == "__main__":
    blocks, prob = greedy(10000)
    cases = [short_sieves(n) for n in range(2, 9)]
    data = dict(sieves=cases, inputs=sum(v["tested"] for v in cases),
                nonnegative_inputs=sum(v["nonnegative"] for v in cases),
                examples=boundary_examples(),
                greedy_prefixes=dict(cutoff=10000, primes=sum(map(len, blocks)),
                                     first_primes=[b[0] for b in blocks],
                                     lower=ceil_log_inverse(prob)),
                terminal=fixed_terminal())
    print(json.dumps(data, indent=2, default=str))
