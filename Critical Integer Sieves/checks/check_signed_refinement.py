"""Outward integer bounds for the three-level inequality in Paper III.
Run with Python 3.10+ using -I -B -S -X utf8. Units are 10^(-12).
"""
import json
from fractions import Fraction
from math import factorial

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

Q = 10**12
n = 400000
A = n // 4
step = Q // n
a = Q // 4
h, b, d, e, f, g = [k * (Q // 1000) for k in (1118, 2236, 6470, 2730, 2470, 21250)]
S = 178108 * a // 100000  # e^gamma < 1.78108, also proved in Appendix D
assert S * 100000 == 178108 * a
assert n == 4*A and n*step == Q and step % 1000 == 0
assert 2*h <= min(b, e) and g >= d >= 0 and f >= 2*b-2*h
assert h*h*S % Q**2 == 0
base = 2*h - h*h*S // Q**2


def P1(t):
    return b + d*(t-a)//Q


def Q2(t):
    return f + g*(t-2*a)//Q


def R2(t):
    return 2*b + d*(t-2*a)//Q - 2*h


def Z3(t):
    return max(2*h + 3*f + 2*g*(t-3*a)//Q,
               3*b + 3*e + d*(t-3*a)//Q - 2*h)


assert P1(a) == 2*h and all(Q2(t) >= R2(t) for t in (2*a, Q-a))
assert max(2*h, R2(Q), Z3(Q))*a < 6*Q**2


def up(u, v):
    return -((-u)//v)


def term(z, v, C):
    return max(0, z-C*Q//v, 2*z-4*Q**2//v, 3*z-9*Q**2//v)


# H_m - log(m) - gamma >= sum_{k>=m} 1/(2(k+1)^2) >= 1/(2(m+1)).
# The first inequality integrates 1/x - 1/(k+1) on [k,k+1].
m = 512
u = Fraction(sum(up(Q, k) for k in range(1, m+1)) - Q//(2*(m+1)), Q)
assert 0 < u < 7
exp_upper = sum(u**k/factorial(k) for k in range(56))
exp_upper += u**56/factorial(56)/(1-u/57)
assert exp_upper < m*Fraction(178108, 100000)

# For i >= A these bound Q*log(i/A) by right and left rectangles.
lo = [0]*(n+1)
hi = [0]*(n+1)
for i in range(A+1, n+1):
    lo[i] = lo[i-1] + Q//i
    hi[i] = hi[i-1] + up(Q, i-1)

inputs = (1456270000000, 1469800000000, 1470300000000)
loss = {c: [0, 0, 0] for c in inputs}
# Cells are half-open. The isolated t=1 endpoint has zero deduction.
for i in range(A, n):
    x, y = i*step, (i+1)*step
    v, w = Q-x, Q-y
    if i < n-A:
        U = min(S, 2*v-a-w*lo[n-i-1]//Q + up(max(0, v-2*a)**3, 12*a*a))
        assert U > 0
        L = max(0, 2*h-P1(x)+up(P1(y)**2*U, 4*Q**2))
        if i >= 2*A:
            J = max(0, 2*h-e+up(e*e*U, 4*Q**2),
                    R2(y)-Q2(x)+up(Q2(y)**2*U, 4*Q**2))
    for c in inputs:
        if i >= n-A:
            L = term(2*h, v, c)
            J = term(max(2*h, R2(y)), v, c)
        loss[c][0] += up(L*Q, x)
        if i >= 2*A:
            loss[c][1] += up(J*hi[i+1-A], x)
        if i >= 3*A:
            T = term(Z3(y), v, c)
            loss[c][2] += up(T*(y-3*a)**2*Q, 12*a*a*(x-2*a))

rows = []
for c in inputs:
    z = loss[c]
    bound = Fraction(n*base - sum(z), n*Q)
    rows.append(dict(input_units=c, upper_units=[up(x, n) for x in z],
                     lower_units=(bound*Q).__floor__(), lower=str(bound)))
for prev, nxt in zip(rows, rows[1:]):
    assert prev["lower_units"] > nxt["input_units"]
assert rows[-1]["lower_units"] > 1470370000000
assert bound == Fraction(117629802012108673, 80000000000000000)
print(json.dumps(dict(mesh=n, scale=Q, theta="1/4",
                      parameters_milli=[1118, 2236, 6470, 2730, 2470, 21250],
                      S0_units=S, base_units=base, iterations=rows), indent=2))
