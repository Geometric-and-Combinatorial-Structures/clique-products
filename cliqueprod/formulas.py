"""Closed formulas of Table 1: C(G ^ H, x) as a function of C(G, x) and C(H, x).

`formula(num, g, h)` takes the table number (1..29) and the coefficient tuples
g = (g_0, g_1, ...), h = (h_0, h_1, ...) of C(G, x), C(H, x), and returns a sympy
expression in the symbol `x`.  `coeffs(expr)` turns it into a coefficient tuple.
"""
from math import comb, factorial

from sympy import Poly, expand, symbols
from sympy.functions.combinatorial.numbers import stirling

x = symbols('x')


def poly(c):
    return sum(a * x**i for i, a in enumerate(c))


def coeffs(expr):
    c = Poly(expand(expr), x).all_coeffs()[::-1]
    c = [int(a) for a in c]
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    return tuple(c)


def ff(n, i):
    """falling factorial (n)_i"""
    r = 1
    for k in range(i):
        r *= n - k
    return r


def Sur(i, j):
    """number of surjections from an i-set onto a j-set"""
    return factorial(j) * int(stirling(i, j))


def formula(num, g, h):
    n, m = len(g) - 1, len(h) - 1
    g1 = g[1] if n >= 1 else 0
    h1 = h[1] if m >= 1 else 0
    CG, CH = poly(g), poly(h)
    gi = lambda i: g[i] if 0 <= i <= n else 0
    hi = lambda i: h[i] if 0 <= i <= m else 0
    D = g1 * h1 + 1          # upper bound for the degree of C(G ^ H)
    R = range(1, D + 1)

    if num == 1:  return 1 + g1 * h1 * x
    if num == 2:  return 1 + sum(factorial(i) * gi(i) * hi(i) * x**i for i in R)
    if num == 3:  return 1 + g1 * (CH - 1)
    if num == 4:  return 1 + h1 * (CG - 1)
    if num == 5:  return h1 * CG + g1 * CH - g1 * h1 * x - g1 - h1 + 1
    if num == 6:  return 1 + sum(gi(i) * sum(hi(j) * Sur(i, j) for j in range(1, i + 1)) * x**i for i in R)
    if num == 7:  return 1 + sum(hi(i) * sum(gi(j) * Sur(i, j) for j in range(1, i + 1)) * x**i for i in R)
    if num == 8:
        gt = lambda s: sum((-1)**(j - s) * comb(j, s) * gi(j) for j in range(s, n + 1))
        ht = lambda t: sum((-1)**(k - t) * comb(k, t) * hi(k) for k in range(t, m + 1))
        return sum(gt(s) * ht(t) * (1 + x)**(s * t) for s in range(n + 1) for t in range(m + 1))
    if num == 9:  return CG.subs(x, CH - 1)
    if num == 10: return CH.subs(x, CG - 1)
    if num == 11: return 1 + g1 * ((1 + x)**h1 - 1)
    if num == 12: return 1 + h1 * ((1 + x)**g1 - 1)
    if num == 13: return 1 + sum(gi(i) * ff(h1, i) * x**i for i in R)
    if num == 14: return 1 + sum(hi(i) * ff(g1, i) * x**i for i in R)
    if num == 15: return 1 + sum(factorial(i) * comb(g1, i) * comb(h1, i) * x**i for i in R)
    if num == 16: return g1 * (1 + x)**h1 + h1 * CG - g1 * h1 * x - g1 - h1 + 1
    if num == 17: return h1 * (1 + x)**g1 + g1 * CH - g1 * h1 * x - g1 - h1 + 1
    if num == 18: return g1 * (1 + x)**h1 + h1 * (1 + x)**g1 - g1 * h1 * x - g1 - h1 + 1
    if num == 19: return CG.subs(x, h1 * x)
    if num == 20: return CH.subs(x, g1 * x)
    if num == 21: return 1 + sum(comb(h1, i) * sum(gi(j) * Sur(i, j) for j in range(1, i + 1)) * x**i for i in R)
    if num == 22: return 1 + sum(comb(g1, i) * sum(hi(j) * Sur(i, j) for j in range(1, i + 1)) * x**i for i in R)
    if num == 23: return (1 + h1 * x)**g1
    if num == 24: return (1 + g1 * x)**h1
    if num == 25: return CG.subs(x, (1 + x)**h1 - 1)
    if num == 26: return CH.subs(x, (1 + x)**g1 - 1)
    if num == 27: return CH**g1
    if num == 28: return CG**h1
    if num == 29: return (1 + x)**(g1 * h1)
    raise ValueError(num)
