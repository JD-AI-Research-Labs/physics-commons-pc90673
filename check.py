"""Exhaustive small rings. Standard library only, no test of bulk limits."""
from itertools import product
from math import comb, exp, log, sqrt


def check(ok):
    if not ok:
        raise ArithmeticError("identity failed")


def diagonal(s):
    # Eight times the classical energy at g=1. The additive shift is fixed below.
    L = len(s)
    return sum(a*(12*s[(x+1) % L]+8*s[(x+2) % L]-20) for x, a in enumerate(s))


def analyze(s):
    L = len(s)
    e = tuple(a ^ b for a, b in zip(s, s[1:] + s[:1]))
    bad = [i for i in range(L) if e[i] == e[(i+1) % L]]
    D = sum(1 if e[i] else 7 for i in bad)
    markers = [i for i in range(L) if e[i] == 0]
    cuts = set()
    m = len(markers)
    if m >= 4:
        gap = [(markers[(j+1) % m]-i-1) % L for j, i in enumerate(markers)]
        for j, i in enumerate(markers):
            if gap[j] == 0 and gap[j-1] % 2 and gap[(j+1) % m] % 2:
                cuts.update((i, (i+1) % L))
    F = sum(a*min((x-i-1) % L for i in cuts) for x, a in enumerate(s)) if cuts else 0
    return e, bad, D, cuts, F


for L in (8, 12, 16):
    counts = [0]*(L+1)
    cache = {s: analyze(s) for s in product((0, 1), repeat=L)}
    resonant = fixed = moves = 0
    for s, (e, bad, D, cuts, F) in cache.items():
        counts[len(bad)] += 1
        check(diagonal(s) + 7*L == D)
        check(len(bad) <= D <= 7*len(bad))
        for x in range(L):
            if not (s[x] and not s[(x+1) % L]):
                continue
            moves += 1
            q = list(s)
            q[x], q[(x+1) % L] = 0, 1
            q = tuple(q)
            e2, _, D2, cuts2, F2 = cache[q]
            a, b = s[(x+2) % L]-s[x-1], s[(x+3) % L]-s[x-2]
            check(D2-D == 4*a+8*b)
            word = tuple(e[(x+k) % L] for k in range(-2, 3))
            rule = word[0] == word[-1] and word[1:4] in ((0, 1, 1), (1, 1, 0))
            check((D2 == D) == (a == b == 0) == rule)
            if rule:
                resonant += 1
                check(any((i-x) % L in (L-2, L-1, 0, 1) for i in bad))
                check(cuts == cuts2 and x not in cuts)
                if cuts:
                    fixed += 1
                    check(F2-F == 1)
    check(counts[0] == 4)
    check(all(k <= 4*comb(L, j) for j, k in enumerate(counts)))
    print("L", L, "configurations", len(cache), "right hops", moves,
          "resonant", resonant, "resonant with cuts", fixed)

# Dimer shifts and equal-energy ratio. The last expression is log(cosh(8 beta)).
for g in (1, 10, 100, 1000):
    for k in range(1, 17):
        gap = k*g/8
        shift = 128/(sqrt(gap**2 + 256) + gap)
        check(shift <= 512/g)
for beta in (0.01, 0.1, 1, 10, 100):
    t = 8*beta
    check(t+log((1+exp(-2*t))/2) <= min(t, t*t/2))
print("Dimer shift and log-cosh tests passed")
