"""Independent exact check. No floating point numbers or search code needed."""
from collections import defaultdict
from fractions import Fraction


def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")


def reverse(w):
    out = 0
    while w:
        out = 4*out + w%4
        w //= 4
    return out


# Products of Pauli matrices indexed by I=0, X=1, Y=2, Z=3.
# The resulting index is the XOR. This table gives the exponent of i.
phase = ((0, 0, 0, 0), (0, 0, 1, 3), (0, 3, 0, 1), (0, 1, 3, 0))
moves = []
for r in range(64):
    options = []
    for p, d, h8 in ((1, 1, -4), (2, 1, -4), (3, 1, 3), (3, 2, 2)):
        a = (phase[p][r%4] + phase[p][(r >> (2*d)) % 4]) % 4
        if a % 2:
            options.append((p + (p << (2*d)), (2 if a == 3 else -2)*h8))
    moves.append(options)


def accumulate(residual, w, amplitude):
    # All placements of a Hamiltonian term on the line. Pad on the left.
    u = w << 4
    for bit in range(0, u.bit_length(), 2):
        for mask, coeff in moves[(u >> bit) & 63]:
            r = u ^ (mask << bit)
            # Ignore translation by stripping identity sites.
            r >>= ((r & -r).bit_length()-1) & ~1
            residual[r] -= coeff * amplitude


S = 10**8
residual = defaultdict(int, {9: S})
# Apply the commutator to the unreflected trial, then subtract its mirror.
count = longest = 0
with open("trial.txt", encoding="ascii") as f:
    for line in f:
        w, amplitude = map(int, line.split())
        require(0 < w < 4**25 and w%4 and w > reverse(w))
        accumulate(residual, w, amplitude)
        count += 1
        longest = max(longest, (w.bit_length()+1)//2)

# Each pair of reversed strings occurs once in this sum, even if one
# coefficient is absent. Palindromes cancel.
total = 0
for w, a in residual.items():
    u = reverse(w)
    if w > u or u not in residual:
        total += (a - residual.get(u, 0))**2
bound = Fraction(total, 2*S*S)
print("Trial pairs:", count)
print("Longest word:", longest)
print("Squared norm per site:", bound)
require(bound < Fraction(1, 6))
print("Verified strict upper bound 1/6")
