"""Integer checks for the buffered defect gap and the translation sum in (A4)."""
from itertools import product


def need(statement):
    if not statement:
        raise ArithmeticError("failed defect identity")


def words(n):
    return product((-1, 1), repeat=n)


def ground(n, shift):
    return tuple(1 if (j+shift) % 4 < 2 else -1 for j in range(n))


def energy(word):
    # Open segment. Two extra spins on either side account for all external bonds.
    return (3*sum(x*y for x,y in zip(word,word[1:]))
            + 2*sum(x*y for x,y in zip(word,word[2:])))


def gaps(a, u):
    need(a[:2] == u[:2] and a[-2:] == u[-2:] and a != u)
    defect = [i for i in range(len(u)-2) if u[i] == u[i+2]]
    d = sum(7 if u[i] == u[i+1] else 1 for i in defect)
    need(d >= len(defect) >= 1)
    for left, right in product(words(2),repeat=2):
        need(energy(left+u+right)-energy(left+a+right) == d)
    return len(defect)


def costs(a, u, b, m):
    # Assign arbitrary values of modulus <= 1 on each good word.
    # After adding all contained starts, the worst scalar difference is
    # the l1 norm of the signed histogram. Charge bad words two each.
    good = set(ground(m,j) for j in range(4))
    hist = {v:0 for v in good}
    bad = 0
    for i in range(len(a)-m+1):
        g, w = a[i:i+m], u[i:i+m]
        if w in good:
            hist[g] += 1
            hist[w] -= 1
        else:
            bad += 1
    need(bad <= m*b)
    cost = sum(abs(v) for v in hist.values())+2*bad
    need(cost <= 2*(m+6)*b + 8*(1+(m+6)*b))
    return cost


def run():
    pairs = trials = 0
    for n in range(5,14):
        for j in range(4):
            a = ground(n,j)
            for interior in words(n-4):
                u = a[:2]+interior+a[-2:]
                if u == a:
                    continue
                b = gaps(a,u)
                pairs += 1
                for m in range(1,n+1):
                    costs(a,u,b,m)
                    trials += 1
    print("Buffered transitions:", pairs, "exterior gap checks:", 16*pairs)
    print("Contained-arc histogram checks:", trials)
    # A long phase-shifted domain with a bounded number of defects.
    for n in (33,257,4097):
        a = ground(n,0)
        u = a[:2]+ground(n,1)[2:-2]+a[-2:]
        b = gaps(a,u)
        cost = costs(a,u,b,4)
        print("Length", n, "defects", b, "summed cost at m = 4:", cost)


if __name__ == "__main__":
    run()
