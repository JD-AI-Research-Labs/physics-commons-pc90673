"""Small integer checks of the cycle table and (G2)."""
from fractions import Fraction
from itertools import product


def need(statement):
    if not statement:
        raise ArithmeticError("failed cycle identity")


def edges(word):
    return [(word[j-2], word[j-1], x) if len(word) > 1 else (x, x, x)
            for j, x in enumerate(word)]


def vertices(word):
    return {(x, y) for x,y,z in edges(word)}


def counts(word):
    return (sum(x*y for x,y,z in edges(word)),
            sum(x*z for x,y,z in edges(word)), -sum(word))


def energy(word, params):
    return sum(x*y for x,y in zip(counts(word), params))


def label(word):
    return ''.join(map(str,word))


def run():
    cycles = [w for n in range(1,5) for w in product((0,1), repeat=n)
              if len(vertices(w)) == n
              and w == min(w[k:]+w[:k] for k in range(n))]
    table = {label(w): counts(w) for w in cycles}
    need(table == {'0':(0,0,0), '1':(1,1,-1), '01':(0,1,-1),
                   '001':(0,0,-1), '011':(1,1,-2), '0011':(1,0,-2)})
    print('Simple cycles:', *table)
    examples = {}
    for params in product(range(-4,5), repeat=3):
        means = {w: Fraction(energy(w,params),len(w)) for w in cycles}
        e = min(means.values())
        low = tuple(w for w in cycles if means[w] == e)
        if len(low) > 2 or low in examples:
            continue
        if len(low) == 2 and not vertices(low[0]).isdisjoint(vertices(low[1])):
            continue
        good = set(q for w in low for q in edges(w))
        gap = min((means[w]-e)*len(w)/sum(q not in good for q in edges(w))
                  for w in cycles if w not in low)
        examples[low] = (params,e,gap,good)
    trials = 0
    for low,(params,e,gap,good) in sorted(examples.items()):
        print('Minimizers', '+'.join(map(label,low)), 'parameters', params, 'gap', gap)
        for word in product((0,1), repeat=12):
            b = sum(q not in good for q in edges(word))
            excess = energy(word,params)-12*e
            need(excess >= gap*b and (excess == 0) == (b == 0))
            trials += 1
    print('Length-12 ring checks:', trials)


if __name__ == '__main__':
    run()
