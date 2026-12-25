"""second_check.py: a second check for "Total vertex product irregularity strength of regular graphs".

Usage: python3 second_check.py      (Python 3.8 or later, no other packages, data.json in the same folder)
This program shares no code with verify.py. The last line is CONFIRMED if every check has passed.
"""
import itertools
import json
import pathlib
from collections import Counter
from decimal import Decimal, getcontext
from math import comb, factorial, isqrt, log2, prod

getcontext().prec = 40
ONE = Decimal(1)


class Mistake(Exception):
    pass


def check(ok, what):
    if not ok:
        raise Mistake(what)


# ----- tvps with matchings: for given edge labels the vertices need different products t(v) * x with x <= s
def can_finish(t, s):
    """Is there a choice of vertex labels? Augmenting paths between the vertices and the possible products."""
    owner = {}

    def place(v, tried):
        for x in range(1, s + 1):
            p = t[v] * x
            if p not in tried:
                tried.add(p)
                if p not in owner or place(owner[p], tried):
                    owner[p] = v
                    return True
        return False

    return all(place(v, set()) for v in range(len(t)))


def smallest_label_bound(neighbors):
    """tvps of the graph with the given lists of neighbors: all edge labelings with numbers up to s, for s = 1, 2, ..."""
    n = len(neighbors)
    lines = [(u, v) for u in range(n) for v in neighbors[u] if u < v]
    s = 0
    while True:
        s += 1
        for labels in itertools.product(range(s, 0, -1), repeat=len(lines)):
            t = [1] * n
            for (u, v), x in zip(lines, labels):
                t[u] *= x
                t[v] *= x
            if can_finish(t, s):
                return s


def small_values():
    ring = [smallest_label_bound([[(v - 1) % n, (v + 1) % n] for v in range(n)]) for n in range(3, 11)]
    check(ring == [2, 2] + [3] * 6, 'cycles: %s' % ring)
    print('cycles with 3 to 10 vertices:', *ring)
    full = [smallest_label_bound([[u for u in range(n) if u != v] for v in range(n)]) for n in range(2, 7)]
    check(full == [2] * 5, 'complete graphs: %s' % full)
    print('complete graphs with 2 to 6 vertices:', *full)
    pairs = [smallest_label_bound([[v ^ 1] for v in range(2 * m)]) for m in range(1, 6)]
    print('1 to 5 disjoint edges:', *pairs)
    k33 = smallest_label_bound([[3, 4, 5]] * 3 + [[0, 1, 2]] * 3)
    check(k33 == 3, 'K_{3,3}: %d' % k33)                             # with labels 1, 2 there are only 5 products of 4 numbers
    print('complete bipartite graph K_{3,3}:', k33)


def labelings_in_the_data_file():
    text = pathlib.Path(__file__).resolve().with_name('data.json').read_text(encoding='utf-8')
    for name, g in json.loads(text)['graphs'].items():
        degree_product = {v: [x] for v, x in enumerate(g['vertex_labels'])}
        for (u, v), x in zip(g['edges'], g['edge_labels']):
            degree_product[u].append(x)
            degree_product[v].append(x)
        size = {len(f) for f in degree_product.values()}
        check(len(size) == 1 and len(degree_product) == g['n'], name)
        check(all(1 <= x <= g['s'] for f in degree_product.values() for x in f), name)
        check(len(g['edges']) == len(g['edge_labels']) and len({tuple(sorted(e)) for e in g['edges']}) == len(g['edges']), name)
        values = sorted(prod(f) for f in degree_product.values())
        check(all(a < b for a, b in zip(values, values[1:])), name)
        k = size.pop()
        fewer = {prod(f) for f in itertools.combinations_with_replacement(range(1, g['s']), k)}
        check(len(fewer) < g['n'], name)
        print('%s: product degrees %s' % (name, ' '.join(map(str, values))))


# ----- Lemma 2.2(a): how many ordered r-tuples of numbers with exactly j prime factors have the same product
def prime_factors(x):
    f, q = [], 2
    while q * q <= x:
        while x % q == 0:
            f.append(q)
            x //= q
        q += 1
    return f + [x] if x > 1 else f


def tuples_with_the_same_product():
    for j, top, r_values in ((1, 40, (1, 2, 3, 4)), (2, 80, (1, 2, 3)), (3, 100, (1, 2, 3)), (4, 130, (1, 2))):
        t = [x for x in range(2, top + 1) if len(prime_factors(x)) == j]
        for r in r_values:
            count = Counter({1: 1})
            for _ in range(r):
                step = Counter()
                for p, c in count.items():
                    for x in t:
                        step[p * x] += c
                count = step
            check(sum(count.values()) == len(t) ** r, 'number of tuples')
            most, bound = max(count.values()), factorial(r * j) // factorial(j) ** r
            check(most <= bound <= r ** (r * j), 'j = %d, r = %d' % (j, r))
            print('j = %d, r = %d, %d labels: at most %d tuples with the same product, the bound R(r,j) is %d' % (j, r, len(t), most, bound))


def probabilities_on_a_small_graph():
    """Lemma 2.2(a) for a cycle with 4 vertices and the labels 2, 3, 5, 7: all 4^8 labelings."""
    labels, same = (2, 3, 5, 7), Counter()
    for v0, v1, v2, v3, e0, e1, e2, e3 in itertools.product(labels, repeat=8):
        p = (v0 * e3 * e0, v1 * e0 * e1, v2 * e1 * e2, v3 * e2 * e3)
        same['adjacent'] += p[0] == p[1]
        same['not adjacent'] += p[0] == p[2]
    check(same['adjacent'] * 4 ** 2 <= 2 * 4 ** 8, 'adjacent vertices')
    check(same['not adjacent'] * 4 ** 3 <= 6 * 4 ** 8, 'vertices that are not adjacent')
    print('cycle with 4 vertices and labels 2, 3, 5, 7: equal product degrees in %d (adjacent) and %d (not adjacent) of 65536 cases' % (
        same['adjacent'], same['not adjacent']))


# ----- (3.1): the number of different products of k integers up to S
def counting_bound():
    tested, tightest = 0, 0
    for k in range(1, 9):
        found = {1}
        for bound in range(1, 41 if k <= 4 else 16):
            found = {prod(f) for f in itertools.combinations_with_replacement(range(1, bound + 1), k)} if comb(bound + k - 1, k) < 200000 else None
            if found is None:
                break
            r = sum(1 for q in range(2, bound + 1) if prime_factors(q) == [q])
            limit = comb(r + k, k) * (1 + k * log2(bound)) ** (bound ** 0.5)
            check(len(found) <= limit, 'k = %d, S = %d' % (k, bound))
            for m in found:                                          # the splitting m = ab in the proof
                large = [q for q in prime_factors(m) if q * q > bound]
                check(len(large) <= k and all(q <= bound for q in large), 'splitting of %d' % m)
            tested += 1
            tightest = max(tightest, len(found) / limit)
    print('(3.1): %d pairs (k, S), number of products at most %.3f times the bound' % (tested, tightest))


# ----- Lemma 3.1 with all vectors (a_1, ..., a_m)
def vectors(total, parts):
    if parts == 1:
        yield (total,)
        return
    for a in range(total + 1):
        for rest in vectors(total - a, parts - 1):
            yield (a,) + rest


def multinomial_bound():
    e, tested = ONE.exp(), 0
    for m in range(1, 6):
        for r in range(m, 15):
            top = max(factorial(r) // prod(map(factorial, a)) for a in vectors(r, m))
            bound = e * Decimal(r).sqrt() * (Decimal(m) / r) ** (Decimal(m) / 2)
            check(Decimal(top) / m ** r <= bound, 'm = %d, r = %d' % (m, r))
            tested += 1
    print('Lemma 3.1: %d pairs (m, r), all vectors' % tested)


# ----- numbers in the text
def constants():
    def q(u):
        return u * u.ln() - u + 1

    beta = [q(Decimal(d) / Decimal(d + 1).ln()) / (d + 1) for d in range(1, 4)]
    check([int(b * 10000) for b in beta] == [430, 900, 1266], 'values of beta')
    delta = 1 - (1 + Decimal(2).ln().ln()) / Decimal(2).ln()
    check(abs(delta - 2 * beta[0]) < Decimal('1e-30') and abs(delta - Decimal('0.086')) < Decimal('0.0005'), 'delta')
    check(all(0 < q(Decimal(d) / Decimal(d + 1).ln()) < d for d in range(1, 400)), 'beta lies between 0 and d/(d+1)')
    check(15 * (2 + Decimal(10).ln()) < 65, 'the constant 65')
    check((-2 * ONE).exp() < Decimal('0.136') and Decimal('1.26') / 8 < Decimal('0.158'), 'the case k <= N/2')
    check(1 + Decimal('0.294').ln() < Decimal('-0.22'), 'the case k <= N/2')
    check((2 * ONE).exp() < Decimal('7.4') and Decimal('1.26') * Decimal('7.4') < 10, 'the case k > N/2')
    check(Decimal('1.25506') < Decimal('1.26') and Decimal(16).ln().ln() > 1, 'small constants')
    print('beta_1, beta_2, beta_3 = %.6f, %.6f, %.6f; delta = %.7f' % (*beta, delta))


# ----- the primes in (2.2) and the bounds of Rosser and Schoenfeld, up to the 30000th prime
def primes_in_the_text():
    top = 360000
    marks = [True] * top
    marks[0] = marks[1] = False
    for q in range(2, isqrt(top) + 1):
        if marks[q]:
            for x in range(q * q, top, q):
                marks[x] = False
    count = 0
    for x in range(2, top):
        if marks[x]:
            count += 1
            if count >= 6:
                check(x < 1.5 * count * log2(count) * 0.6931, 'prime number %d' % count)
            check(count * log2(x) * 0.69315 < 1.26 * x, 'number of primes up to %d' % x)
    print('(2.2) and the bound for the number of primes hold up to the prime number %d' % count)


try:
    small_values()
    labelings_in_the_data_file()
    tuples_with_the_same_product()
    probabilities_on_a_small_graph()
    counting_bound()
    multinomial_bound()
    constants()
    primes_in_the_text()
except Mistake as reason:
    raise SystemExit('ERROR: %s' % reason)
print('CONFIRMED')
