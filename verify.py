"""verify.py: checks for the paper "Total vertex product irregularity strength of regular graphs".

Usage: python3 verify.py      (Python 3.8 or later, no other packages, data.json in the same folder)
The last line is CONFIRMED if every check has passed; otherwise the program stops with an error.
The proofs of the paper do not depend on this program. It tests the definitions, the constructions and the constants.
"""
import json
import math
import os
import random
from fractions import Fraction


def need(condition, text):
    if not condition:
        raise SystemExit('FAILED: ' + text)


def product_degrees(n, edges, vertex_labels, edge_labels):
    """The product of the label of v and the labels of all edges at v, for every vertex v."""
    pd = list(vertex_labels)
    for (u, v), label in zip(edges, edge_labels):
        pd[u] *= label
        pd[v] *= label
    return pd


def is_product_irregular(n, edges, vertex_labels, edge_labels, s):
    """Is this a labeling with numbers from 1 to s whose product degrees are all different?"""
    labels = list(vertex_labels) + list(edge_labels)
    if len(vertex_labels) != n or len(edge_labels) != len(edges):
        return False
    if any(not isinstance(x, int) or x < 1 or x > s for x in labels):
        return False
    return len(set(product_degrees(n, edges, vertex_labels, edge_labels))) == n


# ---------------------------------------------------------------- graphs
def complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def cycle(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def matching(m):
    return 2 * m, [(2 * i, 2 * i + 1) for i in range(m)]


def random_regular(n, d, rnd):
    """A random simple d-regular graph: pair up half-edges and repair loops and double edges by exchanges."""
    ends = [v for v in range(n) for _ in range(d)]
    rnd.shuffle(ends)
    pairs = [[ends[2 * i], ends[2 * i + 1]] for i in range(n * d // 2)]
    while True:
        seen = set()
        bad = []
        for i, (a, b) in enumerate(pairs):
            key = (min(a, b), max(a, b))
            if a == b or key in seen:
                bad.append(i)
            seen.add(key)
        if not bad:
            break
        for i in bad:
            j = rnd.randrange(len(pairs))
            pairs[i][1], pairs[j][1] = pairs[j][1], pairs[i][1]
    edges = sorted((min(a, b), max(a, b)) for a, b in pairs)
    degree = [0] * n
    for a, b in edges:
        degree[a] += 1
        degree[b] += 1
    need(degree == [d] * n and len(set(edges)) == len(edges), 'random regular graph')
    return n, edges


# ---------------------------------------------------------------- exact values for small graphs
def strength(n, edges):
    """tvps(G) by a complete search. It goes through the vertices and labels each one with its edges that have no label yet."""
    at = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        at[u].append(i)
        at[v].append(i)
    s = 1
    while True:
        edge_label = [0] * len(edges)
        used = set()

        def vertex(v):
            if v == n:
                return True
            free = [i for i in at[v] if edge_label[i] == 0]

            def assign(k, product):
                if k == len(free):
                    for x in range(1, s + 1):
                        if product * x not in used:
                            used.add(product * x)
                            if vertex(v + 1):
                                return True
                            used.discard(product * x)
                    return False
                for x in range(1, s + 1):
                    edge_label[free[k]] = x
                    if assign(k + 1, product * x):
                        return True
                    edge_label[free[k]] = 0
                return False

            start = 1
            for i in at[v]:
                if edge_label[i]:
                    start *= edge_label[i]
            return assign(0, start)

        if vertex(0):
            return s
        s += 1


def products(k, s):
    """The set of all products of k integers from 1 to s. Its size is A_k(s)."""
    result = {1}
    for _ in range(k):
        result = {p * x for p in result for x in range(1, s + 1)}
    return result


def small_graphs(data):
    for n in range(2, 41):
        n, edges = complete(n)
        vertex_labels = [2 if 2 * i > n else 1 for i in range(1, n + 1)]
        edge_labels = [2 if (i + 1) + (j + 1) > n else 1 for i, j in edges]
        need(product_degrees(n, edges, vertex_labels, edge_labels) == [2 ** i for i in range(1, n + 1)], 'complete graph %d' % n)
        need(is_product_irregular(n, edges, vertex_labels, edge_labels, 2), 'complete graph %d' % n)
    print('complete graphs with 2 to 40 vertices: labels 1 and 2, product degrees 2, 4, ..., 2^n')
    values = [strength(*cycle(n)) for n in range(3, 11)]
    need(values == [2, 2, 3, 3, 3, 3, 3, 3], 'cycles %s' % values)
    print('tvps of the cycles C_3 to C_10:', values)
    for name, entry in data['graphs'].items():
        n, edges = entry['n'], [tuple(e) for e in entry['edges']]
        d = 2 * len(edges) // n
        need(all(sum(v in e for e in edges) == d for v in range(n)), name + ' is regular')
        need(is_product_irregular(n, edges, entry['vertex_labels'], entry['edge_labels'], entry['s']), 'labeling of ' + name)
        less = len(products(d + 1, entry['s'] - 1))
        need(less < n, 'lower bound for ' + name)
        print('%s: %d vertices, degree %d, tvps = %d (with labels up to %d there are only %d products)' % (
            name, n, d, entry['s'], entry['s'] - 1, less))


# ---------------------------------------------------------------- Theorem 1.3
def primes_up_to(x):
    sieve = bytearray([1]) * (x + 1)
    sieve[0:2] = b'\0\0'
    for p in range(2, int(x ** 0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytearray(len(range(p * p, x + 1, p)))
    return [i for i in range(x + 1) if sieve[i]]


def ceil_root(value, k):
    """The least integer m with m^k >= value."""
    low, high = 0, 1
    while high ** k < value:
        high *= 2
    while high - low > 1:
        middle = (low + high) // 2
        if middle ** k >= value:
            high = middle
        else:
            low = middle
    return high


def uniform_bound(primes):
    count = 0
    largest = Fraction(0)
    for d in list(range(1, 41)) + [60, 100, 200]:
        k = d + 1
        for n in sorted({k, 2 * k, 10 * k, 16, 100, 1000, 10 ** 4, 10 ** 6, 10 ** 9}):
            if n < k:
                continue
            m = ceil_root((9 * k) ** k * n, k)                      # m = ceil(9 k n^(1/k))
            value = Fraction(2 * k * d * math.factorial(d), m ** d) + Fraction(2 * k * n * math.factorial(k), m ** k)
            need(value <= Fraction(1, 4), 'condition of the local lemma for d = %d, n = %d' % (d, n))
            largest = max(largest, value)
            if m <= len(primes):
                p = primes[m - 1]
                root = n ** (1.0 / k)
                need(p < 15 * root * (math.log(n) + k * math.log(10 * k)) * (1 - 1e-9), 'the m-th prime for d = %d, n = %d' % (d, n))
                if n >= 16 and k <= math.log(n) / math.log(math.log(n)):
                    need(p < 65 * root * math.log(n) * (1 - 1e-9), 'constant 65 for d = %d, n = %d' % (d, n))
            count += 1
    print('condition (2.1) with m = ceil(9kn^(1/k)): %d pairs (d,n), largest value %.4f' % (count, float(largest)))


def random_labelings(primes):
    """Draw labels from the first m primes and draw again where two product degrees agree."""
    rnd = random.Random(2026)
    for n, d in ((1000, 1), (1000, 2), (1000, 3), (600, 4), (400, 6), (200, 9)):
        n, edges = random_regular(n, d, rnd)
        k = d + 1
        m = ceil_root((9 * k) ** k * n, k)
        labels = primes[:m]
        vertex_labels = [rnd.choice(labels) for _ in range(n)]
        edge_labels = [rnd.choice(labels) for _ in edges]
        at = [[] for _ in range(n)]
        for i, (u, v) in enumerate(edges):
            at[u].append(i)
            at[v].append(i)
        rounds = 0
        while True:
            where = {}
            clash = None
            for v, value in enumerate(product_degrees(n, edges, vertex_labels, edge_labels)):
                if value in where:
                    clash = (where[value], v)
                    break
                where[value] = v
            if clash is None:
                break
            rounds += 1
            for v in clash:
                vertex_labels[v] = rnd.choice(labels)
                for i in at[v]:
                    edge_labels[i] = rnd.choice(labels)
        need(is_product_irregular(n, edges, vertex_labels, edge_labels, labels[-1]), 'random labeling')
        bound = 15 * n ** (1.0 / k) * (math.log(n) + k * math.log(10 * k))
        need(labels[-1] < bound, 'size of the labels')
        print('random %d-regular graph with %d vertices: labels are the first %d primes, up to %d (bound of Theorem 1.3: %d), %d repetitions' % (
            d, n, m, labels[-1], bound, rounds))


# ---------------------------------------------------------------- Lemma 4.2, disjoint edges
def disjoint_edges():
    for s in (10, 20, 50, 100, 200, 400):
        classes = {}
        seen = set()
        for x in range(1, s + 1):
            for y in range(1, s + 1):
                if x * y not in seen:
                    seen.add(x * y)
                    classes.setdefault(x, []).append(y)
        triples = []
        for x, ys in classes.items():
            for i in range(0, len(ys) - 1, 2):
                triples.append((x, ys[i], ys[i + 1]))
        need(2 * len(triples) >= len(seen) - s, 'number of pairs')
        n, edges = matching(len(triples))
        vertex_labels = [y for t in triples for y in t[1:]]
        need(is_product_irregular(n, edges, vertex_labels, [t[0] for t in triples], s), 'labeling of disjoint edges')
        print('labels up to %d: %d different products, a labeling of %d disjoint edges' % (s, len(seen), len(triples)))


# ---------------------------------------------------------------- Lemma 4.3, cycles
def is_good(s, chosen):
    """Has every component with an edge that does not contain 1 a vertex of odd degree?"""
    root = list(range(s + 1))

    def find(x):
        while root[x] != x:
            x = root[x]
        return x

    degree = [0] * (s + 1)
    for x, _, z in chosen:
        degree[x] += 1
        degree[z] += 1
        a, b = find(x), find(z)
        root[a] = b
    odd = {find(x) for x in range(1, s + 1) if degree[x] % 2}
    return all(find(x) in odd or find(x) == find(1) for x in range(1, s + 1) if degree[x])


def good_order(s):
    """Add products of the set P one at a time so that all sets on the way are good."""
    ways = {}
    for x in range(1, s + 1):
        for y in range(1, s + 1):
            for z in range(x + 1, s + 1):
                if x * y * z > s:
                    ways.setdefault(x * y * z, (x, y, z))
    rest = sorted(ways.values(), reverse=True)                       # parallel edges follow each other: a hard order for the lemma
    size = len(rest)
    chosen = []
    progress = True
    while progress:
        progress = False
        for w in list(rest):
            if is_good(s, chosen + [w]):
                chosen.append(w)
                rest.remove(w)
                progress = True
    return size, chosen


def circuit(s, triples):
    """An Eulerian circuit of the graph with the edges x-z, for (x, y, z) in triples: the list of (edge, end)."""
    at = [[] for _ in range(s + 1)]
    for i, (x, _, z) in enumerate(triples):
        at[x].append(i)
        at[z].append(i)
    used = [False] * len(triples)
    stack, result = [(1, None)], []
    while stack:
        x = stack[-1][0]
        while at[x] and used[at[x][-1]]:
            at[x].pop()
        if at[x]:
            i = at[x].pop()
            used[i] = True
            stack.append((triples[i][0] + triples[i][2] - x, i))
        else:
            result.append(stack.pop())
    need(all(used), 'the graph is connected')
    result.reverse()
    return result


def cycles():
    for s in range(6, 15):
        size, order = good_order(s)
        total = len(products(3, s))
        need(size >= total - 2 * s, 'size of P')
        need(2 * len(order) >= 2 * size - s * s, 'size of the good sets')
        last = total - (s * s + 1) // 2 - s                          # the largest n of Lemma 4.3
        longest = s + len(order)
        need(last <= longest, 'range of n')
        for n in range(max(3, s), longest + 1):
            chosen = order[:n - s]
            degree = [0] * (s + 1)
            for x, _, z in chosen:
                degree[x] += 1
                degree[z] += 1
            triples = chosen + [(1, 1, x) if x >= 2 and degree[x] % 2 else (1, x, 1) for x in range(1, s + 1)]
            walk = circuit(s, triples)
            need(len(walk) == n + 1 and walk[-1][0] == walk[0][0], 'closed walk')
            vertex_labels = [triples[i][1] for _, i in walk[1:]]
            edge_labels = [x for x, _ in walk[1:]]
            need(is_product_irregular(*cycle(n), vertex_labels, edge_labels, s), 'labeling of the cycle with %d vertices' % n)
        print('labels up to %d: %d different products; labelings of all cycles with %d to %d vertices (the lemma promises %d)' % (
            s, total, max(3, s), longest, last))


# ---------------------------------------------------------------- the bounds in the proof of Theorem 1.5
def growing_degree():
    count = 0
    for c in (1.0, 1.5, 2.0, 3.0):
        for step in range(40):
            log_n1 = 130.0 * c + 12.0 * step                         # ln N, where N = ln n
            if log_n1 > 650:
                break
            big = math.exp(log_n1)                                   # N
            low = math.log(8 * c / log_n1)                           # ln(k/N) at the lower end of (1.3)
            high = log_n1 / (20 * c)                                 # ln(k/N) at the upper end
            for i in range(201):
                ratio = math.exp(low + (high - low) * i / 200)       # k/N
                x = math.exp(1 / ratio)
                log_s = math.log(c) + 1 / ratio + log_n1             # ln S
                r = 1.26 * c * x / log_n1                            # the bound (3.2) for r/N
                if ratio <= 0.5:
                    first = ratio * (1 + math.log(1 + r / ratio))
                    need(first < 1 - 0.22 * ratio, 'the case k <= N/2')
                else:
                    r0 = 10 * c / log_n1
                    need(r < r0, 'the size of r')
                    first = r0 * (1 + math.log(1 + ratio / r0))
                    need(first <= 0.5 + r0 * (1 + math.log(log_n1)) + 1e-12, 'the case k > N/2')
                second = math.exp(log_s / 2 - log_n1) * math.log(1 + ratio * big * log_s / math.log(2))
                need(first + second < 1, 'the right side of (3.1) is smaller than N')
                count += 1
    print('proof of Theorem 1.5(a): the right side of (3.1) is smaller than N for %d triples (c, N, k)' % count)
    count = 0
    for m in range(1, 13):
        for r in list(range(m, 60)) + [100, 1000]:
            q, rest = divmod(r, m)
            top = Fraction(math.factorial(r), math.factorial(q) ** (m - rest) * math.factorial(q + 1) ** rest * m ** r)
            need(float(top) <= math.e * math.sqrt(r) * (m / r) ** (m / 2), 'Lemma 3.1 for r = %d, m = %d' % (r, m))
            count += 1
    print('Lemma 3.1: %d pairs (r, m)' % count)


def main():
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data.json'), encoding='utf-8') as f:
        data = json.load(f)
    small_graphs(data)
    primes = primes_up_to(2000000)
    uniform_bound(primes)
    random_labelings(primes)
    disjoint_edges()
    cycles()
    growing_degree()
    print('CONFIRMED')


main()
