# Exact tests, on small random posets, of the order relations used in Sections 2 and 4 of the paper. Integers and fractions only.
# nu_A(x) = probability that x is the first element of a uniform linear extension of the finite poset A.
#   (1) Lemma 5(a): A a down-set of A', x minimal:  |A| nu_A(x) <= |A'| nu_A'(x)
#   (2) Lemma 5(b): U an up-set of A, x in U minimal in A:  |A| nu_A(x) <= |U| nu_U(x)
#   (3) equation (2): |A| nu_A(x)/T is the mean of |A_r| nu_{A_r}(x)/r, tested for r/T = 1/3
#   (4) the largest value of the sum of nu_B(x), x in W, over the down-sets B with k elements does not increase with k
# Controls: three wrong statements that must be violated.
import random, sys
from fractions import Fraction as F
from math import comb
random.seed(20261223)
N, POSETS = 7, 160

def random_poset(n, k):
    """k even: two-dimensional order; k odd: transitive closure of a random relation. Returns the list of strict down-sets as bit masks."""
    if k % 2 == 0:
        y = list(range(n)); random.shuffle(y)
        return [sum(1 << i for i in range(j) if y[i] < y[j]) for j in range(n)]
    below = []
    p = random.choice([0.15, 0.3, 0.5])
    for j in range(n):
        m = 0
        for i in range(j):
            if random.random() < p: m |= 1 << i | below[i]
        below.append(m)
    return below

def test(below, n):
    full = (1 << n) - 1
    above = [sum(1 << j for j in range(n) if below[j] >> i & 1) for i in range(n)]
    size = [bin(S).count('1') for S in range(1 << n)]
    ext = [1] + [0] * full                      # ext[S] = number of linear extensions of the induced order on S (remove a maximal element)
    for S in range(1, 1 << n):
        ext[S] = sum(ext[S ^ 1 << j] for j in range(n) if S >> j & 1 and not above[j] & S)
    first = lambda S, x: ext[S ^ 1 << x]        # number of extensions of S that begin with x (x minimal in S)
    mins = [x for x in range(n) if not below[x]]
    downs = [S for S in range(1, 1 << n) if all(below[j] & ~S == 0 for j in range(n) if S >> j & 1)]
    ups = [S for S in range(1, 1 << n) if all(above[j] & ~S == 0 for j in range(n) if S >> j & 1)]
    c = dict.fromkeys(('a', 'b', 'strict', 'bad', 'identity', 'badid', 'sums', 'badsum', 'c1', 'c2', 'c3'), 0)
    e = ext[full]
    for x in mins:
        f = first(full, x)
        for S in downs:
            if S >> x & 1:
                l, r = size[S] * first(S, x) * e, n * f * ext[S]
                c['a'] += 1; c['bad'] += l > r; c['strict'] += l < r
                c['c1'] += first(S, x) * e > f * ext[S]          # control 1: (1) without the factors |A|, |A'|
        for S in ups:
            if S >> x & 1:
                l, r = n * f * ext[S], size[S] * first(S, x) * e
                c['b'] += 1; c['bad'] += l > r; c['strict'] += l < r
        for S in range(1, 1 << n):
            if S >> x & 1: c['c2'] += n * f * ext[S] > size[S] * first(S, x) * e   # control 2: (2) for arbitrary subsets U
        rho = F(1, 3); mean = F(0); wrong = F(0)
        for S in downs:
            if S >> x & 1:
                k = size[S]; pr = comb(n, k) * rho**k * (1 - rho)**(n - k) * F(ext[S] * ext[full ^ S], e)
                nu = F(first(S, x), ext[S]); mean += pr * k * nu / rho; wrong += pr * nu
        c['identity'] += 1; c['badid'] += mean != F(n * f, e)
        c['c3'] += wrong != F(f, e)                              # control 3: (3) for nu instead of |A| nu / T
    W = [x for x in mins if random.random() < 0.6] or mins[:1]
    best = [F(0)] * (n + 1)
    for S in downs:
        best[size[S]] = max(best[size[S]], sum(F(first(S, x), ext[S]) for x in W if S >> x & 1))
    for k in range(1, n): c['sums'] += 1; c['badsum'] += best[k + 1] > best[k]
    return c

tot = {}
for k in range(POSETS):
    for key, v in test(random_poset(N, k), N).items(): tot[key] = tot.get(key, 0) + v
print(POSETS, "random posets with", N, "elements, half of them two-dimensional")
print("Lemma 5(a):", tot['a'], "comparisons; Lemma 5(b):", tot['b'], "comparisons; strict in", tot['strict'], "cases; violated in", tot['bad'])
print("equation (2):", tot['identity'], "exact identities, wrong:", tot['badid'])
print("largest sums over down-sets of k elements:", tot['sums'], "comparisons, violated:", tot['badsum'])
print("control 1, Lemma 5(a) without the factors |A| and |A'|: violated", tot['c1'], "times (must be > 0)")
print("control 2, Lemma 5(b) for subsets that are not up-sets: violated", tot['c2'], "times (must be > 0)")
print("control 3, equation (2) for nu instead of the density: wrong", tot['c3'], "times (must be > 0)")
bad = sum(tot[k] for k in ('bad', 'badid', 'badsum')) + sum(tot[k] == 0 for k in ('c1', 'c2', 'c3', 'strict'))
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT %d CHECKS FAILED" % bad)
sys.exit(bad != 0)
