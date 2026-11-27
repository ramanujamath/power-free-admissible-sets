"""Lemma 3.1 (partial covering and deletion), run as an explicit algorithm.

For r = 2, 3, several (N, m, s), random profiles b and the zero profile:
  1. form S_y(b) with y = P_m;
  2. for each prime p with y < p and p^r <= N, put L = ceil(N/p^r), choose the
     first s classes to minimise the uncovered indices (checking the averaging
     bound <= floor(R L)), hand the remaining t = m - s primes to uncovered
     indices, and build a_p by the Chinese remainder theorem;
  3. check that the class a_p (mod p^r) meets S_y(b) in at most
     (floor(R L) - t)_+ elements, delete it, and finally
  4. check that the result is r-admissible and that the number of deletions is
     at most Delta_r(N; y, m, s).
For the zero profile the script also reports the numbers in Proposition 3.4.
"""
import math
import random
from itertools import product

import numpy as np

from common import Q_count, Report, crt, first_primes, is_admissible, primes_upto, rho_first

rep = Report("deletion lemma (Lemma 3.1)")
rnd = random.Random(3)


def best_first_classes(L, mods):
    best = None
    for cs in product(*[range(M) for M in mods]):
        cov = np.zeros(L, dtype=bool)
        for c, M in zip(cs, mods):
            cov[c % M::M] = True
        u = np.nonzero(~cov)[0]
        if best is None or len(u) < len(best[1]):
            best = (cs, u)
            if len(u) == 0:
                break
    return best


def run(r, N, m, s, b=None):
    qs = first_primes(m)
    y = math.prod(qs)
    R = rho_first(r, s)
    t = m - s
    smallp = primes_upto(y)
    if b is None:
        b = {q: rnd.randrange(q ** r) for q in smallp}
    S = np.ones(N + 1, dtype=bool)
    S[0] = False
    for q in smallp:
        M = q ** r
        start = b[q] % M
        if start == 0:
            start = M
        S[start::M] = False
    size0 = int(S.sum())
    budget = 0
    deleted = 0
    for p in primes_upto(int(round(N ** (1 / r))) + 1):
        pr = p ** r
        if p <= y or pr > N:
            continue
        L = -(-N // pr)
        cs, u = best_first_classes(L, [q ** r for q in qs[:s]])
        rep.check(len(u) <= math.floor(R * L + 1e-12), "averaging bound")
        rest = list(u[:t]) + [0] * max(0, t - len(u))
        classes = list(cs) + rest
        a, Mod = crt([(b[q] - c * pr) % q ** r for q, c in zip(qs, classes)], [q ** r for q in qs])
        if a == 0:
            a = Mod
        rep.check(a < pr, "a_p < p^r")
        summand = max(0, math.floor(R * L + 1e-12) - t)
        budget += summand
        hit = np.nonzero(S[a::pr])[0]
        rep.check(len(hit) <= summand, f"class meets S in <= summand, p={p}")
        deleted += len(hit)
        S[a::pr] = False
    A = np.nonzero(S)[0].tolist()
    rep.check(is_admissible(A, N, r), f"result admissible r={r} N={N} m={m} s={s}")
    rep.check(deleted <= budget, "deletions <= Delta")
    return size0, deleted, budget, len(A)


for r, N, cases in [(2, 3 * 10 ** 5, [(3, 1), (3, 2), (4, 1), (4, 2), (4, 3)]),
                    (3, 3 * 10 ** 6, [(3, 1), (3, 2), (4, 2)])]:
    Q = Q_count(N, r)
    for m, s in cases:
        for trial in range(4):
            size0, dele, budget, sizeA = run(r, N, m, s)
        z = {q: 0 for q in primes_upto(math.prod(first_primes(m)))}
        size0, dele, budget, sizeA = run(r, N, m, s, z)
        print(f"r={r} N={N} m={m} s={s} y={math.prod(first_primes(m))}: zero profile |B|-Q={size0-Q}, "
              f"deleted {dele} (budget {budget}), |A|-Q={sizeA-Q}, |A|-rho N={sizeA-N/ __import__('scipy.special').special.zeta(r):.1f}")

rep.finish()
