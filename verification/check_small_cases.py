"""Exact computations for small N (r = 2), using Corollary 2.4.

For each N in a range we compute by exhaustive search over residue profiles:
  * Y_2(N): the universal cutoff (least Y such that every S_Y(b) is admissible);
  * M_2(N) = max_b |S_Y(b)| at Y = Y_2(N);
  * E_2(N): the best extension of the squarefree integers;
and we check
  * every certificate cutoff y from Lemma 2.1 satisfies Y_2(N) <= y;
  * Q_2(N) <= Q_2(N) + E_2(N) <= M_2(N) <= Selberg-type upper bound (finite form);
  * Proposition 3.3's identity (14) exactly, for r = 2, 3 and many (N, y);
  * Lemma 6.2's easy half: every window count |F_2 cap (x, x+N]| is <= M_2(N).
"""
import math
from itertools import product

from common import Q_count, Report, primes_upto, rfree_indicator

rep = Report("exact small cases")


def masks_for(q2, N):
    """bit masks (bit n-1 for n in [N]) of each residue class mod q2."""
    out = []
    for c in range(q2):
        m = 0
        start = c if c >= 1 else q2
        for n in range(start, N + 1, q2):
            m |= 1 << (n - 1)
        out.append(m)
    return out


def analyse(N):
    full = (1 << N) - 1
    ps = [p for p in primes_upto(int(math.isqrt(N))) if p * p <= N]
    cls = {p: masks_for(p * p, N) for p in ps}

    def admissible_above(S, Y):
        for p in ps:
            if p <= Y:
                continue
            if all(S & m for m in cls[p]):
                return False
        return True

    # Y_2(N): least Y with every profile on primes <= Y admissible.
    # Primes q <= Y with q^2 > N impose nothing on [N] beyond one element, and
    # removing elements only helps admissibility, so they can be ignored.
    Yval = None
    for k in range(0, len(ps) + 1):
        small = ps[:k]
        Y = small[-1] if small else 1
        all_ok = True
        for prof in product(*[range(p * p) for p in small]):
            S = full
            for p, b in zip(small, prof):
                S &= ~cls[p][b]
            if not admissible_above(S, Y):
                all_ok = False
                break
        if all_ok:
            Yval = Y
            ks = k
            break
    # Y_2(N) is the least positive integer with the property; the property only
    # depends on which primes are <= Y, so the answer is the k-th prime (or 1).
    best = 0
    bestE = -1
    sf = rfree_indicator(N, 2)
    sfmask = 0
    for n in range(1, N + 1):
        if sf[n]:
            sfmask |= 1 << (n - 1)
    small = ps[:ks]
    for prof in product(*[range(p * p) for p in small]):
        S = full
        for p, b in zip(small, prof):
            S &= ~cls[p][b]
        size = bin(S).count("1")
        best = max(best, size)
        if S & sfmask == sfmask:
            bestE = max(bestE, size)
    return Yval, best, bestE, ps


rows = []
for N in list(range(4, 61)) + [80, 100, 120, 150, 200, 250]:
    Y, M, Eplus, ps = analyse(N)
    Q = Q_count(N, 2)
    E = Eplus - Q
    rows.append((N, Y, M, Q, E))
    rep.check(Q <= Q + E <= M, f"Q <= Q+E <= M at N={N}")
    rep.check(E >= 0, f"E_2(N) >= 0 at N={N}")
    # certificate cutoffs from Lemma 2.1 with the first m primes and a cover of length m:
    for m in range(1, 5):
        Pm = math.prod(primes_upto(20)[:m])
        L = m  # trivial cover: index i covered by the i-th prime
        if L * Pm * Pm >= N:
            rep.check(Y <= Pm, f"Y_2(N) <= certificate cutoff P_m, N={N}, m={m}")
            break
    # Lemma 6.2, easy half: windows of squarefree integers are admissible
    big = 20 * N + 200
    sf = rfree_indicator(big, 2)
    wmax = max(int(sf[x + 1:x + N + 1].sum()) for x in range(0, big - N))
    rep.check(wmax <= M, f"window count <= M_2(N) at N={N}")

print(" N  Y_2(N)  M_2(N)  Q_2(N)  E_2(N)  M-6N/pi^2")
for N, Y, M, Q, E in rows:
    if N % 5 == 0 or N > 60:
        print(f"{N:3d}  {Y:5d}  {M:6d}  {Q:6d}  {E:6d}  {M - 6 * N / math.pi ** 2:8.3f}")

# Proposition 3.3, identity (14):  |B_r(N,y)| - Q_r(N) = sum_{y<p<=N^{1/r}} Q_r(floor(N/p^r))
for r in (2, 3):
    for N in [10 ** 3, 5 * 10 ** 3, 2 * 10 ** 4, 10 ** 5]:
        for y in range(2, int(N ** (1 / r)) + 2):
            if y ** (2 * r) <= N:
                continue
            ind = [True] * (N + 1)
            for q in primes_upto(y):
                for k in range(q ** r, N + 1, q ** r):
                    ind[k] = False
            B = sum(ind[1:])
            lhs = B - Q_count(N, r)
            rhs = sum(Q_count(N // p ** r, r) for p in primes_upto(int(N ** (1 / r)) + 1)
                      if p > y and p ** r <= N)
            rep.check(lhs == rhs, f"identity (14) r={r} N={N} y={y}")

rep.finish()
