"""Covers (Lemmas 2.1, 2.2) and covering capacity (Proposition 5.1).

  * Lemma 2.2: build explicit covers of length floor((m-s)/rho_{r,s}) from the
    first m primes, choosing the first s classes by exhaustive minimisation
    (this realises the averaging argument), and verify them.
  * Proposition 5.1 (finite form): every cover found satisfies
        (rho_r(z) - tau_z) L <= m + D_z
    and the exact maximal cover length H_r(m) for tiny m is computed by search.
  * Lemma 2.1: for profiles b chosen at random, the class a (mod p^r) given by
    the Chinese remainder theorem is empty in S_y(b).
"""
import math
import random
from itertools import product

from common import Report, crt, first_primes, primes_upto, rho_first

rep = Report("covers and covering transfer")
rnd = random.Random(2)


def uncovered(L, classes, moduli):
    cov = [False] * L
    for c, M in zip(classes, moduli):
        for j in range(c % M, L, M):
            cov[j] = True
    return [j for j in range(L) if not cov[j]]


def build_cover(r, m, s, L=None):
    """Classes c_q (mod q^r), q = first m primes, covering {0,...,L-1}."""
    qs = first_primes(m)
    mods = [q ** r for q in qs]
    R = rho_first(r, s)
    if L is None:
        L = int(math.floor((m - s) / R + 1e-12))
    best = None
    for cs in product(*[range(M) for M in mods[:s]]):
        u = uncovered(L, cs, mods[:s])
        if best is None or len(u) < len(best[1]):
            best = (cs, u)
    cs, u = best
    # averaging guarantee
    rep.check(len(u) <= math.floor(R * L + 1e-12), f"averaging bound r={r} m={m} s={s}")
    if len(u) > m - s:
        return None
    rest = list(u) + [0] * (m - s - len(u))
    classes = list(cs) + rest
    rep.check(not uncovered(L, classes, mods), f"cover valid r={r} m={m} s={s} L={L}")
    return L, classes, qs


covers = {}
for r in (2, 3):
    for m in range(1, 9):
        for s in range(0, min(m, 3)):
            if r == 3 and s > 2:
                continue
            res = build_cover(r, m, s)
            if res:
                L, cl, qs = res
                covers.setdefault((r, m), []).append((L, cl, qs, s))
    for m in range(1, 9):
        best = max(covers[(r, m)], key=lambda t: t[0])
        print(f"r={r} m={m}: Lemma 2.2 cover length {best[0]} (s={best[3]}), "
              f"zeta(r)*m = {m / rho_first(r, 50):.2f}")

# Finite capacity bound used in Proposition 5.1: (rho_r(z) - tau_z) L <= m + D_z
for (r, m), lst in covers.items():
    for L, cl, qs, s in lst:
        for z in (2, 3, 5):
            Dz = 1
            rz = 1.0
            for q in primes_upto(z):
                Dz *= q ** r
                rz *= 1 - q ** (-r)
            tau = sum(q ** (-r) for q in primes_upto(10 ** 5) if q > z)
            rep.check((rz - tau) * L <= m + Dz + 1e-9, f"capacity bound r={r} m={m} z={z}")

# Exact H_2(m) for the first m primes, m <= 4 (exhaustive), versus Lemma 2.2.
def max_cover_length(mods):
    best = 0
    for cs in product(*[range(M) for M in mods]):
        L = 0
        while any((L - c) % M == 0 for c, M in zip(cs, mods)):
            L += 1
        best = max(best, L)
    return best

for m in range(1, 5):
    qs = first_primes(m)
    H = max_cover_length([q * q for q in qs])
    constructed = max(t[0] for t in covers[(2, m)])
    rep.check(H >= constructed, f"exact cover length >= construction, m={m}")
    print(f"first {m} prime squares: exact maximal cover length {H}, construction {constructed}")

# Lemma 2.1: covering transfer.
for r in (2, 3):
    for (rr, m), lst in covers.items():
        if rr != r or m > 5:
            continue
        L, cl, qs, s = max(lst, key=lambda t: t[0])
        P = math.prod(qs)
        y = P  # smallest admissible choice
        N = L * y ** r
        small = primes_upto(y)
        for trial in range(30):
            b = {q: rnd.randrange(q ** r) for q in small}
            for p in [p for p in primes_upto(int(N ** (1 / r)) + 2) if p > y and p ** r <= N][:6]:
                pr = p ** r
                a, Mod = crt([(b[q] - c * pr) % q ** r for q, c in zip(qs, cl)], [q ** r for q in qs])
                if a == 0:
                    a = Mod
                rep.check(1 <= a < pr, "CRT representative below p^r")
                # every element of [N] in the class a mod p^r is excluded by some q in Q
                ok = True
                for n in range(a, N + 1, pr):
                    if not any((n - b[q]) % q ** r == 0 for q in qs):
                        ok = False
                        break
                rep.check(ok, f"transfer: class empty, r={r} m={m} p={p}")

rep.finish()
