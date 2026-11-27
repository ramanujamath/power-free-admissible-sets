"""Analytic inputs: Selberg weights (Appendix A), the bound in Lemma 4.1, and the
squarefree counts in classes modulo p^2 (Lemmas 7.2 and 7.3).

  * Appendix A: with exact rational arithmetic, lambda_1 = 1, |lambda_d| <= 1,
    and the quadratic form sum lambda_d lambda_e / lcm(d,e)^r equals 1/G(R).
  * Lemma 4.1: h! e_h(q^{-r} : q in Q) <= exp(-(r-1) h log h + K_r h), with
    K_r = pi / sin(pi / r), for several finite sets of primes Q.
  * Lemma 7.3: for N = 10^7 and every prime p <= N^{1/3} and every class
    1 <= a < p^2, the number of squarefree n <= N with n = a (mod p^2) differs
    from rho_2 N/(p^2 - 1) by at most a constant times N^{1/3} + N^{2/3}/p^2;
    and m_p(N) >= rho_2 N/(2 p^2) in the range used by Theorem 7.1.
"""
import math
from fractions import Fraction

import numpy as np

from common import Report, primes_upto, rfree_indicator

rep = Report("analytic inputs")


# ---------- Selberg weights ----------
def mu(n):
    res, k = 1, n
    p = 2
    while p * p <= k:
        if k % p == 0:
            k //= p
            if k % p == 0:
                return 0
            res = -res
        p += 1
    return -res if k > 1 else res


def J(d, r):
    out = Fraction(d ** r)
    k, p = d, 2
    while p * p <= k:
        if k % p == 0:
            out *= 1 - Fraction(1, p ** r)
            while k % p == 0:
                k //= p
        p += 1
    if k > 1:
        out *= 1 - Fraction(1, k ** r)
    return out


for r in (2, 3):
    for R in (5, 12, 30):
        G = sum(Fraction(mu(k) ** 2) / J(k, r) for k in range(1, R + 1))
        lam = {}
        for d in range(1, R + 1):
            if mu(d) == 0:
                continue
            inner = sum(Fraction(mu(k) ** 2) / J(k, r) for k in range(1, R // d + 1) if math.gcd(k, d) == 1)
            lam[d] = mu(d) * Fraction(d ** r) / (J(d, r) * G) * inner
        rep.check(lam[1] == 1, f"lambda_1 = 1, r={r}, R={R}")
        rep.check(all(abs(v) <= 1 for v in lam.values()), f"|lambda_d| <= 1, r={r}, R={R}")
        Qf = sum(lam[d] * lam[e] / Fraction(math.lcm(d, e) ** r) for d in lam for e in lam)
        rep.check(Qf == 1 / G, f"quadratic form = 1/G(R), r={r}, R={R}")


# ---------- Lemma 4.1 chain ----------
def elem_sym(vals, hmax):
    e = [1.0] + [0.0] * hmax
    for v in vals:
        for k in range(hmax, 0, -1):
            e[k] += e[k - 1] * v
    return e


for r in (2, 3, 4):
    K = math.pi / math.sin(math.pi / r)
    for lo in (1, 10, 100):
        qs = [q for q in primes_upto(20000) if q > lo]
        e = elem_sym([q ** (-r) for q in qs], 40)
        for h in range(1, 41):
            lhs = math.lgamma(h + 1) + math.log(e[h]) if e[h] > 0 else -math.inf
            rhs = -(r - 1) * h * math.log(h) + K * h
            rep.check(lhs <= rhs + 1e-9, f"Lemma 4.1 chain r={r} h={h} lo={lo}")


# ---------- Lemma 7.3 ----------
N = 10 ** 7
rho2 = 6 / math.pi ** 2
sf = rfree_indicator(N, 2)
nums = np.nonzero(sf)[0].astype(np.int64)
worst = 0.0
P = int(round(N ** (1 / 3)))
for p in primes_upto(P):
    q = p * p
    counts = np.bincount(nums % q, minlength=q)[1:]  # classes 1..q-1
    main = rho2 * N / (q - 1)
    err = np.max(np.abs(counts - main))
    worst = max(worst, err / (N ** (1 / 3) + N ** (2 / 3) / q))
    if p <= 0.5 * N ** (1 / 3):
        rep.check(counts.min() >= rho2 * N / (2 * q), f"m_p(N) >= rho N/(2p^2), p={p}")
print(f"Lemma 7.3 at N=10^7: max |count - rho N/(p^2-1)| / (N^(1/3) + N^(2/3)/p^2) = {worst:.3f} "
      f"over primes p <= {P}")
rep.check(worst < 3, "Lemma 7.3 error of the stated shape with a small constant")

rep.finish()
