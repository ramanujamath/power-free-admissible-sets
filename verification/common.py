"""Shared helpers for the verification scripts.

Only the Python standard library, numpy and scipy are used.
"""
import math
from itertools import product

import numpy as np


def primes_upto(n):
    """Return the primes <= n as a Python list."""
    if n < 2:
        return []
    sieve = np.ones(n + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return np.nonzero(sieve)[0].tolist()


def first_primes(m):
    """Return the first m primes."""
    if m == 0:
        return []
    bound = 16
    while True:
        ps = primes_upto(bound)
        if len(ps) >= m:
            return ps[:m]
        bound *= 2


def rho(r, prime_bound=10 ** 6):
    """Numerical value of 1/zeta(r)."""
    from scipy.special import zeta
    return 1.0 / zeta(r)


def rho_trunc(r, y):
    """rho_r(y) = prod_{q <= y} (1 - q^{-r})."""
    out = 1.0
    for q in primes_upto(int(y)):
        out *= 1.0 - q ** (-r)
    return out


def rho_first(r, s):
    """rho_{r,s} = prod over the first s primes of (1 - q^{-r})."""
    out = 1.0
    for q in first_primes(s):
        out *= 1.0 - q ** (-r)
    return out


def rfree_indicator(n, r):
    """Boolean array ind[0..n], ind[k] True iff k >= 1 is r-free."""
    ind = np.ones(n + 1, dtype=bool)
    ind[0] = False
    for q in primes_upto(int(round(n ** (1.0 / r))) + 1):
        qr = q ** r
        if qr > n:
            break
        ind[qr::qr] = False
    return ind


def Q_count(t, r):
    """Q_r(t) = number of r-free integers in [1, t] (exact)."""
    t = int(t)
    if t < 1:
        return 0
    return int(rfree_indicator(t, r).sum())


def crt(residues, moduli):
    """Chinese remainder theorem for pairwise coprime moduli; returns x in [0, M)."""
    x, M = 0, 1
    for a, m in zip(residues, moduli):
        # solve x + M*k = a (mod m)
        k = ((a - x) * pow(M, -1, m)) % m
        x += M * k
        M *= m
    return x % M, M


def is_admissible(A, N, r):
    """A is a set (or sorted list) of integers in [1, N]. Check r-admissibility."""
    A = np.asarray(sorted(A), dtype=np.int64)
    for p in primes_upto(int(round(N ** (1.0 / r))) + 1):
        pr = p ** r
        if pr > N:
            break
        if np.count_nonzero(np.bincount(A % pr, minlength=pr)) == pr:
            return False
    return True


def T_scale(N, r):
    L = math.log(N)
    LL = math.log(L)
    return N ** (1.0 / r) / (L ** (1.0 / r) * LL ** ((r - 1.0) / r))


def U_scale(N, r):
    L = math.log(N)
    LL = math.log(L)
    return (N * LL / L) ** (1.0 / r)


def var_sieve(N, r, qs):
    """Var of the number of n <= N surviving one uniform class mod q^r for q in qs."""
    qs = np.asarray(qs, dtype=np.float64)
    w = qs ** (-r)
    log_rho = np.sum(np.log1p(-w))
    log_two = np.sum(np.log1p(-2 * w))
    ratio = np.log1p(-w) - np.log1p(-2 * w)
    logc = np.full(N, log_two)
    for q, lr in zip(qs.astype(np.int64), ratio):
        qr = int(q) ** r
        if qr >= N:
            continue
        logc[qr::qr] += lr
    rho2 = math.exp(2 * log_rho)
    c = np.exp(logc) - rho2
    h = np.arange(N, dtype=np.float64)
    weights = (N - h)
    tot = N * (math.exp(log_rho) - rho2) + 2 * math.fsum((weights[1:] * c[1:]).tolist())
    return tot


class Report:
    """Tiny pass/fail bookkeeping so each script ends with a summary line."""

    def __init__(self, name):
        self.name = name
        self.ok = 0
        self.bad = []

    def check(self, cond, label):
        if cond:
            self.ok += 1
        else:
            self.bad.append(label)
            print("  FAIL:", label)

    def finish(self):
        status = "PASS" if not self.bad else "FAIL"
        print(f"[{status}] {self.name}: {self.ok} checks passed, {len(self.bad)} failed")
        return not self.bad
