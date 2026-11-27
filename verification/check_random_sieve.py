"""The random sieve (Section 8).

  * Exact checks (rational arithmetic, full enumeration of profiles):
      - the Fourier/Parseval variance formula (39);
      - the conditional-expectation identity (34) for a finite sieve;
      - the orthogonal decomposition Var X_v = alpha^2 Var X_y + E|R|^2 and the
        description of E|R|^2 as the part of (39) with a prime factor > y.
  * Numerical checks for large N:
      - Var X_inf / N^{1/r} approaches sigma_r^2 from (37), for r = 2, 3;
      - the residual E|X_inf - alpha_y X_y|^2 is small compared with N^{1/r}
        and with the right-hand side of (38).
"""
import math
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.special import zeta

from common import Report, primes_upto, var_sieve

rep = Report("random sieve")


# ---------- exact checks ----------
def survivors(N, prof, mods):
    return [n for n in range(1, N + 1) if all((n - b) % M for b, M in zip(prof, mods))]


def exact_stats(r, N, qs):
    mods = [q ** r for q in qs]
    profs = list(product(*[range(M) for M in mods]))
    P = Fraction(1, len(profs))
    vals = {pf: len(survivors(N, pf, mods)) for pf in profs}
    mean = sum(vals.values()) * P
    var = sum((v - mean) ** 2 for v in vals.values()) * P
    return profs, vals, mean, var


def fourier_var(r, N, qs, restrict_above=None):
    """Right-hand side of (39) for the sieve by qs (optionally only d with a prime > y)."""
    rho_v = Fraction(1)
    for q in qs:
        rho_v *= 1 - Fraction(1, q ** r)
    total = Fraction(0)
    for k in range(1, 1 << len(qs)):
        sub = [q for i, q in enumerate(qs) if k >> i & 1]
        if restrict_above is not None and max(sub) <= restrict_above:
            continue
        d = math.prod(sub)
        J = math.prod(q ** r - 1 for q in sub)
        dr = d ** r
        # sum over a in R_r(d) of |D_N(a/d^r)|^2, computed exactly by orthogonality:
        # |D_N(a/d^r)|^2 = sum_{n,n'} e(a(n-n')/d^r); sum over a with q^r !| a for q | d
        # equals sum_{n,n'} prod_{q|d} (q^r [n=n' mod q^r] - 1) * (d^r/q^r ... ) -- do it directly:
        s = 0
        for n in range(1, N + 1):
            for n2 in range(1, N + 1):
                prodq = 1
                for q in sub:
                    prodq *= (q ** r if (n - n2) % q ** r == 0 else 0) - 1
                s += prodq
        total += rho_v ** 2 / Fraction(J) ** 2 * s
    return total


for r, N, qs, y in [(2, 12, [2, 3], 2), (2, 30, [2, 3, 5], 3), (3, 40, [2, 3], 2)]:
    profs, vals, mean, var = exact_stats(r, N, qs)
    rho_v = math.prod(1 - Fraction(1, q ** r) for q in qs)
    rep.check(mean == N * rho_v, f"mean = N rho(v), r={r}, N={N}")
    rep.check(var == fourier_var(r, N, qs), f"Parseval formula (39), r={r}, N={N}, primes {qs}")
    # conditional expectation onto the classes with q <= y
    small = [q for q in qs if q <= y]
    rho_y = math.prod(1 - Fraction(1, q ** r) for q in small)
    alpha = rho_v / rho_y
    mods = [q ** r for q in qs]
    groups = {}
    for pf, v in vals.items():
        groups.setdefault(pf[:len(small)], []).append(v)
    resid = Fraction(0)
    ok = True
    for key, lst in groups.items():
        Xy = len(survivors(N, key, mods[:len(small)]))
        cond = Fraction(sum(lst), len(lst))
        ok &= cond == alpha * Xy
        resid += sum((v - alpha * Xy) ** 2 for v in lst)
    resid /= len(profs)
    rep.check(ok, f"identity (34) for a finite sieve, r={r}, N={N}")
    rep.check(resid == fourier_var(r, N, qs, restrict_above=y),
              f"residual = part of (39) with a prime factor > y, r={r}, N={N}")
    _, valsy, meany, vary = exact_stats(r, N, small)
    rep.check(var == alpha ** 2 * vary + resid, f"orthogonal decomposition, r={r}, N={N}")


# ---------- numerical variance ----------
def sigma2(r, P=2 * 10 ** 6):
    prod = 1.0
    for q in primes_upto(P):
        prod *= 1 - 2 * q ** (-r) + 2 * q ** (-(r + 1)) - q ** (-2)
    return (zeta(2 - 1 / r) * (2 * math.pi) ** (1 / r) / math.pi ** 2
            * math.cos(math.pi / (2 * r)) * math.gamma(1 - 1 / r) * prod)


for r, Ns, Pbig in [(2, [10 ** 4, 10 ** 5, 10 ** 6, 4 * 10 ** 6], 2 * 10 ** 7),
                    (3, [10 ** 4, 10 ** 5, 10 ** 6, 4 * 10 ** 6], 2 * 10 ** 6)]:
    s2 = sigma2(r)
    allp = primes_upto(Pbig)
    prev = None
    for N in Ns:
        V = var_sieve(N, r, allp)
        ratio = V / (s2 * N ** (1 / r))
        print(f"r={r} N={N:>8}: Var/(sigma^2 N^(1/r)) = {ratio:.4f}")
        prev = ratio
    rep.check(abs(prev - 1) < 0.05, f"variance constant (37) matches, r={r}")

# residual (38) at the cutoff (4) with C = 3 (r = 2)
r = 2
for N in [10 ** 5, 10 ** 6, 4 * 10 ** 6]:
    L = math.log(N)
    y = (3 * N * math.log(L) / L) ** 0.5
    allp = primes_upto(2 * 10 ** 7)
    sm = [q for q in allp if q <= y]
    Vinf = var_sieve(N, r, allp)
    Vy = var_sieve(N, r, sm)
    alpha = math.prod(1 - q ** -2.0 for q in allp if q > y)
    resid = Vinf - alpha ** 2 * Vy
    x = N ** 0.5
    rhs = x * sum(1 / q for q in allp if y < q <= x) + N * sum(q ** -2.0 for q in allp if q > x)
    print(f"N={N}: residual {resid:.3f}, N^(1/2) = {x:.1f}, RHS of (38) = {rhs:.2f}")
    rep.check(0 <= resid <= rhs * 4, f"residual within (38), N={N}")

rep.finish()
