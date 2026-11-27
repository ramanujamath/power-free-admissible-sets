"""Constants and algebraic identities used in the paper.

Checks:
  * a_r, r*a_r and the r = 2 specialisations (Theorem 1.1, Theorem 1.2).
  * The limit of the deletion coefficient in Lemma 3.2 / Proposition 3.4.
  * The closed form in Corollary 3.5 against a direct numerical optimisation.
  * The identity behind Corollary 6.1.
  * Finiteness of K_r (Lemma 4.1).
  * The r = 2 case of the variance constant sigma_r^2 (Hall's constant).
  * The direct-averaging constant kappa_r(C) at C = r rho_r equals a_r.
"""
import math
import random

from scipy import integrate, optimize
from scipy.special import zeta

from common import Report, primes_upto

rep = Report("constants and identities")
rnd = random.Random(1)

for r in range(2, 7):
    rho = 1 / zeta(r)
    a = (r * rho) ** (1 / r) / (r - 1)
    kappa = lambda C: r * rho / (r - 1) * C ** (-(r - 1) / r)
    rep.check(abs(kappa(r * rho) - a) < 1e-13, f"kappa_r(r rho_r) = a_r, r={r}")

    # Lemma 3.2 algebra: rho N sum_{p>y} p^{-r} gives r rho/(r-1) c^{1-r} T;
    # lower constant  r d/(r-1) - c - r(R-rho) c^{1-r}/(r-1)  with d^r = rR.
    for _ in range(20):
        R = rho * (1 + rnd.random())
        d = (r * R) ** (1 / r)
        c = d * rnd.random()
        gain = r * rho / (r - 1) * c ** (1 - r)
        delta = r * R / (r - 1) * (c ** (1 - r) - d ** (1 - r)) - (d - c)
        lhs = gain - delta
        rhs = r * d / (r - 1) - c - r * (R - rho) / (r - 1) * c ** (1 - r)
        rep.check(abs(lhs - rhs) < 1e-9 * max(1, abs(lhs)), f"Lemma 3.2 combination, r={r}")

    # Proposition 3.4: with R = rho, d = (r rho)^{1/r}, c = tau d:
    for _ in range(20):
        tau = rnd.random()
        d = (r * rho) ** (1 / r)
        c = tau * d
        delta = r * rho / (r - 1) * (c ** (1 - r) - d ** (1 - r)) - (d - c)
        target = a * (tau ** (1 - r) - r + (r - 1) * tau)
        rep.check(abs(delta - target) < 1e-9 * max(1, abs(target)), f"Prop 3.4 coefficient, r={r}")
        gain0 = r * rho / (r - 1) * c ** (1 - r)
        rep.check(abs(gain0 - a * tau ** (1 - r)) < 1e-9 * gain0, f"Prop 3.4 initial gain, r={r}")
        rep.check(target >= -1e-12, f"deletion coefficient nonnegative, r={r}")

    # Corollary 6.1 identity: r rho/(r-1) ((r-1) beta / r^2)^{1-r} = a_r (d_r/beta)^{r-1}
    d_r = r * r * (r * rho) ** (1 / r) / (r - 1)
    for _ in range(10):
        beta = d_r * (0.5 + 3 * rnd.random())
        lhs = r * rho / (r - 1) * ((r - 1) * beta / r ** 2) ** (1 - r)
        rhs = a * (d_r / beta) ** (r - 1)
        rep.check(abs(lhs - rhs) < 1e-9 * rhs, f"Cor 6.1 identity, r={r}")

    # Lemma 4.1: K_r = int_0^inf log(1 + u^{-r}) du is finite; closed form pi/sin(pi/r).
    K, _ = integrate.quad(lambda u: math.log1p(u ** (-r)) if u > 0 else 0.0, 0, 1)
    K2, _ = integrate.quad(lambda u: math.log1p(u ** (-r)), 1, math.inf)
    Kr = K + K2
    rep.check(abs(Kr - math.pi / math.sin(math.pi / r)) < 1e-6, f"K_r = pi/sin(pi/r), r={r}")

    print(f"r={r}: rho_r={rho:.10f}  a_r={a:.10f}  r*a_r={r*a:.10f}  "
          f"(r-1)rho_r={(r-1)*rho:.6f}  r rho_r={r*rho:.6f}  K_r={Kr:.6f}")

# r = 2 specialisations.
rho2 = 6 / math.pi ** 2
a2 = (2 * rho2) ** 0.5
rep.check(abs(a2 - math.sqrt(12) / math.pi) < 1e-14, "a_2 = sqrt(12)/pi")
rep.check(abs(2 * a2 - 2 * math.sqrt(12) / math.pi) < 1e-14, "2 a_2 = 2 sqrt(12)/pi")
rep.check(abs(math.sqrt(rho2) - math.sqrt(6) / math.pi) < 1e-14, "sqrt(rho_2) = sqrt 6 / pi")
rep.check(abs(math.sqrt(2 * rho2) - math.sqrt(12) / math.pi) < 1e-14, "sqrt(2 rho_2) = sqrt 12 / pi")

# Corollary 3.5: maximise a(2 - tau) subject to a (1-tau)^2/tau <= delta.
for delta in [0.01, 0.1, 0.5, 1, 2, 5, 20, 100]:
    closed = a2 - delta / 2 + 0.5 * math.sqrt(delta ** 2 + 4 * a2 * delta)
    tau_star = optimize.brentq(lambda t: a2 * (1 - t) ** 2 / t - delta, 1e-12, 1 - 1e-15)
    direct = a2 * (2 - tau_star)
    rep.check(abs(closed - direct) < 1e-9, f"Cor 3.5 closed form, delta={delta}")
    rep.check(a2 < closed < 2 * a2, f"Cor 3.5 range, delta={delta}")

# Hall's variance constant for squarefrees equals the r = 2 case of the general formula.
def sigma2(r, P=2 * 10 ** 6):
    prod = 1.0
    for q in primes_upto(P):
        prod *= 1 - 2 * q ** (-r) + 2 * q ** (-(r + 1)) - q ** (-2)
    return (zeta(2 - 1 / r) * (2 * math.pi) ** (1 / r) / math.pi ** 2
            * math.cos(math.pi / (2 * r)) * math.gamma(1 - 1 / r) * prod)

hall = zeta(1.5) / math.pi
prod_hall = 1.0
for q in primes_upto(2 * 10 ** 6):
    prod_hall *= 1 - 3 / q ** 2 + 2 / q ** 3
hall *= prod_hall
s2 = sigma2(2)
rep.check(abs(s2 - hall) < 1e-12, "sigma_2^2 equals Hall's constant")
for r in range(2, 6):
    print(f"sigma_{r}^2 ~ {sigma2(r):.8f}")

rep.finish()
