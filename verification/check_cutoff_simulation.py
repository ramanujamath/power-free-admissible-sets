"""Monte Carlo illustration of Theorem 1.2 and Theorem 8.1 (r = 2).

At the cutoff y = (C N loglog N / log N)^{1/2}:
  * for small C most random profiles give an inadmissible S_y(b)
    (Theorem 1.2 predicts this for C < (r-1) rho_r = 0.6079...);
  * for large C every sampled profile is admissible
    (Theorem 1.2 guarantees this for C > r rho_r = 1.2158... once N is large);
  * the sizes |S_y(b)| have mean N rho_2(y) and the exact variance given by the
    pair-correlation formula; this variance tends to sigma_2^2 N^{1/2}, slowly,
    as in Theorem 8.1.
These are finite-N illustrations; the theorems are asymptotic.
"""
import math

import numpy as np

from common import Report, primes_upto, rho_trunc, var_sieve

rep = Report("cutoff simulation")
rng = np.random.default_rng(5)
N = 2 * 10 ** 5
L = math.log(N)
sig2 = 0.23844338


def trial(y):
    S = np.ones(N + 1, dtype=bool)
    S[0] = False
    for q in primes_upto(int(y)):
        M = q * q
        b = int(rng.integers(M))
        S[(b if b else M)::M] = False
    idx = np.nonzero(S)[0]
    for p in primes_upto(int(N ** 0.5)):
        if p <= y:
            continue
        M = p * p
        if np.count_nonzero(np.bincount(idx % M, minlength=M)) == M:
            return False, len(idx)
    return True, len(idx)


for C, expect in [(0.05, "mostly inadmissible"), (0.2, "mostly inadmissible"),
                  (2.0, "admissible"), (4.0, "admissible")]:
    y = (C * N * math.log(L) / L) ** 0.5
    res = [trial(y) for _ in range(200)]
    frac = sum(ok for ok, _ in res) / len(res)
    sizes = np.array([s for _, s in res], dtype=float)
    mean_pred = N * rho_trunc(2, y)
    sd_exact = math.sqrt(var_sieve(N, 2, primes_upto(int(y))))
    print(f"C={C:5}: y={y:7.1f}, admissible fraction {frac:.3f} ({expect}); "
          f"mean |S| - N rho(y) = {sizes.mean() - mean_pred:7.2f}, "
          f"sample sd / exact sd = {sizes.std() / sd_exact:.3f}, exact sd/(sigma N^(1/4)) = "
          f"{sd_exact / math.sqrt(sig2 * N ** 0.5):.3f}")
    if C < 0.3:
        rep.check(frac < 0.5, f"small cutoff mostly inadmissible, C={C}")
    else:
        rep.check(frac == 1.0, f"large cutoff admissible, C={C}")
    rep.check(abs(sizes.mean() - mean_pred) < 4 * sizes.std() / math.sqrt(len(sizes)) + 1,
              f"mean matches N rho(y), C={C}")
    rep.check(0.8 < sizes.std() / sd_exact < 1.2, f"sample spread matches exact variance, C={C}")

rep.finish()
