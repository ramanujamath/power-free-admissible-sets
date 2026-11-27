# Large power-free admissible sets and universal prime cutoffs

**Sumit Kumar Jha** (Independent Researcher, Greater Noida, India)

Fix r ≥ 2. A set of positive integers is *r-admissible* if it misses at least one residue class modulo p^r for every prime p. The r-free integers form such a set, of density 1/ζ(r).

## Main results

- **Large admissible sets.** The largest r-admissible subset of {1,…,N} has at least
  N/ζ(r) + (r·a_r − o(1))·T_r(N) elements, where
  T_r(N) = N^{1/r} / ((log N)^{1/r} (log log N)^{(r−1)/r}) and a_r = (r/ζ(r))^{1/r}/(r−1).
  For squares this improves van Doorn–Tao by a factor of order √(log N / log log N).
- **Extensions of the r-free integers.** At least (a_r − o(1))·T_r(N) integers can be added to the r-free integers up to N while keeping admissibility.
- **Universal cutoff.** Removing one arbitrary class mod q^r for each prime q ≤ y always gives an admissible set once y^r ≥ C·N log log N / log N with C > r/ζ(r). This fails for almost all choices when C < (r−1)/ζ(r).
- **Further results.**
  - A trade-off between the r-free integers removed and the net gain.
  - The limits of covering certificates.
  - Dense intervals of r-free integers.
  - Admissible sets near the squarefree integers: E₂(N) ≪ N^{2/3}/log N.
  - Gaussian fluctuations of sifted sets.

## Repository layout

```
paper/main.tex, paper/main.pdf   the manuscript
verification/                    Python checks (numpy + scipy only)
AUDIT.md                         audit of the previous draft and list of changes
```

## Running the checks

```
cd verification
python3 run_all.py        # about 30 seconds
```

| Script | What it checks |
|---|---|
| `check_constants.py` | a_r, κ_r(C), K_r = π/sin(π/r), the algebra in Lemma 3.2 / Prop 3.4 / Cor 3.5 / Cor 6.1, and Hall's constant for σ₂² |
| `check_covers.py` | Lemma 2.2 coverings, Lemma 2.1 transfer, the finite capacity inequality (Prop 5.1), exact maximal cover lengths |
| `check_small_cases.py` | exact Y₂(N), M₂(N), E₂(N) for N ≤ 250 by exhaustive search; identity (3.5) for r = 2, 3; interval counts ≤ M₂(N) |
| `check_deletion.py` | the deletion algorithm of Lemma 3.1 on random profiles (r = 2, 3), including admissibility of the output and the budget Δ |
| `check_random_sieve.py` | the Parseval formula (8.7) and conditional-expectation identity (8.3) in exact arithmetic; Var X_∞ / N^{1/r} → σ_r² for r = 2, 3; the truncation bound (8.6) |
| `check_analytic_inputs.py` | Selberg weights (λ₁ = 1, \|λ_d\| ≤ 1, quadratic form = 1/Z_r(R)); the Lemma 4.1 inequality chain; Lemma 7.2 for N = 10⁷ and all p ≤ N^{1/3} |
| `check_cutoff_simulation.py` | Monte Carlo illustration of Theorem 1.2 and Theorem 8.1 at N = 2·10⁵ |

## Building the paper

```
cd paper && latexmk -pdf main.tex
```
