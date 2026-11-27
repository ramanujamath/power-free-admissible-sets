# Audit of the manuscript

This is an audit of the November 2026 draft ("Squarefree Admissible Sets Research Note", 26 pp.) and a list of what changed in the rewrite (`paper/main.tex`, 18 pp.).

## Summary

The main results (Theorems 1.1 and 1.2, the deletion lemma, the capacity bound, the dense-interval corollary, the typical-size theorem and the Selberg appendix) hold up when checked line by line. The constants were recomputed independently, and the finite statements were tested by the scripts in `verification/`.

One result had to be weakened. In the draft, Theorem 7.1 (the exponent 47/72) rested on Nunes's 25/36 equidistribution theorem applied to the **non-squarefree** moduli p². Nunes's theorem is proved only for squarefree moduli. The rewrite gives an unconditional, elementary version with exponent 2/3 and a log saving. The 47/72 statement is kept as a clearly labelled conditional remark.

## Mathematical findings

| # | Location (draft) | Finding | Action |
|---|---|---|---|
| 1 | §7, eq. (30), Lemma 7.3, Thm 7.1 | **Gap.** The proof uses Nunes's 25/36 equidistribution theorem for modulus q = p² (classes coprime to p). Nunes (Mathematika 2017, arXiv:1605.03347, Thm 1.1) proves it only for **squarefree** q. Mangerel's survey sentence, which the draft cited, states the range "for all moduli", but that is not what Nunes proves. The draft itself said that removing the squarefree-modulus restriction was "essential". | Replaced Lemma 7.3 with an elementary, self-contained count, valid for every p, with error O(N^{1/3} + N^{2/3}/p²). Theorem 7.1 is now unconditional with G(A) ≪ N^{2/3}/log N + …, so E₂(N) ≪ N^{2/3}/log N (a log saving over Selberg). The 47/72 exponent is moved to Remark 7.4 as conditional on the p²-modulus range. |
| 2 | Lemma 3.2 proof | Nonzero summands give p ≤ z, not p < z (equality is possible when s = 0). | Corrected. The endpoint is absorbed in the error either way. |
| 3 | Lemma 3.1, eq. (11) | The summand needs the floor: (⌊R⌈N/p^r⌉⌋ − t)₊. The PDF rendering lost the brackets, but the proof uses ⌊RL⌋. | Written explicitly. |
| 4 | Appendix A | The draft's claim \|λ_d\| ≤ ζ(r) is true but weak. The standard bound is \|λ_d\| ≤ 1. | Proved \|λ_d\| ≤ 1 in one line and used it. |
| 5 | §8 | The identification of the random-sieve moments with the limiting short-interval moments of GMR was asserted without justification. | Added a justification: the k-point correlations agree, by independence on one side and Mirsky's theorem on the other. |
| 6 | §8, eq. (37) | The constant σ_r² came from specialising GMR's formula. | Checked numerically for r = 2, 3 (exact variance from pair correlations, N up to 4·10⁶; ratio within 1%). For r = 2 it equals Hall's constant. |
| 7 | Lemma 4.1 | K_r was left as an integral. | Closed form K_r = π/sin(π/r) (verified numerically). |
| 8 | Cor. 3.5, Prop. 3.4, Cor. 6.1 | Algebra checked: the closed form, the limiting deletion coefficient and the identity for d_r all agree. | No change needed. |

## Notation clashes removed

The draft reused several symbols:
- F_r was both the r-free set and a covering length; the covering length is now H*_r.
- D was used for D_z, D(A), the divisor bound and the Dirichlet kernel; these are now W_r(z), D(A), an inline bound and Φ_N.
- G was both G(R) (Selberg) and G(A); the Selberg sum is now Z_r(R).
- τ was both τ_z and a parameter in Prop. 3.4; the tail sum is now ω_r(z).
- d was both d_r and a cutoff parameter in §6; the cutoff parameter is now c.
- B was both the sifting set {q^r} and B_r(N,y); the sifting set is now 𝔅.
- J_r(d) was defined twice; it is now defined once, in the notation section.

## References

- **van Doorn–Tao (Acta Arith. 224 (2026) 173–195)**, **GMR (Crelle 795 (2023))**, **Grimmett (MPCPS 121 (1997))**, **Mangerel (FMS 9 (2021))**, **Nunes (Mathematika 63 (2017))**: confirmed to exist with the stated bibliographic data.
- **Jiang, arXiv:2609.09221v3**: exists. Note that arXiv:2609.25457 (Appendix B) points out three incorrect steps in Jiang's *arguments* (not in the stated asymptotics). The paper only cites Jiang for comparison and proves its own capacity bound (Prop. 5.1), so nothing depends on it.
- **Kitamura (Lean repository)** and **Ho (note on Erdős problem 675)**: could not be located independently. They are cited only for priority and context, and no proof depends on them.
- **GMR Proposition 1.9 / Theorem 1.10 numbering**: kept from the draft. The B-free generality is confirmed by GMR's abstract, but the theorem numbers were not re-checked against the published version.
- Added: **Mirsky (1949)** for the correlations of r-free integers.

## Prose and structure

- Every symbol is now defined before use, in one notation section, and recalled where it is needed.
- Section 1 now gives the problem, the scales, the definition of the universal cutoff, the main theorems, a list of the further results, the method and earlier work, and notation.
- Hedging and meta-commentary are cut. Jargon such as "certificate", "profile" and "transfer" is explained when first used.
- Author information comes from the draft (Sumit Kumar Jha, Independent Researcher, Greater Noida). The data-availability statement now points to this repository.
