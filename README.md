# Grothendieck–Serre for quasi-split exceptional groups in mixed characteristic

Qian Peng and Peiwei Wu · December 29, 2026  
Correspondence with [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

Let $R$ be a Noetherian regular local ring of mixed characteristic $(0,p)$ and $K$ its fraction field. Ramification is allowed. The results require no Henselian hypothesis or restriction on the size or perfection of the residue field.

| Group | Arbitrary dimension | Excellent dimension three | Conclusion |
| --- | --- | --- | --- |
| Quasi-split reductive groups with geometric simple factors of types $F_4,E_6,E_7$ | $p>3$ | Every prime | Trivial kernel, Theorem 1.1 |
| Every form of $G_2$ | Odd $p$ | Every prime | Injectivity, Theorem 1.2 |
| Split $E_8$ | $p>3$ | Every prime | A generically trivial torsor is trivial exactly when its twist has a proper parabolic over $R$, Corollary 8.1 |

Theorem 1.1 includes outer $E_6$, central quotients, central tori and permutations of simple factors. Trivial kernel means that the only class mapping to the distinguished point of $H^1(K,G)$ is the distinguished point of $H^1(R,G)$. Injectivity compares every pair of classes.

## Reading guide

- Section 2 lifts a simply connected torsor to an unramified local ring. A rational point on the quotient alone does not give generic triviality of the lift.
- Sections 3–4 extend the prime-to-$p$ Rost components using degree-three étale cohomology with divisible coefficients. Enlarging the finite type model kills those components.
- Sections 5–6 give a separate proof on excellent threefolds. Residual intersections produce a finite flat local complete intersection carrying a flag. Its rank survives lifting, so restriction and corestriction apply in characteristic zero.
- Section 7 compares octonion norms by splitting off a hyperbolic plane and applying the split $D_7$ case. Section 8 gives the Levi calculation and the limits of the argument.

The paper leaves open general comparison for arbitrary inner twists in the first row, the remaining small-prime cases in ramified dimension at least three, and the existence of the required parabolic for the $E_8$ twist. It does not settle the full Grothendieck–Serre conjecture.

Theorem 1.2 independently reproves the full $G_2$ result of [Odd multisections and Grothendieck–Serre over ramified local rings](https://doi.org/10.5281/zenodo.25718657). In excellent dimension three and mixed characteristic, Lemmas 4(a) and 5 of that paper already give a monogenic finite étale algebra of rank $1$ modulo $M$ for the schemes in Theorem 5.1.

Sections 3 and 5 compare the proofs with [Feld’s Gersten injectivity with invertible finite coefficients](https://arxiv.org/abs/2611.36727v2). His Theorem 10.5 gives the generic injectivity used in Section 4 after passage to a filtered colimit. His Theorem 7.18(i) gives the multisections in Theorem 5.1 once a regular projective model is available. Section 6 explains how to use a splitting algebra to trivialize the original torsor by applying the Rost invariant to the lift. Both arguments for Theorem 1.1 are independent of these preprints.

## Reproduction

From the directory containing the six files, run

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The bibliography is part of the source. Tectonic needs access to its standard bundle on first use. The verification program uses Python 3.8 or later and only the standard library. It reads the Levi table in the adjacent LaTeX source, writes no files and requires no network access.

| Calculation | Finite range |
| --- | --- |
| Cyclic operation in §3 | Primes 2, 3, 5, 7 and 11, lengths 1 through 9, mixed binary words, cyclic tensor quotients and coniveau bidegrees |
| Moving in §5 | All square matrices of sizes 2 and 3 over the fields of orders 2 and 3, 27 truncated-polynomial colon ideals and 1,848 two-cut degree examples |
| Transfer in §6 | 5,236 weighted degree and exponent cases, using three Artin factors and cyclic groups of orders 2, 6, 12 and 60 |
| Cancellation in §7 | All 2,136 ordered hyperbolic pairs across five rank-four models over the integers modulo 2, 3 and 4 |
| Levi factors in §8 | All 240 roots of $E_8$ and the eight maximal-parabolic diagrams and prime ranges printed in the paper |

A successful run prints one line for each family of checks and a final pass message. The program checks these finite identities and examples. It cannot verify the general cohomological or geometric arguments, the scope of the cited theorems, or the conjecture.
