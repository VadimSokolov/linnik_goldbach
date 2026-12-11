# Chapter 3. Linnik's Arithmetic of Zeros and Powers of Two

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 3. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter treats Linnik's arithmetic of zeros and its use for Goldbach with powers of two. It first shows how zeros of Dirichlet L functions yield primes in arithmetic progressions: the large sieve, the least prime in a progression and its Linnik constant, the zero free region with at most one exceptional (Siegel) zero, Linnik's log free zero density theorem, the quantitative Deuring Heilbronn phenomenon, and the density and dispersion methods. It then asks whether every large even number is a sum of two primes and a bounded number K of powers of two, reviewing binary and ternary Goldbach, exceptional sets and Linnik's circle method theorem with its records for K. Its own contribution is the Linnik budget, an inequality combining a major arc bound, a sieve mean value and a lacunary bound, with proofs that Holder type arguments cannot give fewer than three powers of two and that two powers is a minor arc problem. Finally it computes the large deviation rate of the lacunary sum over powers of two as a Legendre transform of the pressure of a transfer operator for the doubling map; the exact exponent is conditional on a hypothesis on the minimiser, checked numerically.

## From the literature

- The large sieve (Linnik 1941) and the Bombieri Vinogradov theorem.
- The least prime in a progression is at most q^ell (Linnik 1944), with ell at most 5 (Xylouris 2011); a 2026 preprint of Naslund claims 3.99.
- The zero free region, log free density and Deuring Heilbronn phenomenon (Linnik; Motohashi 1975, 1977); the density method (1946) and dispersion method (1961).
- Ternary Goldbach (Vinogradov 1937; Helfgott 2015), Chen's theorem (1973), exceptional sets (Montgomery and Vaughan 1975).
- Linnik's theorem with K powers of two (Linnik 1951, 1953; Gallagher) and records of Heath Brown and Puchta (2002), Pintz and Ruzsa (2003, 2020), Johnston and Trudgian and Li and Liu (2026 preprints).
- Large deviations (Dembo and Zeitouni 1998; Ruelle 1978) and for real lacunary sums (Aistleitner, Gantert, Kabluchko, Prochno and Ramanan 2023).

## New results

<!-- results:begin -->
- [The Linnik budget for powers of two](../RESULTS.md#linnik_budget_proposition) (Proposition 3.5, page 24; proved): A schematic inequality showing how a major arc lower bound, a mean value bound and a lacunary bound on the powers of two combine to give Linnik's theorem once the number K of powers of two is large enough. New in this book.
- [Holder type arguments cannot give fewer than three powers of two](../RESULTS.md#linnik_budget_floor_k3) (Corollary 3.6, page 24; proved): Any argument of the form of the Linnik budget inequality needs at least three powers of two in Linnik's theorem. New in this book.
- [Two powers of two is a minor arc problem](../RESULTS.md#two_powers_minor_arc_problem) (Proposition 3.7, page 24; proved): The major arcs carry a vanishing share of the fourth moment of the lacunary sum of powers of two when their number is polylogarithmic, so the case of two powers of two lies on the minor arcs. New in this book.
- [Pressure of the doubling map for the lacunary exponential sum](../RESULTS.md#lacunary_pressure_doubling_map) (Proposition 3.8, page 26; proved): The logarithmic moment generating rate of the lacunary sum of powers of two exists and is the log of the leading eigenvalue of a weighted transfer operator of the doubling map. New in this book.
- [Exact large deviation exponent of the complex lacunary sum over powers of two](../RESULTS.md#exact_lacunary_exponent) (Theorem 3.9, page 26; conditional on the location of the minimiser in the interior of the domain of the rate function, checked numerically): The measure of the set where the sum of e(2^k alpha) is large decays at an exact exponential rate given by a Legendre transform of the pressure; granted a hypothesis on the minimiser that the book checks numerically, the computed rates show that the constants of Pintz and Ruzsa and of Johnston and Trudgian cannot be improved for that set. Large deviation principles for the real lacunary sums are due to Aistleitner, Gantert, Kabluchko, Prochno and Ramanan (2023) and Fruhwirth, Juhos and Prochno (2022); the result here concerns the complex sum, the modulus of which defines the sets of the records. New in this book.
<!-- results:end -->

## Key terms

Linnik, large sieve, least prime in an arithmetic progression, Linnik constant, zero free region, Siegel zero, log free zero density, Deuring Heilbronn phenomenon, density method, dispersion method, binary Goldbach, ternary Goldbach, Linnik's theorem, powers of two, circle method, major arcs, minor arcs, parity problem, Linnik budget, lacunary exponential sum, large deviations, pressure, transfer operator, doubling map, Heath Brown Puchta, Pintz Ruzsa
