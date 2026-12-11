# Chapter 19. The Problem after 2026: Overview, Questions and Progress

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 19. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter presents the Linnik Goldbach problem as it stood in 2026: how many powers of 2, K, must be added to two primes to represent every large even integer. It uses the circle method with the prime sum S and the dyadic sum G and the single inequality of Pintz and Ruzsa in three constants: the level c_1 of the minor arc bound for the dyadic sum, the sieve constant C_1 for prime pairs, and the dyadic constants A(k) and R_0 coming from singular series. It reviews Lichtman's level of distribution beyond the square root, giving C_1 = 6.7814, and the values of K in the unrefereed Johnston and Trudgian preprint: six under GRH, four under the Elliott Halberstam conjecture, and unconditional seven missing by less than half of one percent, compared with Li and Liu (six without GRH, five under GRH). Computation reproduces c_1 to seven digits from the transfer operator of the doubling map, whose matrix in the Fourier basis is made of modified Bessel functions, computes R_0 of Romanov's theorem directly, finding a value above the published upper bound, and gives an exact positive series for A(k). The pressure of the dyadic sum is shown not to be a Bernstein exponent, so it carries no Thorin measure. A table of main results lists their status, conditional on the announced GRH proof, numerical, or proved.

## From the literature

- Linnik's theorem on primes and powers of 2 (Linnik 1953), Gallagher (1975), Liu, Liu and Wang (1998), and Heath Brown and Puchta (2002).
- The criterion of Pintz and Ruzsa (2003, 2020), with eight powers unconditionally (Pintz and Ruzsa 2020).
- The sieve constant 8, Chen (1978), Wu (2004), and Lichtman's level of distribution 153/256 (2023, building on Maynard).
- Johnston and Trudgian and Li and Liu (2026 preprints), and the zero density estimate of Chen, Gupta and Li (2025 preprint).
- Romanov's constant (Pintz 2006; Elsholtz and Schlage Puchta 2018) and the enclosure of R_0 (Platt and Trudgian 2015).
- The proof of GRH announced by Alpoge in 2026, unrefereed, on which conditional statements rest.

## New results

<!-- results:begin -->
- [Transfer operator of the dyadic cosine sum has a Bessel matrix](../RESULTS.md#dyadic_transfer_operator_bessel_matrix) (Proposition 19.8, page 256; proved): The transfer operator for the doubling map with a cosine weight has the modified Bessel functions as the entries of its matrix in the Fourier basis. New in this book.
- [Minor arc exponent needed for seven powers of 2 with the 2026 sieve constant](../RESULTS.md#k7_threshold_minor_arc_exponent) (Proposition 19.9, page 258; conditional on the unrefereed 2026 preprint of Johnston and Trudgian giving the prime pair sieve constant C_1=6.7814 (building on Lichtman)): If the sieve constant 6.7814 of the Johnston and Trudgian preprint is granted, seven powers of 2 follow from a minor arc exponent below 0.7995, a tiny saving over the unconditional 4/5, by the Pintz and Ruzsa criterion and a numerical evaluation. New in this book.
- [Exact positive series for the dyadic constant A(k)](../RESULTS.md#dyadic_bias_series_positive_terms) (Proposition 19.10, page 259; conditional on the exchange of the limit in L with the sum over d in the derivation, which the book states it has not justified): The dyadic bias constant in the Linnik Goldbach criterion is written as a series of positive terms over odd squarefree moduli, assuming a limit and a sum may be exchanged. New in this book.
- [The pressure of the dyadic cosine sum is not the exponent of an infinitely divisible law](../RESULTS.md#dyadic_pressure_not_infinitely_divisible) (Proposition 19.11, page 263; proved): The pressure of the doubling map with a cosine weight cannot come from any infinitely divisible law on the real line, so it has no Thorin measure in the two sided sense. New in this book.
- [Upward one sided exponent of the dyadic sum is not a Bernstein function](../RESULTS.md#dyadic_pressure_upward_not_bernstein) (Proposition 19.12, page 263; proved): The exponent built from the nonnegative sum of one minus cosines is bounded with a negative third derivative at the origin, so it is not a Bernstein function and carries no Thorin measure. New in this book.
- [Downward one sided exponent of the dyadic sum fails the Bernstein test (computed)](../RESULTS.md#dyadic_pressure_downward_not_bernstein) (Proposition 19.13, page 263; computed): The exponent built from the nonnegative sum of one plus cosines passes four differencing tests and fails the fifth, by a computation in high precision arithmetic. New in this book.
<!-- results:end -->

## Key terms

Linnik Goldbach problem, Linnik's problem, powers of 2, Pintz Ruzsa criterion, Romanov constant, R_0, level c_1, sieve constant, dyadic sum, A(k), Thorin positivity, least prime in arithmetic progression, Linnik constant, fourth moment, Lichtman, level of distribution, Elliott Halberstam conjecture, transfer operator, doubling map, modified Bessel function, Bernstein function, minor arc exponent, Johnston and Trudgian
