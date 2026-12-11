# Chapter 16. Goldbach over $\mathbb{F}_2[t]$, Where RH Is a Theorem

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 16. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter tests the thesis that zeros do not reach binary Goldbach in a setting where RH is a theorem, the polynomial ring F_2[t] over the field with two elements. The zeta function of F_q[t] has no zeros, the Dirichlet L functions are polynomials with roots controlled by Weil's bound, and the Thorin measure of each is a finite union of arithmetic progressions of atoms. The chapter computes the number of representations of every admissible polynomial of degree at most 23 as a sum of two primes, by a Walsh and Hadamard transform with an exclusive or convolution, and finds every admissible polynomial of degree 4 to 23 represented. Characters of F_2^n are identified with Laurent series, and the major arcs are the characters of low linear complexity, computed by the Berlekamp and Massey algorithm. Exponential sums at rationals are evaluated to square root error, the major arcs reproduce the counts to within 1.8 percent, and the minor arc bound misses by a factor of nine for two primes but wins for three. The binary problem over F_2[t] stays open.

## From the literature

- The Riemann hypothesis for curves over finite fields and Weil's bound for L functions (Weil 1948).
- The ternary Goldbach theorem over F_q[t] (Hayes 1966).
- The prime polynomial theorem.
- The Berlekamp and Massey shift register algorithm (Massey 1969).

## New results

<!-- results:begin -->
- [Binary Goldbach over F_2[t] verified up to degree 23](../RESULTS.md#ff_goldbach_computation) (Proposition 16.1, page 189; computed): Every admissible polynomial over the field with two elements of degree 4 to 23 is a sum of a prime of that degree and a prime of lower degree, by exhaustive computation. New in this book.
- [Walsh coefficients of primes at rational characters over F_2[t]](../RESULTS.md#ff_exponential_sums_at_rationals) (Proposition 16.2, page 190; proved): At a rational character with small denominator g, the Walsh coefficient of the indicator of primes of degree n is the Ramanujan sum main term plus a Weil error of square root size. New in this book.
<!-- results:end -->

## Key terms

function field Goldbach, polynomial Goldbach, F_2[t], finite field Goldbach, Weil bound, Riemann hypothesis over function fields, Walsh Hadamard transform, Walsh coefficients, linear complexity, Berlekamp Massey, major arcs, minor arcs, circle method, prime polynomial theorem, Laurent series, Thorin measure
