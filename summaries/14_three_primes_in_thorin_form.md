# Chapter 14. Three Primes in Thorin Form

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 14. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter treats the ternary Goldbach problem, the sum of three primes, as the control experiment for the binary problem. It studies the averaged ternary count G_3(x), the summatory function of the three fold convolution of the von Mangoldt function, and derives an unconditional decomposition into a main term x^3/6, a sum over the nontrivial zeros of zeta with weights 3/(rho(rho+1)(rho+2)), a second order term with an endpoint effect, and convolution errors. Under RH this gives a ternary analogue of Fujii's formula, and in Thorin coordinates the zero sum is an integral against the Thorin measure, to which the sign rule applies. Linnik's Laplace transform S(z)^k and Landau's theorem show that one sided bounds of size x to the power k minus one half plus epsilon for the averaged count of sums of k primes are equivalent to RH. The chapter then writes Linnik's density method for ternary Goldbach in Laplace form: each zero contributes a Gamma kernel Gamma(rho) z^(-rho) to the exponentially weighted prime sum, with decay factor exp(-delta gamma), tested numerically at N = 2000 along a major arc. It explains why the method stops at three primes: the minor arc L2 norm is fixed by Parseval, while for two primes only Parseval is available.

## From the literature

- Ternary Goldbach for large odd numbers (Vinogradov 1937) and for all odd numbers (Helfgott 2013, arXiv 2015); the Hardy and Littlewood result under GRH (1923).
- Fujii's formula for the averaged binary count (Fujii 1991; Bhowmik and Schlage Puchta 2010), and the equivalence of RH with a square root error (Granville 2007; Bhowmik and Halupczok 2018).
- Linnik's density method and density theorems for zeros of L functions (Linnik 1946).
- Landau's theorem on Laplace transforms of nonnegative functions, and the zero counting formula of Riemann and von Mangoldt.

## New results

<!-- results:begin -->
- [Decomposition of the averaged ternary Goldbach count](../RESULTS.md#ternary_decomposition) (Proposition 14.1, page 162; proved): The summatory function of the three prime count splits unconditionally into a main term, a sum over zeros of zeta, a second order term and convolution error terms. New in this book.
- [Ternary analogue of Fujii's formula under RH](../RESULTS.md#ternary_fujii_formula) (Corollary 14.2, page 162; conditional on the Riemann hypothesis): Under RH the averaged count of sums of three primes equals its main term plus a zero sum, with error of order x squared times a power of log x. New in this book.
- [The averaged ternary prime count is equivalent to RH](../RESULTS.md#ternary_count_equivalent_to_rh) (Theorem 14.3, page 165; proved): A one sided or two sided bound of size x to the 5/2 plus epsilon for the averaged count of sums of three primes is equivalent to the Riemann hypothesis. This is the case of three primes of the criterion for k primes. New in this book.
- [A new proof of Granville's equivalence for two primes, and its extension to sums of k primes](../RESULTS.md#k_prime_count_equivalent_to_rh) (Theorem 14.4, page 166; proved): For every number k of primes at least two, the averaged count of sums of k primes has error of size x to the k minus 1/2 plus epsilon, or satisfies either one sided bound of that size, exactly when RH holds; for two primes the two sided form is Granville's equivalence, and the proof through Landau's theorem applied to Linnik's exponential sum on the real axis is new. New in this book.
<!-- results:end -->

## Key terms

ternary Goldbach problem, sum of three primes, Vinogradov three primes theorem, averaged Goldbach count, Fujii formula, Riemann hypothesis equivalence, Laplace transform, Landau theorem, Thorin measure, sign rule, circle method, minor arcs, von Mangoldt convolution, explicit formula, Linnik density method, density theorem, Gamma kernel, exponential sum over primes, Goldbach Vinogradov theorem, major arcs, random phases, Parseval
