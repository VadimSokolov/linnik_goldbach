# Chapter 12. Zeros in the Goldbach Count

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 12. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter asks how the zeros of the Riemann zeta function appear in Goldbach counts. It studies the averaged binary Goldbach count G(x), the sum of the von Mangoldt convolution psi_2(n) over n up to x, and Fujii's explicit formula for it under RH, whose secondary term is a sum over zeros written as a Thorin functional. It proves an exact unconditional decomposition of G(x) into main term, zero sum, a linear term from log 2 pi, and the self convolution of the prime remainder, and explains the positive mean and the even odd asymmetry of the last term. A sign rule decides whether a one sided bound on a prime sum can detect a real zero. Numerical work with exact counts up to 5 times 10^7 recovers the first zeros from the Fourier spectrum and measures the singular series comet, a variance law and the tails of the deviations. The chapter then asks whether a one sided bound on an average Goldbach count gives RH, using the exponentially smoothed count, the exact square of the smoothed Chebyshev function. A Mellin explicit formula and a Landau argument show that a lower bound N^2 minus C N^(1+theta) is equivalent to a zero free half plane Re s greater than theta, so RH is equivalent to theta one half; a sparse window version is proved only up to a stated check. The smoothed count is numerically almost blind to zeros. Neither RH nor binary Goldbach is proved.

## From the literature

- Fujii's average Goldbach formula under RH (Fujii 1991), the lower bound Omega(x log log x) (Bhowmik and Schlage Puchta 2010), and an unconditional version (Goldston and Suriajaya 2022).
- Granville's equivalence of RH with an error bound for the average Goldbach count (Granville 2007), completed by Bhowmik and Halupczok (2018).
- The mean square bound for the Goldbach count (Hardy and Littlewood 1924), the Rosser and Schoenfeld bound (1962), and Ingham's explicit formula (1932).
- Landau's theorem on Dirichlet series with a nonnegative function, used through the windowed theorem for the announced proof of GRH (Alpoge, 2026), a hypothesis only.

## New results

<!-- results:begin -->
- [Fujii zero sum of the averaged Goldbach count as a Thorin functional](../RESULTS.md#goldbach_average_zero_sum_thorin_functional) (Proposition 12.3, page 137; conditional on the Riemann hypothesis): Under RH the zero sum in Fujii's formula for the averaged Goldbach count is an absolutely convergent integral of an explicit kernel against the Thorin measure of the zeta zeros. New in this book.
- [Sign rule for one sided bounds that detect a real zero](../RESULTS.md#sign_rule_one_sided_bounds) (Proposition 12.4, page 138; proved): Whether an upper or a lower bound on a smoothed prime sum can rule out a real zeta zero is decided by the sign of the weight of that zero in the explicit formula. New in this book.
- [Endpoint term and the mean of the second order Goldbach residual](../RESULTS.md#goldbach_endpoint_term) (Proposition 12.6, page 140; proved): Half of the endpoint value of the Goldbach representation function explains the positive mean and the even odd asymmetry of the second order term in Fujii's formula. New in this book.
- [Pointwise lower bound on the Goldbach count implies a sum of two primes](../RESULTS.md#goldbach_pointwise_criterion) (Proposition 12.8, page 142; proved): A lower bound of size root n times log n on the weighted Goldbach count of an even number already forces it to be a sum of two primes. New in this book.
- [One sided smoothed Goldbach criterion for RH](../RESULTS.md#one_sided_smoothed_goldbach_criterion) (Theorem 12.11, page 148; proved): The exponentially smoothed Goldbach count is an exact square, and a one sided lower bound on it is equivalent to the Riemann hypothesis. New in this book.
<!-- results:end -->

## Key terms

Goldbach count, binary Goldbach problem, averaged Goldbach representation function, Fujii formula, zeta zeros in additive problems, explicit formula, von Mangoldt convolution, Thorin measure, singular series, Goldbach comet, Goldbach variance, sign rule, one sided bound, smoothed Goldbach count, exponential smoothing, Goldbach and RH criterion, zero free half plane, Landau theorem, Mellin transform, windowed criterion
