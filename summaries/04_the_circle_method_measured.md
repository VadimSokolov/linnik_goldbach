# Chapter 4. The Circle Method, Measured

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 4. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter measures the circle method for Goldbach numerically and brackets Linnik's problem with two classical results. For the exponentially smoothed generating function of the primes with N equal to 2^18 it evaluates S(alpha) at 2^23 points, splits the circle into major and minor arcs, and measures how well the major arcs predict Goldbach counts and how far the Parseval bound on the minor arcs misses. It computes by fast Fourier transform the mean value of |S|^2|T|^2 that controls Linnik's budget, compares it with the Hardy and Littlewood prediction and with sieve constants, and finds that three powers of two suffice in the range; a proved explicit formula shows that under GRH the zeros are almost free on the major arcs. Romanoff proved in 1934 that integers p + 2^k have positive lower density, and Erdos showed in 1950 that a progression of odd numbers avoids that form. Romanoff's argument is a second moment bound, and the prime pair conjecture gives the lower density 0.30767, conditional on uniformity at differences of powers of two. The chapter computes the true density up to 2^28, rebuilds the Erdos covering congruences, and proves that no covering obstruction exists for sums of two primes. These are computations, not proofs for all N.

## From the literature

- The explicit formula at a rational point and the prime pair conjecture with singular series (Hardy and Littlewood 1923).
- Sieve constants 8 (Heath Brown and Puchta) and 6.7814 (Lichtman 2023), used by Johnston and Trudgian (2026 preprint).
- Integers p + 2^k have positive lower density (Romanoff 1934), with a covering progression of odd numbers outside that form (Erdos 1950).
- The lower density 0.107648 (Elsholtz and Schlage Puchta 2018) and the computed density of 2^n + p (Del Corso, Del Corso, Dvornicich and Romani 2020).
- Odd numbers not of the form p + 2^a + 2^b (Crocker 1971).

## New results

<!-- results:begin -->
- [Romanoff lower density bound with Hardy Littlewood constants](../RESULTS.md#romanoff_bound_true_constants) (Proposition 4.3, page 36; conditional on the Hardy and Littlewood prime pair asymptotic holding uniformly for the shifts 2^{k'}-2^k): If the Hardy and Littlewood prime pair count holds uniformly at differences of powers of two, the Cauchy and Schwarz bound for integers of the form prime plus power of two tends to 0.30767. New in this book.
- [No covering congruence obstruction for sums of two primes](../RESULTS.md#no_covering_obstruction_two_primes) (Proposition 4.4, page 37; proved): Unlike the Erdős covering progression for a prime plus a power of two, no system of congruences can by divisibility alone stop an even number from being a sum of two primes. New in this book.
<!-- results:end -->

## Key terms

circle method, Goldbach count, smoothed von Mangoldt sum, major arcs, minor arcs, Parseval, binary barrier, singular series, Hardy Littlewood conjecture, prime pairs, upper bound sieve, fast Fourier transform, explicit formula, Linnik budget, Romanoff's theorem, p + 2^k, Erdos covering congruences, Crocker, second moment, lower density, twin prime constant
