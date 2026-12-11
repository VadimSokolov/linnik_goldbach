# Chapter 13. Goldbach in Arithmetic Progressions

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 13. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter studies Goldbach counts split by the residue class of the summands, which gives a Goldbach count twisted by a Dirichlet character. For an odd primitive character it proves an unconditional decomposition of the twisted count into a zero sum over the zeros of the Dirichlet L function, a linear term from L'(0,chi)/L(0,chi), and a self convolution term. It computes the zeros of the L functions of the characters of conductor 4 and 3 below height 110 and shows that twisted counts up to 5 times 10^7 reproduce them, so the extra Thorin atoms of the Dedekind zeta functions of the Gaussian and Eisenstein fields are heard in Goldbach counts. A Goldbach race between classes modulo 4 and 3 is analysed: under GRH, linear independence of ordinates and a bound for the self convolution term it is unbiased in the limit. A balance theorem shows that GRH for a real primitive odd character is equivalent to the smoothed twisted count being O(N^(1+epsilon)). Pointwise, the chapter computes for every N up to 2 times 10^7 the exceptions for eleven pairs of classes modulo 3, 4, 5 and 8, finds short lists whose largest member is 458, and measures a bias toward the class 3 modulo 4 of about 58.5 percent, explained heuristically by Chebyshev's bias. These are computations, not theorems.

## From the literature

- Goldbach representations in arithmetic progressions and zeros of Dirichlet L functions (Bhowmik, Halupczok, Matsumoto and Suzuki 2019).
- Chebyshev's bias in prime number races (Rubinstein and Sarnak 1994), the model for the Goldbach race.
- The Kronecker and Weyl equidistribution theorem, the Gil Pelaez inversion formula, and the explicit formula for psi(x, chi).
- The circle method count of Goldbach representations and its exceptional set under GRH (Hardy and Littlewood 1924).

## New results

<!-- results:begin -->
- [Decomposition of the twisted Goldbach count](../RESULTS.md#twisted_goldbach_decomposition) (Proposition 13.1, page 153; proved): The Goldbach count twisted by an odd primitive Dirichlet character splits into a zero sum over the zeros of the L function, a linear term, and a self convolution term. New in this book.
- [Balance of smoothed Goldbach counts is equivalent to GRH for a character](../RESULTS.md#balance_of_smoothed_goldbach_counts) (Theorem 13.2, page 156; proved): For a real primitive odd character, GRH for its L function is equivalent to the twisted smoothed Goldbach count being of size at most N to the power one plus epsilon, so the counts of n congruent to 2 and 0 mod 4 balance. New in this book.
<!-- results:end -->

## Key terms

Goldbach in arithmetic progressions, twisted Goldbach count, restricted Goldbach problem, Dirichlet character, Dirichlet L function zeros, GRH criterion, Goldbach race, Chebyshev bias, Gaussian field, Dedekind zeta function, imaginary quadratic field, smoothed Goldbach count, Kronecker Weyl, Thorin measure of L functions, prime pairs in arithmetic progressions, computed exceptions, fast Fourier transform
