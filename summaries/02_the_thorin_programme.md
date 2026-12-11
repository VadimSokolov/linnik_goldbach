# Chapter 2. The Thorin Programme

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 2. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter collects the tools of the Thorin programme. A generalised gamma convolution (GGC) is a law on the half line whose Laplace transform is the exponential of minus a drift plus an integral of log(1 + s/t) against a Thorin measure. The central tool is the 2 sin^2 lemma, an identity that writes the Levy kernel e^(-wx) + wx - 1 as an integral of the Thorin kernel against a nonnegative density, with the transport proposition turning a positive Levy measure into a positive Thorin measure. A dictionary gives Thorin readings of zeros of the Riemann xi function, off line zeros, Siegel zeros, zero free regions and Goldbach counts, and the Polya kernel is set in the normalisation of de Bruijn and Newman. Under RH the reciprocal xi function has a Thorin measure that is a sum of point masses at squared zero ordinates; positivity of the transported measure at the critical level stays open. The Stieltjes calculus follows: Bondesson's hyperbolic complete monotonicity (HCM) criterion, the Hadamard product reading of xi at 1, 2 and 3, and the law X_RH, with cumulants, a density by Fourier inversion and an exponential right tail, under RH with simple zeros.

## From the literature

- Generalised gamma convolutions and Thorin measures (Thorin 1977, Bondesson 1992), including that the lognormal law is a GGC.
- The Thorin programme in its earlier form (Polson 2017, arXiv), and the authors' book Computing the Riemann Hypothesis (Polson and Sokolov 2026).
- The Polya kernel of xi, in the normalisation of de Bruijn and Newman.
- The Stieltjes inversion formula and Bondesson's HCM theorem (Bondesson 1992).
- Cramer's mean square for the prime number theorem under RH.

## New results

<!-- results:begin -->
- [The 2 sin squared lemma (Levy kernel as a Thorin integral)](../RESULTS.md#two_sin_squared_lemma) (Lemma 2.1, page 8; proved): The Levy kernel e^{-wx}+wx-1 is written as an integral of the Thorin kernel log(1+u/z) against an explicit nonnegative density. First stated in Polson (2017), On Hilbert's 8th problem, arXiv:1708.02653.
- [Transport of a Levy measure to a Thorin measure](../RESULTS.md#thorin_transport) (Proposition 2.2, page 9; proved): A positive Levy measure in the logarithmic derivative of a positive function is transported to a positive Thorin measure, so the compensated reciprocal is a generalised gamma convolution in the variable u. First stated in Polson (2017), On Hilbert's 8th problem, arXiv:1708.02653.
- [Density and exponential tail of the law of X_RH](../RESULTS.md#density_and_tail_of_x_rh) (Proposition 2.7, page 14; conditional on the Riemann hypothesis; simplicity of the zeros of the Riemann zeta function): Under RH with simple zeros the random variable X_RH has a continuous density whose right tail is an explicit constant times an exponential with rate the square of the first zero ordinate. New in this book.
<!-- results:end -->

## Key terms

Thorin programme, generalised gamma convolution, GGC, Thorin measure, Levy measure, 2 sin^2 lemma, transport, Laplace transform, Polya kernel, de Bruijn Newman, Riemann xi function, reciprocal xi function, Stieltjes transform, hyperbolic complete monotonicity, HCM, Bondesson, cumulants, Hadamard product, X_RH, Fourier inversion, Cramer mean square, Riemann hypothesis, off line zero, Siegel zero
