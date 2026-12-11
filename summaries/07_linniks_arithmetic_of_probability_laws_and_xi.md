# Chapter 7. Linnik's Arithmetic of Probability Laws and $\Xi$

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 7. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter asks which laws can be components of a given probability law, the arithmetic of probability laws of Linnik and Ostrovskii, and applies it to the Riemann xi function. A law is a component of P when P is a convolution of it with another law. The tools are the class I0 of laws with no indecomposable components, entire characteristic functions with their order, type and zeros, and ridge functions, together with the Marcinkiewicz, Goldberg and Ostrovskii and Kamynin and Ostrovskii theorems, and the Linnik laws with characteristic function 1/(1+|t|^alpha) among generalised gamma convolutions (GGC), Bondesson classes and HCM variables. The Polya kernel is positive, so Xi(t)/Xi(0) is the characteristic function of the Polya law, an entire ridge function of order one, unconditionally. The ridge inequality alone cannot force the zeros onto the critical line, and the Sondow and Dumitrescu monotone ridge form of RH is checked on a grid. A GGC whose Thorin measure has an atom of mass at least one lies outside I0, so the reciprocal law under RH has indecomposable components. Every component of the Polya law has an entire characteristic function of order at most one, and the Polya law has no nondegenerate infinitely divisible component, hence no normal, Poisson, gamma, stable or Linnik component, unconditionally. Under RH components correspond to splittings of the zeros.

## From the literature

- Decomposition theorems (Cramer, Raikov; Khinchin factorisation), Linnik's theorems on a Gaussian plus a Poisson law (1957) and on the Linnik class (1958, 1959), and the short proof of Linnik's 1960 conjecture (Vishnyakova, Ostrovskii and Ulanovskii 1991).
- The Marcinkiewicz, Goldberg and Ostrovskii and Kamynin and Ostrovskii theorems (Linnik and Ostrovskii 1972), and its stability form (Eremenko and Fryntov 2021).
- The Linnik laws (Linnik 1953), Mittag Leffler laws (Pillai 1990), generalised positive Linnik laws (Pakes), GGC and HCM densities (Jedidi and Simon 2013), and Bondesson's closure properties.
- The monotone ridge form of RH (Sondow and Dumitrescu 2010), de Bruijn's theorem, and the de Bruijn Newman constant (Rodgers and Tao 2020; Polymath 2019).
- The Steutel decomposition of the exponential law, Bochner's theorem, and Schoenberg's Polya frequency functions (1951).

## New results

<!-- results:begin -->
- [The Riemann xi function is an entire ridge function](../RESULTS.md#xi_is_entire_ridge_function) (Proposition 7.4, page 57; proved): The normalised xi function on the critical line is a ridge function, unconditionally, because the Polya kernel is positive. New in this book.
- [Gamma and exponential components of a generalised gamma convolution](../RESULTS.md#gamma_components_of_a_ggc) (Lemma 7.6, page 59; proved): A generalised gamma convolution with Thorin mass M has a gamma component of every shape below M, and an exponential component when the mass is one and the first moment is finite. New in this book.
- [Generalised gamma convolutions with large Thorin mass have indecomposable components](../RESULTS.md#ggc_outside_i0) (Theorem 7.7, page 60; proved): A generalised gamma convolution whose Thorin measure has mass above one, mass one with finite first moment, or an atom of mass at least one has an indecomposable component, so it lies outside the class of laws with no indecomposable components; this applies to the reciprocal law of the Riemann xi function under RH. New in this book.
- [Reduction of the I0 question for GGC to gamma laws](../RESULTS.md#reduction_to_gamma_laws) (Corollary 7.8, page 60; proved): Whether every nondegenerate generalised gamma convolution lies outside the class I0 reduces to a threshold for gamma laws, which is at most one. New in this book.
- [Components of the Polya law as splittings of the zeros](../RESULTS.md#polya_law_components_as_zero_splittings) (Proposition 7.11, page 63; conditional on the Riemann hypothesis): Under the Riemann hypothesis the components of the Polya law are, up to translation, the products over a subset of the zeros for which both the subset and its complement give positive definite products. New in this book.
- [Components of the Polya law have entire characteristic functions of order at most one](../RESULTS.md#polya_components_entire_order_one) (Lemma 7.12, page 64; proved): Every component of the Polya law, whose characteristic function is the normalised xi function, has an entire characteristic function of order at most one, unconditionally. New in this book.
- [The Polya law has no infinitely divisible component](../RESULTS.md#polya_law_no_infinitely_divisible_component) (Theorem 7.13, page 65; proved): The Polya law has no nondegenerate infinitely divisible component, so no normal, Poisson, gamma, stable or Linnik component, with no assumption on the zeros of zeta. New in this book.
- [Exact criterion for adding one zero to a Polya type product](../RESULTS.md#adding_one_zero_criterion) (Theorem 7.14, page 66; proved): Multiplying an admissible product over a set of zero ordinates by one more factor keeps it a characteristic function exactly when the new ordinate is large enough, in terms of the second derivative of the density. New in this book.
<!-- results:end -->

## Key terms

decomposition of probability laws, arithmetic of probability laws, components of a law, convolution, indecomposable laws, class I0, Linnik class, Khinchin factorisation, entire characteristic function, ridge function, order and type, Hadamard factorisation, Marcinkiewicz theorem, Goldberg Ostrovskii theorem, Kamynin Ostrovskii theorem, Linnik law, Mittag Leffler law, Pakes law, GGC, Thorin measure
