# Chapter 10. Number Fields and Families of $L$ Functions

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 10. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter moves the Thorin programme from the Riemann zeta function to Dedekind zeta functions of number fields and to Dirichlet L functions. For a number field F the completed Dedekind function xi_F is even about the central point, and its shifted reciprocal Phi_F is studied as a Laplace transform. The generalised Riemann hypothesis (GRH) for zeta_F is shown to be equivalent to Phi_F being a generalised gamma convolution (GGC) whose Thorin measure lives on [1, infinity), at base point 3/2, with a second equivalence at base point 1/2 adding nonvanishing at the central point. Zero free half planes become parabolas, a Landau type criterion shows that a one sided Chebyshev bound for prime ideals excludes zeros, and a Siegel zero appears as a Thorin atom just below 1. The chapter then computes, for the 661 primitive characters of conductor at most 60, the Thorin atoms of 26292 zeros up to height 30, checks the counts against the Riemann and von Mangoldt formula, and finds no Siegel atom on the grid. It computes the pair correlation and nearest neighbour spacing of the first 1500 zeta zeros and of these zeros, which agree with Montgomery's function and the GUE Wigner surmise, and finds that pair correlation does not enter the variance of the normalised Goldbach error at the widths tested. It proves equivalences and does not prove GRH.

## From the literature

- The Hadamard factorisation, the Kronecker and Weber theorem, the factorisation of cyclotomic Dedekind zeta functions into Dirichlet L functions, Landau's theorem, the prime ideal theorem, and Thorin and Bondesson theory (Thorin 1977, Bondesson 1992).
- The Riemann and von Mangoldt zero counting formula, the Deuring and Heilbronn phenomenon, and Linnik's density theorem for zeros of Dirichlet L functions.
- Montgomery's pair correlation conjecture (1973), the Katz and Sarnak random matrix model (1999), Goldston and Montgomery (1987), and the corrections of Bogomolny and Keating (1996).

## New results

<!-- results:begin -->
- [GRH for Dedekind zeta functions as the generalised gamma convolution property at base point 3/2](../RESULTS.md#thorin_base_point_three_halves) (Theorem 10.2, page 111; proved): For a number field, the shifted reciprocal of the completed Dedekind function is a generalised gamma convolution exactly when all nontrivial zeros lie on the critical line or the real axis, and then the Thorin measure counts the zeros. New in this book.
- [GRH for a number field equals a Thorin measure supported on [1, infinity)](../RESULTS.md#grh_in_thorin_coordinates) (Theorem 10.3, page 111; proved): The Riemann hypothesis for a Dedekind zeta function is equivalent to its shifted reciprocal being a generalised gamma convolution whose Thorin measure lives on the half line from 1. New in this book.
- [RH with nonvanishing at the centre as the GGC property at base point 1/2](../RESULTS.md#thorin_base_point_one_half) (Theorem 10.4, page 111; proved): Three equivalent forms of the Riemann hypothesis for a Dedekind zeta function together with nonvanishing at the central point, one of them the generalised gamma convolution property of the unshifted reciprocal. New in this book.
- [Zero free half plane as a parabola for the Dedekind reciprocal](../RESULTS.md#zero_free_half_plane_parabola) (Lemma 10.6, page 111; proved): A zero free half plane to the right of a vertical line is the same as analyticity and nonvanishing of the shifted reciprocal to the right of an explicit parabola. New in this book.
- [Levy decomposition of the completed Dedekind function with a signed measure](../RESULTS.md#levy_decomposition_dedekind_signed) (Proposition 10.7, page 112; proved): The logarithm of the completed Dedekind zeta function has a Levy type integral representation whose measure has positive gamma and prime parts and a negative polynomial part. New in this book.
- [A Landau type criterion for Dedekind zeta functions (after Landau)](../RESULTS.md#landau_type_criterion_dedekind) (Proposition 10.9, page 113; proved): A one sided lower bound for the Chebyshev function of a number field excludes all zeros of its Dedekind zeta function to the right of a given abscissa. New in this book.
- [GRH for Dirichlet L functions equals the Thorin property of cyclotomic Dedekind functions](../RESULTS.md#grh_iff_thorin_property_cyclotomic) (Theorem 10.11, page 113; proved): The generalised Riemann hypothesis for all Dirichlet L functions is equivalent to the Thorin property of the reciprocals of the completed Dedekind functions of all cyclotomic fields. New in this book.
<!-- results:end -->

## Key terms

number field, Dedekind zeta function, completed zeta function, generalised Riemann hypothesis, GRH, generalised gamma convolution, Thorin measure, Thorin atoms, zero free half plane, Landau theorem, Siegel zero, cyclotomic field, Dirichlet L function, Levy decomposition, Dirichlet character, primitive character, lowest zero, L(1, chi), pair correlation, Montgomery conjecture, GUE, Wigner surmise, spacing distribution, Katz Sarnak, Bogomolny Keating, Goldbach error variance
