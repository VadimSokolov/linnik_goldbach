# Chapter 11. Heath Brown's Method for Linnik's Constant

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 11. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

How small can Linnik's exponent be, the exponent l in the bound p(q, a) at most q to the l for the least prime in a reduced residue class modulo q? This chapter describes the framework of Heath Brown (1992), built on Linnik's three principles: a zero free region with at most one exceptional real zero, a log free zero density estimate, and the Deuring and Heilbronn repulsion of zeros by an exceptional zero. It follows the records from Linnik 1944 through Pan, Wang, Heath Brown with 5.5 and Xylouris with 5, records the 2026 preprints of Zhao and Naslund (exponent 3.99, unrefereed) and one claiming a zero free half plane, and reads the three principles in Thorin coordinates. Its own deduction is a proposition: a fixed zero free half plane for all Dirichlet L functions together with the 2025 zero density estimate of Chen, Gupta and Li gives an exponent at most 7/3 plus epsilon. Computation then gives P(q), the maximum of p(q, a) over classes, for every q at most 6000. The data fit Heath Brown's conjectured scale phi(q) log squared q, and the GRH scale is far from sharp. A coupon collector model predicts a Gumbel limit that the data contradict, while a sieved Cramer model refined by Granville reproduces them.

## From the literature

- Linnik's theorem (Linnik 1944), Pan's exponent 10000 (1957), Wang's exponent 8 (1991), Heath Brown's 5.5 (1992), Xylouris's 5.18 and 5 (2011).
- Huxley's zero density estimate (1975) and Pintz's density theorems (2019).
- The GRH bound (phi(q) log q) squared (Lamzouri, Li and Soundararajan 2015) and the bound under GRH and a pair correlation hypothesis (Kandhil, Languasco and Moree, 2026 preprint).
- The zero density estimate of Chen, Gupta and Li (2025 preprint), the exponent 3.99 (Naslund 2026 preprint, unrefereed), exponent 5 and an exceptional set bound (Zhao 2026 preprint), and a zero free half plane (OpenAI 2026 preprint, unrefereed).
- Heath Brown's conjecture phi(q) log squared q, the Cramer model refined by Granville (1995).

## New results

<!-- results:begin -->
- [Linnik's exponent at most 7/3 under a zero free half plane and the Chen, Gupta and Li density estimate](../RESULTS.md#linnik_exponent_seven_thirds_half_plane) (Proposition 11.2, page 128; conditional on a zero free half plane Re s > theta, for a fixed theta < 1, for all Dirichlet L functions; the zero density estimate of Theorem 1.2 of the 2025 preprint of Chen, Gupta and Li (not yet refereed), N(\sigma,T,q)\le C_\varepsilon(qT)^{\varepsilon}\big(q^{7(1-\sigma)/3}T^{2(1-\sigma)}+(qT)^{30(1-\sigma)/13}\big) uniformly in q, T\ge2 and 1/2<\sigma<1): If some fixed zero free half plane holds for all Dirichlet L functions and the 2025 zero density estimate of Chen, Gupta and Li is true, then the least prime in a progression modulo q is at most q to the power 7/3 plus epsilon for large q. New in this book.
<!-- results:end -->

## Key terms

Linnik's constant, Linnik's exponent, least prime in an arithmetic progression, p(q, a), Heath Brown 1992, Xylouris, zero density estimate, log free zero density, Deuring Heilbronn phenomenon, exceptional zero, Siegel zero, zero free half plane, Chen Gupta Li, Naslund, Zhao, pair correlation hypothesis, P(q), Heath Brown conjecture, coupon collector, Gumbel distribution, Cramer model, Granville refinement
