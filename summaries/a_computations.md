# Appendix A. Computations

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), appendix A. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This appendix documents the computational side of the book: which Python scripts in the code folder regenerate each table, figure and numerical constant, which chapter each serves, and how long each runs. The scripts use numpy, scipy, mpmath and matplotlib together with a file of the first 1500 zeta ordinates. They compute the Riemann xi function and zeta zeros at high precision, sieve the von Mangoldt function to 5 times 10^7, compute the weighted Goldbach count psi_2(n) and its diagonal variance by fast Fourier transform, compare the averaged Goldbach count with Fujii's formula, tabulate Chen representations, Waring and Schnirelmann density bounds, Romanoff type sums over orders of 2, Linnik density computations with zeros of zeta and of L functions, Polya admissibility tests for Thorin measures, and Goldbach over F_2[t] and F_q[t]. It also lists the second order term scripts for the endpoint correction and the zero zero term. The windowed Thorin figures of the chapters on the announced proof of GRH come from code accompanying the companion volume Computing the Riemann Hypothesis, not from this folder. The appendix proves nothing. Its role is reproducibility of the computed statements in the main text.

## From the literature

- Fujii's formula for the averaged Goldbach count (Fujii 1991).
- The Hardy and Littlewood circle method conjecture for Goldbach representation counts.
- Chen's theorem (Chen 1973) and Romanoff's theorem on integers of the form p + 2^k.
- Schnirelmann's density method.
- Verification of binary Goldbach to 4 times 10^18 (Oliveira e Silva, Herzog and Pardi 2014).

## New results

<!-- results:begin -->
No new results of this appendix are catalogued.
<!-- results:end -->

## Key terms

reproducibility, Python code, numpy, scipy, mpmath, fast Fourier transform, sieve of the von Mangoldt function, Goldbach comet, Goldbach representation count, Fujii formula, Chen representations, Romanoff constant, Schnirelmann density, zeta zeros, Thorin measure computation, function field Goldbach, running times
