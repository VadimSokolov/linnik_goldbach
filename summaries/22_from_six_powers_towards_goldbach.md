# Chapter 22. From Six Powers towards Goldbach: a Non Concentration Conjecture

<!-- cite:begin -->
From *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme* by Nicholas G. Polson and Vadim Sokolov (2026), chapter 22. Cite as Polson and Sokolov (2026), *Linnik and Goldbach: Zeros, Powers of Two and the Thorin Programme*, edition 1, https://doi.org/10.5281/zenodo.25070599. Book page: https://vsokolov.org/books/linnik_goldbach/. Source: https://github.com/VadimSokolov/linnik_goldbach.
<!-- cite:end -->

This chapter does not prove Goldbach's conjecture. It studies the step in the method of Pintz and Ruzsa for the Linnik Goldbach problem (every large even integer as the sum of two primes and K powers of 2) that separates the value K = 6 given by the criterion under GRH from K = 3. The loss comes from replacing the dyadic exponential sum by its largest value on the minor arcs. The chapter states a non concentration conjecture, the authors' own and open: the mean square of the prime exponential sum on the set where the dyadic sum is large is a power of N below the trivial size. If it holds, three powers of 2 follow with the sieve constants already known. The chapter tests the conjecture numerically up to N = 2^26, for powers of 2 and of 3, reduces it to a bound for the fourth moment of the prime sum on the minor arcs (the mean square error in the binary Goldbach problem), and writes the only arithmetic input as a prime pair count at dyadic shifts, where two powers would follow from an average constant below 1.43. It also records an explicit statement for every even integer, conditional on RH and a preprint.

## From the literature

- Linnik's approach to two primes and powers of 2 and the criterion of Pintz and Ruzsa (2003); Heath Brown and Puchta (2002).
- Lichtman's sieve constant 6.7814 (2023 preprint) and the Bombieri Vinogradov constant 8.
- Hardy and Littlewood (1923): the minor arc bound N^(3/4) under GRH and the prime pair conjecture.
- Johnston and Trudgian (2026 preprint, six powers under GRH) and Li and Liu (2026 preprint).
- A Goldbach number in every interval (x, x + 123 log^2 x] under RH (Chirre and Hagen, 2025 preprint).
- Parseval's identity and the parity barrier of sieve theory.

## New results

<!-- results:begin -->
- [Non concentration of the prime exponential sum on the large dyadic set](../RESULTS.md#non_concentration_conjecture) (Conjecture 22.1, page 307; open): The mean square of the prime exponential sum on the minor arc set where the dyadic sum is large is a power of N smaller than the trivial size; it would give three powers of 2 in the Linnik Goldbach problem. New in this book.
- [Non concentration implies three powers of 2 with known sieve constants](../RESULTS.md#non_concentration_gives_three_powers_of_two) (Theorem 22.2, page 308; conditional on the non concentration conjecture of the book (the integral of |S|^2 over the set F_c where the dyadic sum is large is at most N^(1 - kappa) for every fixed c); the dissection of Pintz and Ruzsa, whose major arcs of length sqrt(N) L^(-8) rest on the Dirichlet GRH): Granted the non concentration conjecture, the loss in the second moment of the Pintz and Ruzsa method disappears, and K = 3 powers of 2 follow with the sieve constants already known. New in this book.
- [A fourth moment bound for the prime sum on the minor arcs implies non concentration](../RESULTS.md#fourth_moment_implies_non_concentration) (Theorem 22.3, page 310; conditional on the bound I_4(N) << N^(e + epsilon) for the fourth moment of the prime exponential sum on the minor arcs, for some 2 <= e <= 5/2; the dissection of Pintz and Ruzsa, whose major arcs of length sqrt(N) L^(-8) rest on the Dirichlet GRH): A power saving in the mean square error of the Hardy and Littlewood formula for binary Goldbach gives non concentration and so five, four or three powers of 2 according to the exponent. New in this book.
- [Mean square of the prime sum weighted by dyadic sums as prime pair counts](../RESULTS.md#prime_pair_identity_on_dyadic_shifts) (Proposition 22.5, page 311; proved): The only arithmetic input of the second moment method is the prime pair count at shifts that are differences of sums of powers of 2. New in this book.
- [Two powers of 2 from an average constant for prime pairs at dyadic shifts](../RESULTS.md#two_powers_of_two_from_average_pair_constant) (Proposition 22.7, page 312; proved): Replacing the sieve constant by twice the limsup of the average pair count constant gives the number of powers of 2 in the Pintz and Ruzsa criterion, down to two powers if that limsup is below 1.43. New in this book.
- [Every even integer as two primes and at most log2(123 log^2 n) powers of 2](../RESULTS.md#every_even_two_primes_and_log_log_powers_of_two) (Proposition 22.8, page 315; conditional on the Riemann Hypothesis (supplied by the announced proof of GRH of Alpoge and Claude if it holds); the 2025 preprint of Chirre and Hagen (a Goldbach number in every interval (x, x + 123 log^2 x])): Granted RH and the Chirre and Hagen preprint on Goldbach numbers in short intervals, every even integer from 4 on is two primes plus at most about 2 log2 log n distinct powers of 2. New in this book.
<!-- results:end -->

## Key terms

non concentration, Linnik Goldbach problem, two primes and powers of 2, Pintz and Ruzsa criterion, minor arcs, dyadic exponential sum, prime exponential sum, circle method, second moment, fourth moment, mean square error in binary Goldbach, prime pair count, Hardy Littlewood prime pair conjecture, singular series, sieve constant, parity barrier, doubling map, Gibbs measure, powers of 3, numerical evidence
