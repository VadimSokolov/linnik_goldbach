Linnik Goldbach book: four chapters (v6, 8 December 2026: error check of Chapters 1 to 3, new Chapter 4)
Built 26 November 2026; Chapter 3 added and extended 29 November 2026 (v5: material from the RH chapters of 29 November)

Read first
  linnik_goldbach_chapters.pdf        overview and five chapters, 83 pages, 6 by 9 (Chapter 3 starts on page 26)

LaTeX
  linnik_goldbach_chapters.tex        wrapper, compiles both chapters (pdflatex, run twice)
  linnik_goldbach_update_chapter.tex  Chapter 1: The Linnik Goldbach Problem after 2026
  linnik_goldbach_progress_chapter.tex  Chapter 2: Progress on the Open Problems
  linnik_goldbach_grh_chapter.tex     Chapter 3: The Linnik Goldbach Problem after the Dirichlet GRH
  linnik_goldbach_twisted_chapter.tex Chapter 4: The Twisted Chebyshev Inequality and Linnik's Problems
  fig_c1_sigma.pdf, fig_frontier.pdf, fig_exponents.pdf   figures for Chapter 2

Code (Python 3; needs numpy, scipy, matplotlib, mpmath, sympy; run from inside code/)
  pressure.py               transfer operator in the Bessel basis, pressure, c1(sigma)    seconds
  checks.py                 quadrature check of the pressure                               one minute
  direction_check.py        the real direction is the cheapest                             15 seconds
  frontier.py               c1(sigma) table and largest C1 for each K; writes the csv      seconds
  dyadic_constants.py D out.csv   partial sums of the A(k) series up to modulus D          8 minutes for D = 100000
  r0_partial.py D           direct partial sums of R0                                      one minute for D = 10000000
  r0_by_order.py N          R0 grouped by order, exact rationals                           8 seconds for N = 140
  r0_split.py D             direct sum split at order 140, combined lower bound
  bernstein_test.py h n     forward difference test, upward exponent (40 digits)
  bernstein_test_minus.py h n -1   same for the downward exponent                          4 minutes for 0.5 24
  frontier_after_grh.py     Chapter 3 tables: criterion at sigma = 3/4, thresholds for K = 3 to 7, sigma needed for K = 5   seconds
  least_primes_data.py Q P   least primes in progressions (q <= Q), least nonresidues (p <= P), least primitive roots (p <= P/10)   40 seconds for 1500 1e8
  prime_sum_R1.py [Y]       R_1(y) for d = 9239 up to Y (default 1e8), writes data/R1_data.npz   11 seconds
  fig_R1.py                 figure fig_R1.pdf from that data
  figures.py                the three figures and two double precision confirmations

Data
  c1_sigma_frontier.csv     sigma, rate, c1, largest C1 for K = 5 to 8
  dyadic_constants_1e5.csv  partial sums of A(1) to A(6) and of R0
  r0_results.txt            the R0 computations quoted in Chapter 2
  least_prime_ap.csv        P(q) for q <= 1500 with ratios
  nonresidue_primroot_records.csv   record values of n_p and g(p)
  R1_data.npz               output of prime_sum_R1.py
  after_grh_results.txt     output of frontier_after_grh.py, quoted in Chapter 3

Status of the claims
  Proved in the text: Propositions on the Bessel matrix, the two sided and upward sided
  negative answers to Problem 5.
  Derived but with one step not justified: the series for A(k) (exchange of limit and sum).
  Numerical: everything else, including c1, the critical exponent 0.7996, the lower bound
  for R0, and the downward sided failure of the Bernstein property.
  To check by hand: the R0 enclosure in Platt and Trudgian (2015), which was read only
  through the Johnston and Trudgian paper.

Chapter 3
  Rests on the Alpoge and Claude theorem (GRH for Dirichlet L functions, Lean verified).
  Main consequence: K = 6 powers of 2 is unconditional (Johnston and Trudgian under GRH).
  To check by hand: that Pintz and Ruzsa Lemma 1 and the Hardy and Littlewood minor arc
  estimate use only the Dirichlet GRH (Problem 1 of Chapter 3).
  Chapter 3 also records the sharpest GRH constants (Carneiro et al.), the primitive root and Miller test
  consequences, the scope of the theorem (Dirichlet and abelian only), and the pair correlation results of
  Kandhil, Languasco and Moree, now conditional on pair correlation alone.
  The rule C1 about 4/theta in Section 3.4 is a heuristic, not a theorem.

Chapter 3, v5 additions (from the RH chapters of 29 November for Vadim)
  Section 3.4 Linnik's theorem inside the proof: Linnik type lemma (checked), scales, the Roth type limit.
  Section 3.2 now has the signed Landau lemma, the residue formula, the sharpness proposition and
  the d = 9239 data (c_1 and the range of sqrt(y) R_1(y) recomputed: -1.531 to 1.910 up to 1e8).
  Section 3.11 Thorin positivity after RH: the reciprocal Xi is GGC at every level in (1/2, 2]
  (rests on the cell check of the Nakamura chapter; rerun it), and a new Proposition 3.19:
  Thorin positivity of a real Dirichlet L function near the line implies L(1/2, chi) != 0 (Chowla).

v6, 8 December 2026
  Corrections
    Chapter 3, Section 3.11: the Dirichlet analogue of Thorin positivity is FALSE in general. It fails for
    chi_{-19}, chi_{-43}, chi_{-67}, chi_{-163} and for the Dedekind zeta functions of those fields
    (dirichlet_d2.py, dirichlet_thorin_check.py; outputs in data/). The earlier text left this open.
    Chapter 1: the Romanov figure is 0.12532 (Johnston and Trudgian), the modulus 2^24 - 1 is removed (not
    confirmed), Problem 4 constant explained; the 6.737 entry is reproduced as 6.738 with log P/log N = 2/5.
    Chapters 1 and 2 now carry a note that they predate the GRH proof; Chapter 3 states its status
    (formally verified, not refereed).
  New code
    depth_ladder.py            Chapter 4 ladder: theta and eta needed for K = 5 to 8
    inert_threshold.py         Chapter 4, Proposition 4.9
    dirichlet_d2.py            D''(0) from the primes (about 4 minutes)
    dirichlet_thorin_check.py  D(t) on a grid from Hurwitz zeta (about 10 minutes)
  To check by hand
    Chapter 4, Proposition 4.8 (iv): major arcs of Pintz and Ruzsa under a half plane (Problem 4.1).
    Everything quoted from the 8 December draft of the RH paper carries that draft's own status.

v7, 8 December 2026 (later)
  linnik_goldbach_overview.tex   new opening: what each chapter does, a table of main results with status,
                                 three things to check first, notation.
  Chapter 4: Table 4.3 (the forced prime at levels 1.5 to 4; level_threshold.py) and Proposition 4.10
  (the completed criterion also fails for the Dedekind zeta function in four cases and for the quotient
  in all ten). Problems 4.4 and 4.5 replaced by what remains.

v8, 8 December 2026 (later still)
  Chapter 4, new Section 4.6 "Which characters fail: the first gap and a census":
    Proposition 4.11 (limit criterion, proved): D(t)/c -> E(t) = sum [(t - gamma)^-2 - gamma^-2].
    Rule of thumb: positivity fails near the line when gamma_2 > 3 gamma_1; sorts all ten test characters.
    Census: D''(0) < 0 at level 2 for 139 of 611 odd and 46 of 607 even fundamental discriminants up to 2000.
  New code: low_zeros.py (about 3 minutes), gap_criterion.py, census_d2.py (17 seconds).
  New data: low_zeros.txt, census_d2.csv.

v9, 8 December 2026: Chapter 5, From Six Powers towards Goldbach: a Non Concentration Conjecture
  linnik_goldbach_nc_chapter.tex. Not a proof of Goldbach and not an unconditional improvement.
  Theorem 5.2 (proved): the non concentration conjecture implies three powers of 2.
  Evidence: nonconcentration.py n (N = 2^n; 22 s for n = 22, needs about 5 GB for n = 23);
  outputs in data/nonconcentration_20.txt, _22.txt, _23.txt.
  Proposition 5.3: every even n >= 4 is two primes plus at most log2(123 log^2 n) powers of 2.

v10, 8 December 2026: work on the open problems of Chapter 5
  Theorem 5.3 (proved): if the fourth moment of S on the minor arcs (the mean square error in binary
  Goldbach) is N^(2 + theta), then K = 5 for theta < 0.442, K = 4 for theta < 0.300, K = 3 for theta < 0.083.
  Computation extended to N = 2^26 (nonconcentration_big.py n [base] [Pexp]; 2^26 needs about 5 GB):
  concentration ratios 0.94 to 1.20, weighted ratios within 1 percent of independence,
  fourth moment exponent 2.319 falling to 2.288; powers of 3 tested at N = 2^24.
  Data: nc_big_*.txt.
  Second pass, same day: Remark 5.4 (the hypothesis of Theorem 5.3 would beat the square root barrier
  for the Goldbach exceptional set, unknown even under GRH); Section 5.5 and Proposition 5.5: the method
  uses the primes only through psi_2(N; h) at shifts h that are differences of sums of powers of 2;
  prime_pairs_dyadic.py tests the Hardy and Littlewood pair formula on those shifts (data prime_pairs_*.txt).
  Third pass: Proposition 5.7 (C1 may be replaced by twice the average pair constant kappa_N over the
  shifts 2^nu - 2^mu; K = 2 needs kappa < 1.43; computed 0.9998 at N = 2^26; kappa_dyadic.py, data/kappa_dyadic.txt).
  Checked on the web: Goldston's log^3 refinement is the only improvement of the GRH exceptional set bound;
  Johnston and Trudgian cite Pintz Ruzsa Lemma 1 (major arcs) and Hardy Littlewood Lemma 9 (minor arcs) under GRH.
