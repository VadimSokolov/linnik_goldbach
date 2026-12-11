# pressure.py: provenance and the row lambda = 0.95

The committed `pressure_results.txt`, `pressure_targets.txt` and `pressure_E.npy` come from Hopper array job 3884448 (2026-11-24): task 0 ran `pressure.py table` (2 h 44 min) and tasks 1 to 4 ran `pressure.py target 1/2`, `7/12`, `3/5` and `109/154` (about 2 h each), with the root finder's tolerance at 1e-9.

A local rerun on 2026-11-23 printed E(0.95) = 1.035677 at phi = 0.094 instead of 0.873932 at phi = 0: the quasi Newton search stopped early where the maximiser is large. `rate()` now polishes each BFGS result with Nelder-Mead. Hopper job 3875684 (the table and the first two targets with tolerance 1e-7, stopped by its time limit) and job 3884448 both give E(0.95) = 0.873932 at phi = 0, and the whole table agrees with the earlier committed one to 2e-13.

With the tolerance 1e-7 the root for E = 1/2 came out as 0.71634356 (job 3875684) or 0.71634354 (job 3875614, before the polish); with 1e-9 it is 0.7163435445, so the book prints 0.71634354. The published constants 0.7163436 and 0.7894009 of Pintz and Ruzsa are the computed 0.71634354 and 0.78940084 rounded up in the seventh decimal place.
