# Provenance of windowed_results.json and the figures fig_growth.pdf and fig_recovery.pdf

`windowed_thorin.py` was run on the GMU Hopper cluster as job 3875684 (node hop059, 2026-11-23, Python 3.10 with numpy below 2.0, hence the `np.trapezoid` fallback at the top of the script). It wrote `windowed_results.json` here and the two figures, which are in `figures/`. Its results agree with the earlier run to the last floating-point digit (differences of order 1e-16). The last line of its output is `growth last: 1.6127005552688085 2.7527389819984016 limits 1.6666666666666665 2.8571428571428563`.
