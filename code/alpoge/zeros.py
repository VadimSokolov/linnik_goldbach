"""Compute the first N zeta ordinates with mpmath and save them."""
import sys, time
import numpy as np
import mpmath as mp

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
mp.mp.dps = 20
t0 = time.time()
g = np.array([float(mp.zetazero(k).imag) for k in range(1, N + 1)])
np.save("gammas.npy", g)
print(f"{N} zeros in {time.time()-t0:.1f}s, last = {g[-1]:.4f}")
