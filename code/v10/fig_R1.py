"""Figure for Chapter 3: sqrt(y) R_1(y) for d = 9239, Q = 1, from ../data/R1_data.npz (made by prime_sum_R1.py)."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.size':10})
z=np.load('../data/R1_data.npz'); y=z['y']; r=np.sqrt(y)*z['R1']
fig,ax=plt.subplots(figsize=(4.6,2.8))
ax.semilogx(y,r,color='black',lw=0.6)
ax.axhline(0,color='gray',lw=0.6)
ax.set_xlabel('y'); ax.set_ylabel(r'$\sqrt{y}\,R_1(y)$'); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig('../fig_R1.pdf')
print('range',r.min(),r.max())
