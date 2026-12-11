import numpy as np, json
d = np.load('ternary_data.npz')
xs, Dn = d['xs'], d['Dn']
m = xs >= 1e4
u = np.log(xs[m]); y = Dn[m] - Dn[m].mean()
grid = np.linspace(u.min(), u.max(), 4096); yi = np.interp(grid, u, y)*np.hanning(4096)
fr = np.linspace(0.5, 40, 8000)
amp = np.abs(np.exp(-1j*np.outer(fr, grid)) @ yi)
pk = [float(fr[i]) for i in range(1, len(fr)-1) if amp[i] > amp[i-1] and amp[i] > amp[i+1] and amp[i] > 0.1*amp.max()]
print(pk)
np.savez('ternary_spec.npz', fr=fr, amp=amp)
r = json.load(open('ternary_results.json')); r['peaks'] = pk; json.dump(r, open('ternary_results.json', 'w'), indent=1)
