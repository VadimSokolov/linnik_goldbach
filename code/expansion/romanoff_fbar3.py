import json, time
from romanoff_fbar2 import build, fbar
t0=time.time(); es,a=build(10**6,80)
v,n=fbar(es,a,1e-12); print('1e6 1e-12 %.9f'%v,n,'%.0fs'%(time.time()-t0),flush=True)
json.dump({'1e6_1e-12':v},open('romanoff_fbar3.json','w'))
