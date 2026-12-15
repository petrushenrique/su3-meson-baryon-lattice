"""N_f = 1 (3+1 dims, 4x4 Dirac): W_j spectra, Pauli null space, bound states and scale-to-bind.
Result (2026-12-15): W_j = 5(2),2(4),0(4),-3(6); null 10 of 16; no bound state; binding needs exchange x1.42.
Run: python3 nf1.py"""
import sys
import numpy as np, su
from bs import count_bound
orig=su.gens
su.gens=lambda Nf: np.zeros((0,1,1)) if Nf==1 else orig(Nf)
r=su.setup(1); W=r['W']; G=r['Gram']
for j,w in enumerate(W):
    u,c=np.unique(np.round(np.linalg.eigvalsh(w),6),return_counts=True); print('W',j+1,dict(zip(u,c)))
ge,gu=np.linalg.eigh(G); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
print('Pauli null',(~keep).sum(),'of',len(ge))
f=lambda s: count_bound([0.75*Q]+[s*w/3 for w in W],0.0)
print('bound states:',f(1.0))
lo,hi=1.0,20
for _ in range(30):
    m=(lo+hi)/2
    lo,hi=(lo,m) if f(m)>0 else (m,hi)
print('scale to bind',round(hi,3))
