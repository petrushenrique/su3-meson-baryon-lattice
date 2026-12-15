import sys
import numpy as np
from bs import greens
from run3c import sectors
G00,G01,G11,G12=greens(0.0)
Godd=G00-G11   # int sin^2 p1 / rho ; off-diagonal int sin p1 sin p2/rho = 0
print('G_odd(e_i,e_i)=',Godd,' critical uniform W (odd) =',3/Godd)
for Nf in (2,3):
    r,secs=sectors(Nf)
    for c,t,B in secs:
        Wv=[B.T@w@B for w in r['W']]
        # odd sector: no contact (f(0)=0), G diagonal in direction -> decoupled per j
        mx=max(np.linalg.eigvalsh(w).max() for w in Wv)
        print(f'Nf={Nf} C2={c} hwT3={t}: max W_j={mx:.3f} -> max BS eigenvalue {mx*Godd/3:.3f} (needs 1) -> odd bound states: {int(mx*Godd/3>1)}')
