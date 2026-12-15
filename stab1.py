"""Stage 1 stability tests, exact SU(3), even parity, ladder kernel.
 - critical scale of exchange alone (contact fixed), of contact alone (exchange fixed), of whole kernel
 - self-consistent Omega: lambda such that H(Omega=3-lambda) has eigenvalue lambda
"""
import sys
import numpy as np
from bs import count_bound
from run3c import sectors
names={0:'1',3:'8',6:'10',6.0:'10'}
def crit(f,lo=0.3,hi=5.0):
    if f(hi)==0: return None
    for _ in range(30):
        m=(lo+hi)/2; lo,hi=(lo,m) if f(m)>0 else (m,hi)
    return hi
r,secs=sectors(3)
for c,t,B in secs:
    Wv=[B.T@w@B for w in r['W']]; Gv=B.T@r['Gram']@B
    ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    if max(np.linalg.eigvalsh(w).max() for w in Wv)<2: continue
    cnt=lambda sx,sc,b=0.0: count_bound([sc*(3+2*b)/4*Q]+[sx*w/3 for w in Wv],b)
    sx=crit(lambda s: cnt(s,1.0)); sc=crit(lambda s: cnt(1.0,s),0.0,50); sall=crit(lambda s: cnt(s,s))
    # self-consistent: largest b with count(b)>0 using Omega(b)  (count_bound already uses z=-2b and Omega(b))
    lo,hi=0.0,0.5
    if cnt(1,1)>0:
        while cnt(1,1,hi)>0: hi*=2
        for _ in range(30):
            m=(lo+hi)/2; lo,hi=(m,hi) if cnt(1,1,m)>0 else (lo,m)
        lam_sc=-2*lo
        # threshold-Omega version: Omega fixed at 3/4, energy z=-2b
        f=lambda b: count_bound([0.75*Q]+[w/3 for w in Wv],b)
        lo2,hi2=0.0,0.5
        for _ in range(30):
            m=(lo2+hi2)/2; lo2,hi2=(m,hi2) if f(m)>0 else (lo2,m)
        lam_thr=-2*lo2
    else: lam_sc=lam_thr=None
    print(f'C2={c:.3f} n={B.shape[1]}: scale(all)={sall}, scale(exchange only)={sx}, scale(contact only)={sc}, lambda_selfconsistent={lam_sc}, lambda_OmegaAtThreshold={lam_thr}',flush=True)
