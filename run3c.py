import sys
import numpy as np, pickle
from bs import count_bound
from su import setup
def sectors(Nf):
    r=setup(Nf); T=r['T']; W=r['W']
    C=np.real(sum(t@t for t in T)); ce,cv=np.linalg.eigh(C)
    T3=np.real(T[2]); out=[]
    Ep=np.real(T[0]+1j*T[1]); ups=[Ep]
    if Nf==3: ups+= [np.real(T[3]+1j*T[4]), np.real(T[5]+1j*T[6])]
    for c in sorted(set(np.round(ce,6))):
        V=cv[:,np.abs(ce-c)<1e-6]
        A=np.vstack([u@V for u in ups]); u_,s,vh=np.linalg.svd(A)
        Hw=V@vh[np.sum(s>1e-8):].T
        te,tv=np.linalg.eigh(Hw.T@T3@Hw)
        for tval in sorted(set(np.round(te,6))):
            B=Hw@tv[:,np.abs(te-tval)<1e-6]
            out.append((c,tval,B))
    return r,out
def binding(Wv,Q,ann_scale=1.0,Wsw=None):
    # deepest bound state: largest b with count>0
    f=lambda b: count_bound([(3+2*b)/4*Q]+[w/3 for w in Wv],b)
    if f(0)==0: return 0.0
    lo,hi=0,0.5
    while f(hi)>0: hi*=2
    for _ in range(25):
        m=(lo+hi)/2
        if f(m)>0: lo=m
        else: hi=m
    return -2*lo  # lambda
if __name__=="__main__":
  for Nf in (2,3):
      r,secs=sectors(Nf)
      W=r['W']
      for c,t,B in secs:
          Wv=[B.T@w@B for w in W]; Gv=B.T@r['Gram']@B
          ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
          avg=np.linalg.eigvalsh(sum(Wv)/3).max()
          lam=binding(Wv,Q)
          nb=count_bound([0.75*Q]+[w/3 for w in Wv])
          print(f"Nf={Nf} C2={c} hwT3={t} copies={B.shape[1]} maxW={np.linalg.eigvalsh(Wv[0]).max():.2f} max(avgW)={avg:.2f} Pauli-null={int((~keep).sum())} bound_levels={nb} lambda_deepest={lam:.4g}",flush=True)
