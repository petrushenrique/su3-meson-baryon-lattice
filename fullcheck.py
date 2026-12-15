import sys
import numpy as np
from bs import greens, count_bound
from run3c import sectors
G00,G01,G11,G12=greens(0.0); G2=2*G11-G00
sites=[np.zeros(3)]+[s*np.eye(3)[j] for j in range(3) for s in (1,-1)]
def g(a,b):
    d=tuple(np.abs(a-b).astype(int)); d=tuple(sorted(d,reverse=True))
    return {(0,0,0):G00,(1,0,0):G01,(2,0,0):G2,(1,1,0):G12}[d]
Gs=np.array([[g(a,b) for b in sites] for a in sites])
r,secs=sectors(3)
for c,t,B in secs[:2]+secs[3:4]:
    Wv=[B.T@w@B for w in r['W']]; Gv=B.T@r['Gram']@B
    ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    n=len(Q); blocks=[0.75*Q]+[Wv[j]/6 for j in range(3) for s in (1,-1)]
    V=np.zeros((7*n,7*n))
    for i,b in enumerate(blocks): V[i*n:(i+1)*n,i*n:(i+1)*n]=b
    Gm=np.kron(Gs,np.eye(n))
    e,U=np.linalg.eigh(V); k=np.abs(e)>1e-9; Ur=U[:,k]; er=e[k]
    M=np.diag(1/er)-Ur.T@Gm@Ur
    full=int((np.linalg.eigvalsh(M)<-1e-10).sum()-(er<0).sum())
    even=count_bound([0.75*Q]+[w/3 for w in Wv])
    print(c,t,'full lattice',full,'even',even)
