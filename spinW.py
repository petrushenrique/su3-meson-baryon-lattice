"""Per channel and total spin S: largest eigenvalue of Wbar=(W1+W2+W3)/3 (commutes with S), of P_S W_1 P_S,
and of the swap and annihilation parts of Wbar, at the SU(3) point. Also dimension of each S block."""
import numpy as np, itertools
from run3c import sectors
Nf=3; d=6
r,secs=sectors(Nf)
trip=list(itertools.combinations_with_replacement(range(d),3)); nT=len(trip)
S3=np.zeros((d,d,d,nT))
for k,t in enumerate(trip):
    ps=set(itertools.permutations(t))
    for p in ps: S3[p+(k,)]=1/np.sqrt(len(ps))
S2=S3.reshape(d**3,nT)
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
If=np.eye(Nf); I=np.eye(d); Sop=[]
for s in sig:
    sb=np.kron(-s.T/2,If); sp=np.kron(s/2,If)
    T3=np.kron(np.kron(sb,I),I)+np.kron(np.kron(I,sb),I)+np.kron(np.kron(I,I),sb)
    Tsl=S2.T@T3@S2
    Sop.append(np.kron(np.kron(sb,I),np.eye(nT))+np.kron(np.kron(I,sp),np.eye(nT))+np.kron(np.kron(I,I),Tsl))
Ssq=np.real(sum(x@x for x in Sop))
SW=r['SW']
names={(0.0,0.0):'1',(3.0,0.5):'8',(6.0,1.5):'10'}
for c,t,B in secs:
    key=(round(c,3),round(t,3))
    if key not in names: continue
    Sb=B.T@Ssq@B; se,sv=np.linalg.eigh(Sb)
    Wv=[B.T@w@B for w in r['W']]; Wb=sum(Wv)/3; SWb=-(B.T@SW@B); Ab=Wb-SWb
    print('== channel',names[key],'dim',B.shape[1],flush=True)
    for s2 in sorted(set(np.round(se,4))):
        P=sv[:,np.abs(se-s2)<1e-4]; S=(-1+np.sqrt(1+4*s2))/2
        wb=np.linalg.eigvalsh(P.T@Wb@P); w1=np.linalg.eigvalsh(P.T@Wv[0]@P)
        e,v=np.linalg.eigh(P.T@Wb@P); x=P@v[:,-1]
        print(f'  S={S:.1f} dim={P.shape[1]} max Wbar={wb[-1]:.4f} max P W1 P={w1[-1]:.4f}  on top: swap={x@SWb@x:.3f} ann={x@Ab@x:.3f}',flush=True)
