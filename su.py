import numpy as np, itertools, sys
from collections import Counter
from scipy import integrate, special

def gens(Nf):
    if Nf==2:
        return np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])/2
    l=np.zeros((8,3,3),complex)
    l[0][0,1]=l[0][1,0]=1; l[1][0,1]=-1j;l[1][1,0]=1j; l[2][0,0]=1;l[2][1,1]=-1
    l[3][0,2]=l[3][2,0]=1; l[4][0,2]=-1j;l[4][2,0]=1j; l[5][1,2]=l[5][2,1]=1
    l[6][1,2]=-1j;l[6][2,1]=1j; l[7]=np.diag([1,1,-2])/np.sqrt(3)
    return l/2

def setup(Nf):
    d=2*Nf; idx=lambda s,f: s*Nf+f
    trip=list(itertools.combinations_with_replacement(range(d),3))
    nT=len(trip)
    S=np.zeros((d,d,d,nT))
    for k,t in enumerate(trip):
        ps=set(itertools.permutations(t))
        for p in ps: S[p+(k,)]=1/np.sqrt(len(ps))
    # swap sum on (m0, slots): operator on d x nT
    Id=np.eye(d)
    # 4-index tensor op: P01+P02+P03 acting on (m0,t1,t2,t3)
    def sym_op(Op2):  # Op2: d^2 x d^2 acting on (x, slot) -> sum over 3 slots, restricted
        O=Op2.reshape(d,d,d,d)  # O[x',y',x,y]
        # state amplitude A[x,t1,t2,t3] = delta(x,m) S[t1,t2,t3,k]
        A=np.einsum('xm,abck->xabcmk',Id,S).reshape(d,d,d,d,d*nT)
        R=(np.einsum('XYxy,xybck->XYbck',O,A)
           +np.einsum('XYxy,xaybk->XaYbk',O,A)
           +np.einsum('XYxy,xabyk->XabYk',O,A))
        B=np.einsum('xm,abck->xabcmk',Id,S).reshape(d,d,d,d,d*nT)
        return np.einsum('xabcM,xabcN->MN',B,R)
    swap=np.zeros((d,d,d,d))
    for x in range(d):
        for y in range(d): swap[y,x,x,y]=1
    SW=sym_op(swap.reshape(d*d,d*d))
    AN=[]
    for j in range(3):
        v=np.zeros((d,d))
        for f in range(Nf):
            pairs={0:[(0,1,1),(1,0,1)],1:[(0,1,1),(1,0,-1)],2:[(0,0,1),(1,1,-1)]}[j]
            for u,s,sg in pairs: v[idx(u,f),idx(s,f)]=sg
        AN.append(sym_op(np.outer(v.ravel(),v.ravel())))
    # physical basis ordering (m0, m1, T): SW acts on (m0,T), AN on (m1,T)
    D=d*d*nT
    def lift_m0(O):  # O on (m0,T)
        O4=O.reshape(d,nT,d,nT)
        return np.einsum('aAbB,cd->acAbdB',O4,np.eye(d)).reshape(D,D)
    def lift_m1(O):
        O4=O.reshape(d,nT,d,nT)
        return np.einsum('cAdB,ab->acAbdB',O4,np.eye(d)).reshape(D,D)
    SWf=lift_m0(SW)
    W=[ -SWf + lift_m1(A) for A in AN]
    # flavor generators on physical basis
    G=gens(Nf); Ts=[]
    S2=S.reshape(d**3,nT)
    for t in G:
        tb=np.kron(np.eye(2),t); tp=np.kron(np.eye(2),-t.T); I=np.eye(d)
        T3=np.kron(np.kron(tb,I),I)+np.kron(np.kron(I,tb),I)+np.kron(np.kron(I,I),tb)
        Tsl=S2.T@T3@S2
        T=np.kron(np.kron(tb,I),np.eye(nT))+np.kron(np.kron(I,tp),np.eye(nT))+np.kron(np.kron(I,I),Tsl)
        Ts.append(T)
    # Gram at coincident site (Fock)
    nl=3*d  # lower modes (color a, m)
    mode=lambda a,m: a*d+m
    eps={p:np.linalg.det(np.eye(3)[list(p)]) for p in itertools.permutations(range(3))}
    vecs={}
    rows=[]
    keyidx={}
    data=[]
    for m0 in range(d):
      for m1 in range(d):
        for k,t in enumerate(trip):
          amp={}
          ps=set(itertools.permutations(t)); nrm=1/np.sqrt(len(ps))
          for a in range(3):   # meson color
            for p in itertools.permutations(range(3)):
              for tt in ps:
                ops=[mode(a,m0)]+[mode(p[i],tt[i]) for i in range(3)]
                if len(set(ops))<4: continue
                # sort with sign
                perm=np.argsort(ops); sgn=np.linalg.det(np.eye(4)[perm])
                key=(tuple(sorted(ops)), a*d+m1)
                amp[key]=amp.get(key,0)+eps[p]*sgn*nrm
          data.append(amp)
    keys=sorted(set(k for a in data for k in a))
    ki={k:i for i,k in enumerate(keys)}
    Vm=np.zeros((len(keys),D))
    for c,a in enumerate(data):
        for k,v in a.items(): Vm[ki[k],c]=v
    Gram=Vm.T@Vm
    return dict(SW=SWf,W=W,T=Ts,Gram=Gram,D=D,d=d,nT=nT)
