import numpy as np, itertools
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
Z=np.zeros((2,2)); I2=np.eye(2)
def gammas(sg):
    return [np.block([[Z,sg*(-1j)*s[j]],[sg*1j*s[j],Z]]) for j in range(3)]
# known annihilation vectors (u in {0,1} -> upper 1,2 ; l in {0,1} -> lower 3,4)
known=[]
for pairs in [[(0,1,1),(1,0,1)],[(0,1,1),(1,0,-1)],[(0,0,1),(1,1,-1)]]:
    v=np.zeros((2,2));
    for u,l,sg in pairs: v[u,l]=sg
    known.append(v)
U=slice(0,2); L=slice(2,4)
blocks={'UL':lambda G:G[U,L],'LU':lambda G:G[L,U],'ULT':lambda G:G[U,L].T,'LUT':lambda G:G[L,U].T}
for sg in (1,-1):
    g=gammas(sg); Gp=[-np.eye(4)+x for x in g]; Gm=[-np.eye(4)-x for x in g]
    for bo,bi in itertools.product(blocks,blocks):
        cs=[]
        ok=True
        for j in range(3):
            o=blocks[bo](Gp[j]).ravel(); i_=blocks[bi](Gm[j]).ravel()
            A=np.outer(o,i_); K=np.outer(known[j].ravel(),known[j].ravel())
            c=A[np.abs(K)>0][0]/K[np.abs(K)>0][0]
            if not np.allclose(A,c*K): ok=False;break
            cs.append(c)
        if ok: print('sign',sg,'out',bo,'in',bi,'consts',np.round(cs,6))

print('--- bent paths')
def Gam(sg,d,sig): g=gammas(sg)[d]; return -np.eye(4)+sig*g
res={}
for sg in (1,-1):
  for bo,bi,c in [('UL','ULT',1),('UL','LUT',-1),('LU','ULT',-1),('LU','LUT',1),('ULT','UL',1),('ULT','LU',-1),('LUT','UL',-1),('LUT','LU',1)]:
    out=[]
    for (i,k) in [(0,1),(0,2),(1,2)]:
        for s2 in (1,-1):
            tot=0
            # route A: e_i then s2*e_k ; return: -s2 e_k then -e_i
            GA=Gam(sg,k,s2)@Gam(sg,i,1); GAr=Gam(sg,i,-1)@Gam(sg,k,-s2)
            GB=Gam(sg,i,1)@Gam(sg,k,s2); GBr=Gam(sg,k,-s2)@Gam(sg,i,-1)
            for G,Gr in [(GA,GAr),(GB,GBr)]:
                tot=tot+np.outer(blocks[bo](G).ravel(),blocks[bi](Gr).ravel())/c
            out.append(np.round(tot,9))
    res[(sg,bo,bi)]=out
keys=list(res)
ref=res[keys[0]]
for k in keys:
    same=all(np.allclose(a,b) for a,b in zip(res[k],ref))
    print(k,'same as first:',same, 'hermitian:',all(np.allclose(a,a.conj().T) for a in res[k]))
print(ref[0])
