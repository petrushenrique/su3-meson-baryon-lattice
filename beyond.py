"""Light SU(3) sector beyond the ladder (exact SU(3), even parity).
Stage 2: baryon O(k^3) recoil (kinetic weight 1+k/8) and mass (-(3/4)k^3) in the contact term;
         meson O(k^4) non-log mass c4*k^4 (unknown, scanned).
Stage 3: O(k^4) irreducible exchange through an EMPTY site: range 2 (2e_j) and diagonal (e_i +- e_k),
         for BOTH terms of W (quark interchange and qqbar annihilation).
Rule (validated: reproduces W_j exactly for straight range-1 paths, and the charm-sector 2(1+s.s) swap factor):
  for a path with forward-line Dirac matrix G (product of Gamma^{e} along the path) and return-line G',
  swap part        = - sum_i P_0i (G_LL x G'_LL)
  annihilation part=   sum_i |o><i|_{1i} (flavor singlet), o = G_UL, i = (G'_UL)^T   [(u,l) components]
  summed over the two routes of a diagonal step (mixed routes vanish by Z3); amplitude (k/2)^2 per extra hop pair.
"""
import sys
import numpy as np, itertools
from functools import lru_cache
from scipy import integrate, special
import su
from run3c import sectors
Nf=3; d=2*Nf
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
Z2=np.zeros((2,2))
gam=[np.block([[Z2,-1j*s[j]],[1j*s[j],Z2]]) for j in range(3)]
def Gam(j,sig): return -np.eye(4)+sig*gam[j]
# re-create su internals (sym_op, lifts) for N_f=3
trip=list(itertools.combinations_with_replacement(range(d),3)); nT=len(trip)
S=np.zeros((d,d,d,nT))
for k,t in enumerate(trip):
    ps=set(itertools.permutations(t))
    for p in ps: S[p+(k,)]=1/np.sqrt(len(ps))
Id=np.eye(d); D=d*d*nT
A0=np.einsum('xm,abck->xabcmk',Id,S).reshape(d,d,d,d,d*nT)
def sym_op(Op2):
    O=Op2.reshape(d,d,d,d)
    R=(np.einsum('XYxy,xybck->XYbck',O,A0)+np.einsum('XYxy,xaybk->XaYbk',O,A0)+np.einsum('XYxy,xabyk->XabYk',O,A0))
    return np.einsum('xabcM,xabcN->MN',A0,R)
def lift_m0(O): return np.einsum('aAbB,cd->acAbdB',O.reshape(d,nT,d,nT),np.eye(d)).reshape(D,D)
def lift_m1(O): return np.einsum('cAdB,ab->acAbdB',O.reshape(d,nT,d,nT),np.eye(d)).reshape(D,D)
SW=np.zeros((d,d,d,d))
for x in range(d):
    for y in range(d): SW[y,x,x,y]=1
SW=SW.reshape(d*d,d*d)
emb=lambda M2: np.kron(M2,np.eye(Nf))       # spin 2x2 -> spin x flavor
def path_op(G,Gr):
    LL=lambda M: M[2:,2:]; UL=lambda M: M[:2,2:]
    sw=-lift_m0(sym_op(np.kron(emb(LL(G)),emb(LL(Gr)))@SW))
    o=UL(G); i_=UL(Gr).T
    vo=np.zeros((d,d),complex); vi=np.zeros((d,d),complex)
    for f in range(Nf):
        for u in range(2):
            for l in range(2): vo[u*Nf+f,l*Nf+f]=o[u,l]; vi[u*Nf+f,l*Nf+f]=i_[u,l]
    an=lift_m1(sym_op(np.outer(vo.ravel(),vi.ravel())))
    return sw+an
r,secs=sectors(3)
# validation: straight range-1 reproduces W_j
for j in range(3):
    X=path_op(Gam(j,1),Gam(j,-1))
    assert np.allclose(X,r['W'][j]), 'range-1 mismatch'
print('validation: range-1 W_j reproduced exactly',flush=True)
E3=np.eye(3,dtype=int)
SITES=[E3[j] for j in range(3)]+[2*E3[j] for j in range(3)]+[E3[i]+sg*E3[k] for i,k in ((0,1),(0,2),(1,2)) for sg in (1,-1)]
def X_site(v):
    v=np.array(v); nz=[a for a in range(3) if v[a]!=0]
    if len(nz)==1:
        j=nz[0]; sg=int(np.sign(v[j]))
        if abs(v[j])==1: return path_op(Gam(j,sg),Gam(j,-sg))
        return path_op(Gam(j,sg)@Gam(j,sg),Gam(j,-sg)@Gam(j,-sg))
    i,k=nz; si,sk=int(np.sign(v[i])),int(np.sign(v[k]))
    XA=path_op(Gam(k,sk)@Gam(i,si),Gam(i,-si)@Gam(k,-sk))
    XB=path_op(Gam(i,si)@Gam(k,sk),Gam(k,-sk)@Gam(i,-si))
    return XA+XB
# parity check X(-s)=X(s) and hermiticity
for v in SITES:
    Xp=X_site(v); Xm=X_site(-np.array(v))
    assert np.allclose(Xp,Xm), ('parity',v); assert np.allclose(Xp,Xp.conj().T),('herm',v)
print('parity/hermiticity checks passed',flush=True)
Xs={tuple(v):X_site(v) for v in SITES}
@lru_cache(maxsize=None)
def Gn(n,x):
    I=[lambda t,k=k: special.ive(k,t) for k in range(6)]
    return integrate.quad(lambda t: np.exp(-(x-3)*t)*I[n[0]](t)*I[n[1]](t)*I[n[2]](t),0,np.inf,limit=500,epsabs=1e-13)[0]
def Gv(v,x): return Gn(tuple(sorted(abs(int(c)) for c in v)),round(x,12))
def count(V0,Vs,kin,z,sites):
    n=V0.shape[0]; ns=len(sites)+1; x=3-z/kin
    Vf=np.zeros((ns*n,ns*n),complex); Vf[:n,:n]=V0
    for a,Vb in enumerate(Vs): Vf[(a+1)*n:(a+2)*n,(a+1)*n:(a+2)*n]=Vb
    pts=[None]+sites; g=np.zeros((ns,ns))
    for a in range(ns):
        for b in range(ns):
            if a==0 and b==0: g[a,b]=Gv((0,0,0),x)
            elif a==0 or b==0: sv=pts[a] if b==0 else pts[b]; g[a,b]=np.sqrt(2)*Gv(sv,x)
            else: g[a,b]=Gv(pts[a]-pts[b],x)+Gv(pts[a]+pts[b],x)
    Gm=np.kron(g,np.eye(n))/kin
    e,U=np.linalg.eigh(Vf); keep=np.abs(e)>1e-11; Ur=U[:,keep]; er=e[keep]
    M=np.diag(1/er)-Ur.conj().T@Gm@Ur
    return int((np.linalg.eigvalsh(M)<-1e-10).sum()-(er<0).sum())
def build(B,Q,kappa,b3=False,k4=False,c4=0.0,scale=1.0):
    P=lambda X: B.T@X@B
    kin=1+(kappa/8 if b3 else 0)
    delta=1.5*kappa**2+(0.75*kappa**3 if b3 else 0)-c4*kappa**4
    om=0.75 if not (b3 or c4) else (1/(2*kappa**2))*(1-np.exp(-delta))
    V0=om*Q
    sites=SITES[:3] if not k4 else SITES
    f=(kappa/2)**2
    Vs=[]
    for v in sites:
        nrm=1.0 if np.abs(v).sum()==1 else f
        Vs.append(scale*nrm*P(Xs[tuple(v)])/6)
    return V0,Vs,kin,sites
def lam(B,Q,kappa,**kw):
    V0,Vs,kin,sites=build(B,Q,kappa,**kw)
    n0=count(V0,Vs,kin,0.0,sites)
    if n0==0: return 0,None
    lo,hi=-5.,0.
    for _ in range(30):
        m=(lo+hi)/2; lo,hi=(lo,m) if count(V0,Vs,kin,m,sites)>0 else (m,hi)
    return n0,round(hi,5)
def scale_crit(B,Q,kappa,**kw):
    f=lambda s: count(*build(B,Q,kappa,scale=s,**kw)[:3],0.0,build(B,Q,kappa,**kw)[3])
    lo,hi=0.3,3.0
    if f(hi)==0: return None
    for _ in range(25):
        m=(lo+hi)/2; lo,hi=(lo,m) if f(m)>0 else (m,hi)
    return round(hi,4)
names={0.0:'1',3.0:'8',6.0:'10 or 10bar (same Casimir; the unbound one is 10bar)'}
chans=[]
for c,t,B in secs:
    c=round(c,3)
    if c not in names: continue
    Gv_=B.T@r['Gram']@B; ge,gu=np.linalg.eigh(Gv_); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    chans.append((names[c],B,Q))
for name,B,Q in chans:
    print('channel',name,flush=True)
    print('  ladder (check):',lam(B,Q,0.1),'scale',scale_crit(B,Q,0.1),flush=True)
    for kappa in (0.1,0.2,0.3):
        out={}
        out['+k3']=lam(B,Q,kappa,b3=True)
        out['+k4 exch']=lam(B,Q,kappa,k4=True)
        out['full']=lam(B,Q,kappa,b3=True,k4=True)
        out['full c4=-3']=lam(B,Q,kappa,b3=True,k4=True,c4=-3)
        out['full c4=+3']=lam(B,Q,kappa,b3=True,k4=True,c4=3)
        out['scale full']=scale_crit(B,Q,kappa,b3=True,k4=True)
        print('  kappa',kappa,out,flush=True)
