"""Broken SU(3)_f: kappa_s = r*kappa (Sec. 4 of the paper). Units: lambda (H eigenvalue), eps = |lambda| kappa^2/2.
Kernel (leading order):
 - every hop of flavor f carries kappa_f: W entries x w(f1) w(f2) (swap: the two psibar flavors; annihilation: in- and out-pair flavors)
 - meson kinetic term ~ kappa_f1 kappa_f2 -> H0 scaled by w(f1)w(f2) per channel; baryon O(kappa^3) terms neglected (as in the two-flavor paper, IJMPA 26 (2011) 71)
 - meson O(kappa^2) self-energy -(3/2) kappa_f1 kappa_f2
 - thresholds: Delta_c = (2/kappa^2) n_s(c) ln(1/r) + 3(1 - w1 w2), shifted so that the sector minimum is 0
 - contact term derived from App. C of the two-flavor paper with kappa_f on the five temporal bonds:
   (Q/4)[(2/kappa^2)(1 - e^{-dM_mu}) + 3 w_ref e^{-dM_mu}] per flavor multiset mu (reduces to (3/4)Q at r = 1)
"""
import sys
import numpy as np, itertools
from functools import lru_cache
from su import setup, gens
from scipy import integrate, special

@lru_cache(maxsize=None)
def gfun(x):
    I0=lambda t: special.ive(0,t); I1=lambda t: special.ive(1,t); I2=lambda t: special.ive(2,t)
    q=lambda g: integrate.quad(g,0,np.inf,limit=500,epsabs=1e-12)[0]
    e=lambda t: np.exp(-(x-3)*t)
    return np.array([[q(lambda t:e(t)*I0(t)**3), q(lambda t:e(t)*I1(t)*I0(t)**2)],
                     [q(lambda t:e(t)*(I0(t)+I2(t))/2*I0(t)**2), q(lambda t:e(t)*I1(t)**2*I0(t))]])

Nf=3; d=6; NS=3
base=setup(3)
trip=list(itertools.combinations_with_replacement(range(d),3)); nT=len(trip)
fl=lambda m: m%Nf
S=np.zeros((d,d,d,nT))
for k,t in enumerate(trip):
    ps=set(itertools.permutations(t))
    for p in ps: S[p+(k,)]=1/np.sqrt(len(ps))
Id=np.eye(d)
def sym_op(Op2):
    O=Op2.reshape(d,d,d,d)
    A=np.einsum('xm,abck->xabcmk',Id,S).reshape(d,d,d,d,d*nT)
    R=(np.einsum('XYxy,xybck->XYbck',O,A)+np.einsum('XYxy,xaybk->XaYbk',O,A)+np.einsum('XYxy,xabyk->XabYk',O,A))
    return np.einsum('xabcM,xabcN->MN',A,R)
D=d*d*nT
def lift_m0(O): return np.einsum('aAbB,cd->acAbdB',O.reshape(d,nT,d,nT),np.eye(d)).reshape(D,D)
def lift_m1(O): return np.einsum('cAdB,ab->acAbdB',O.reshape(d,nT,d,nT),np.eye(d)).reshape(D,D)
# per-basis-state flavor counts
labels=[(a,b,t) for a in range(d) for b in range(d) for t in trip]
ns=np.array([(fl(a)==2)+(fl(b)==2)+sum(fl(x)==2 for x in t) for a,b,t in labels])
mes_s=np.array([(fl(a)==2, fl(b)==2) for a,b,t in labels])
T=base['T']; Y=np.real(T[7])*2/np.sqrt(3); T3=np.real(T[2])
Ci=np.real(T[0]@T[0]+T[1]@T[1]+T[2]@T[2]); Ep=np.real(T[0]+1j*T[1])
Gram=base['Gram']

def Wbroken(r):
    w=np.array([1.,1.,r])
    wd=np.array([w[fl(m)] for m in range(d)])
    sw=np.zeros((d,d,d,d))
    for x in range(d):
        for y in range(d): sw[y,x,x,y]=wd[x]*wd[y]
    SW=lift_m0(sym_op(sw.reshape(d*d,d*d)))
    out=[]
    for j in range(3):
        v=np.zeros((d,d))
        pairs={0:[(0,1,1),(1,0,1)],1:[(0,1,1),(1,0,-1)],2:[(0,0,1),(1,1,-1)]}[j]
        for f in range(Nf):
            for u,s,sg in pairs: v[u*Nf+f,s*Nf+f]=sg*w[f]
        out.append(-SW+lift_m1(sym_op(np.outer(v.ravel(),v.ravel()))))
    return out

def analyse(r,kappa,y,I,decoupled=False,Wb=None,verbose=False):
    Wb=Wb if Wb is not None else Wbroken(r)
    delta=-np.log(r) if r<1 else 0.0
    w1=np.where(mes_s[:,0],r,1.0); w2=np.where(mes_s[:,1],r,1.0)
    kin=w1*w2
    Dl=(2/kappa**2)*ns*delta+3*(1-w1*w2)
    # sector: diagonal ops Y,T3 commute; choose states with Y=y, T3=I, and Ci=I(I+1)
    sel=np.where((np.abs(np.diag(Y)-y)<1e-9)&(np.abs(np.diag(T3)-I)<1e-9))[0]
    Csub=Ci[np.ix_(sel,sel)]
    # diagonalize Ci + tiny*(Dl+kin) jointly within sel (all commute & diagonal ones are diagonal)
    key=np.round(Dl[sel],9)*1000+np.round(kin[sel],9)+1e6*ns[sel]
    B=[]
    for kv in sorted(set(key)):
        idx=sel[key==kv]
        ce,cv=np.linalg.eigh(Ci[np.ix_(idx,idx)])
        V=np.zeros((D,int((np.abs(ce-I*(I+1))<1e-8).sum())))
        V[idx,:]=cv[:,np.abs(ce-I*(I+1))<1e-8]
        if V.shape[1]: B.append((V,Dl[idx[0]],kin[idx[0]],ns[idx[0]]))
    Dmin=min(b[1] for b in B)
    if decoupled:
        nmin=min(b[3] for b in B if abs(b[1]-Dmin)<1e-9)
        B=[b for b in B if b[3]==nmin]
        Dmin=min(b[1] for b in B)
    Vb=np.hstack([b[0] for b in B]); dch=np.concatenate([[b[1]-Dmin]*b[0].shape[1] for b in B])
    kch=np.concatenate([[b[2]]*b[0].shape[1] for b in B])
    n=Vb.shape[1]
    Wv=[Vb.T@x@Vb for x in Wb]
    Gv=Vb.T@Gram@Vb; ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    # derived (App. C with kappa_f on the 5 temporal bonds): contact = (1-G^-1) (2/k^2)(1-exp(-[M_mu-M_ref]^(0) - (3/2) k^2 w_ref))
    nsch=np.concatenate([[b[3]]*b[0].shape[1] for b in B])
    iref=int(np.argmin(dch)); nref=nsch[iref]; wref=kch[iref]
    dM=(nsch-nref)*delta
    # leading order in kappa^2 with the log splitting dM kept exact (reduces to the paper's 3/4 at r=1)
    om=(1/4)*((2/kappa**2)*(1-np.exp(-dM))+3*wref*np.exp(-dM))
    Om=np.diag(om)
    V0=Q@Om@Q
    return count(V0,[x/3 for x in Wv],kch,dch), n

def count(V0,Vj,kch,dch,z=0.0):
    n=len(kch)
    blocks=[V0]+Vj
    Vfull=np.zeros((4*n,4*n))
    for i,Bk in enumerate(blocks): Vfull[i*n:(i+1)*n,i*n:(i+1)*n]=Bk
    # channel Green functions on sites 0,e1,e2,e3
    Gm=np.zeros((4*n,4*n))
    for a in range(n):
        x=3+(dch[a]-z)/kch[a]
        g=gfun(round(x,12))
        G00,G01,G11,G12=g[0,0],g[0,1],g[1,0],g[1,1]
        gs=np.array([[G00,G01,G01,G01],[G01,G11,G12,G12],[G01,G12,G11,G12],[G01,G12,G12,G11]])/kch[a]
        for i in range(4):
            for k in range(4): Gm[i*n+a,k*n+a]=gs[i,k]
    e,U=np.linalg.eigh(Vfull); keep=np.abs(e)>1e-9
    Ur=U[:,keep]; er=e[keep]
    M=np.diag(1/er)-Ur.T@Gm@Ur
    return int((np.linalg.eigvalsh(M)<-1e-10).sum()-(er<0).sum())
