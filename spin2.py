import sys
import numpy as np, itertools
from collections import Counter
from scipy import integrate, special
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
If=np.eye(Nf); I=np.eye(d)
Sop=[]
for s in sig:
    sb=np.kron(-s.T/2,If); sp=np.kron(s/2,If)
    T3=np.kron(np.kron(sb,I),I)+np.kron(np.kron(I,sb),I)+np.kron(np.kron(I,I),sb)
    Tsl=S2.T@T3@S2
    Sop.append(np.kron(np.kron(sb,I),np.eye(nT))+np.kron(np.kron(I,sp),np.eye(nT))+np.kron(np.kron(I,I),Tsl))
Ssq=np.real(sum(x@x for x in Sop))
Wsum=sum(r['W'])
print('check [S,W1+W2+W3]',max(np.abs(x@Wsum-Wsum@x).max() for x in Sop),' [S2,Gram]',np.abs(Ssq@r['Gram']-r['Gram']@Ssq).max(),flush=True)
print('check [S,W1] (should be nonzero)',max(np.abs(x@r['W'][0]-r['W'][0]@x).max() for x in Sop))

def gfun(x):
    I0=lambda t: special.ive(0,t); I1=lambda t: special.ive(1,t); I2=lambda t: special.ive(2,t)
    q=lambda g: integrate.quad(g,0,np.inf,limit=500,epsabs=1e-13)[0]
    e=lambda t,k: t**k*np.exp(-(x-3)*t)
    out=[]
    for k in (0,1):   # k=1 gives int .../rho^2
        out.append(np.array([q(lambda t:e(t,k)*I0(t)**3), q(lambda t:e(t,k)*I1(t)*I0(t)**2),
                             q(lambda t:e(t,k)*(I0(t)+I2(t))/2*I0(t)**2), q(lambda t:e(t,k)*I1(t)**2*I0(t))]))
    return out
def gmat(v):
    G00,G01,G11,G12=v
    return np.array([[G00,G01,G01,G01],[G01,G11,G12,G12],[G01,G12,G11,G12],[G01,G12,G12,G11]])
def Mmat(B,lam):
    b=-lam/2; x=3+2*b
    Wv=[B.T@w@B for w in r['W']]; Gv=B.T@r['Gram']@B
    ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    n=B.shape[1]; Om=(3+2*b)/4
    V=np.zeros((4*n,4*n)); blocks=[Om*Q]+[w/3 for w in Wv]
    for i,bl in enumerate(blocks): V[i*n:(i+1)*n,i*n:(i+1)*n]=bl
    g0,g1=gfun(x)
    return V,np.kron(gmat(g0),np.eye(n)),np.kron(gmat(g1),np.eye(n))
def nbound(B,lam):
    V,G,_=Mmat(B,lam)
    e,U=np.linalg.eigh(V); k=np.abs(e)>1e-9; Ur=U[:,k]; er=e[k]
    return int((np.linalg.eigvalsh(np.diag(1/er)-Ur.T@G@Ur)<-1e-10).sum()-(er<0).sum())
names={(0.0,0.0):'singlet',(3.0,0.5):'octet',(6.0,1.5):'decuplet'}
Sval={0.75:'1/2',3.75:'3/2',8.75:'5/2'}
for c,t,B in secs:
    key=(round(c,3),round(t,3))
    if key not in names: continue
    n=B.shape[1]
    # find levels: N(lam) = number of levels below lam (lam<0)
    grid=-np.logspace(-6,-0.5,60)[::-1]   # from -0.316 to -1e-6
    tot=nbound(B,-1e-9)
    levels=[]; prev=0; lo=-1.0
    cnt=[nbound(B,l) for l in grid]
    # bracket jumps
    edges=[]; last=nbound(B,-1.0)
    pts=[-1.0]+list(grid)+[-1e-9]; vals=[last]+cnt+[tot]
    for i in range(len(pts)-1):
        if vals[i+1]>vals[i]:
            a,bb=pts[i],pts[i+1]
            for _ in range(40):
                m=(a+bb)/2
                if nbound(B,m)>vals[i]: bb=m
                else: a=m
            levels.append((a,vals[i+1]-vals[i]))
    print(f'== {names[key]} (hw slice dim {n}), {tot} bound levels incl. degeneracy',flush=True)
    for lam,deg in levels:
        lam_e=lam+1e-12
        V,G,G2=Mmat(B,lam)
        # null space of (1 - G V) at lam: solve via M on range of V
        e,U=np.linalg.eigh(V); k=np.abs(e)>1e-9; Ur=U[:,k]; er=e[k]
        M=np.diag(1/er)-Ur.T@G@Ur; me,mv=np.linalg.eigh(M)
        idx=np.argsort(np.abs(me))[:deg]
        # source rho = V f on sites = Ur @ (eigvec) ; wavefunction psi = G0 rho ; norm uses G2 = int ../rho^2
        P={}
        for sv,lab in Sval.items():
            Ps=np.zeros((n,n))
            Bs=B.T@Ssq@B; se,su=np.linalg.eigh(Bs); sel=su[:,np.abs(se-sv)<1e-6]; Ps=sel@sel.T
            P[lab]=np.kron(np.eye(4),Ps)
        w={lab:0.0 for lab in P}; norm=0
        for i in idx:
            rho=Ur@mv[:,i]
            norm+=rho@G2@rho
            for lab in P: w[lab]+=rho@(G2@P[lab]+P[lab]@G2)/2@rho
        w={lab:round(v/norm,3) for lab,v in w.items()}
        sv=np.array([[1,0,0,0],[0,1,1,1]],float); sv[1]/=np.sqrt(3)
        Ps_orb=np.kron(sv.T@sv,np.eye(n))
        sw=0
        for i in idx:
            rho=Ur@mv[:,i]; sw+=rho@(G2@Ps_orb+Ps_orb@G2)/2@rho
        w['s-wave']=round(sw/norm,3)
        print(f'  lambda={lam:.5f} (eps={-lam/2:.5f} kappa^2)  degeneracy={deg}  spin content {w}',flush=True)
