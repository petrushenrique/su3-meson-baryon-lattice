"""Exact check (integer ranks, sympy DomainMatrix/flint) of the decomposition of the exchange matrix W_1 = S + A,
S = -sum_i P_0i (quark interchange), A = sum_i A^(1)_{1i} (qqbar annihilation), for N_f = 1, 2, 3:
  (1) A has spectrum {0, 2N_f+2};  (2) S has spectrum {1, -3};
  (3) the eigenspace of W_1 for its largest eigenvalue 2N_f+3 coincides with {A = 2N_f+2} intersect {S = 1}.
Same unnormalized integer basis as exact.py (matrices similar to the symmetric ones). Usage: python3 annspec_exact.py 1 2 3"""
import os; os.environ['SYMPY_GROUND_TYPES']='flint'
import itertools, sys
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ
def rank(rows): return DomainMatrix(rows,(len(rows),len(rows[0])),ZZ).rank()
def build(Nf):
    d=2*Nf; fl=lambda m: m%Nf; sp=lambda m: m//Nf
    trip=list(itertools.combinations_with_replacement(range(d),3))
    basis=[(a,b,t) for a in range(d) for b in range(d) for t in trip]; bi={k:i for i,k in enumerate(basis)}
    D=len(basis); vj={(0,1):1,(1,0):1}   # direction j=1
    def apply(state, part):
        a,b,t=state; out={}
        for perm in set(itertools.permutations(t)):
            for i in range(3):
                if part=='S':
                    p=list(perm); a2=p[i]; p[i]=a
                    key=(a2,b,tuple(p)); out[key]=out.get(key,0)-1
                else:
                    x=perm[i]
                    if fl(b)==fl(x) and (sp(b),sp(x)) in vj:
                        c=vj[(sp(b),sp(x))]
                        for (u2,s2),c2 in vj.items():
                            for f2 in range(Nf):
                                p=list(perm); p[i]=s2*Nf+f2
                                key=(a,u2*Nf+f2,tuple(p)); out[key]=out.get(key,0)+c*c2
        res={}
        for (a2,b2,p),v in out.items():
            if tuple(sorted(p))==tuple(p) and v!=0: res[bi[(a2,b2,tuple(p))]]=v
        return res
    def mat(part):
        rows=[[0]*D for _ in range(D)]
        for k,s in enumerate(basis):
            for l,v in apply(s,part).items(): rows[l][k]=v
        return rows
    return mat('S'),mat('A'),D
sub=lambda M,l,D: [[M[i][j]-(l if i==j else 0) for j in range(D)] for i in range(D)]
for Nf in [int(x) for x in sys.argv[1:]]:
    S,A,D=build(Nf); W=[[S[i][j]+A[i][j] for j in range(D)] for i in range(D)]
    nA0=D-rank(A); nAt=D-rank(sub(A,2*Nf+2,D))
    nS1=D-rank(sub(S,1,D)); nS3=D-rank(sub(S,-3,D))
    nWt=D-rank(sub(W,2*Nf+3,D)); nboth=D-rank(sub(A,2*Nf+2,D)+sub(S,1,D))
    print(f'N_f={Nf} dim={D}: A: mult(0)={nA0} mult({2*Nf+2})={nAt} sum={nA0+nAt} | S: mult(1)={nS1} mult(-3)={nS3} sum={nS1+nS3} | '
          f'W: mult({2*Nf+3})={nWt}, dim(A={2*Nf+2} & S=1)={nboth}',flush=True)
