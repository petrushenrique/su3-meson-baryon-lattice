# Exact (integer/rational) re-verification with sympy DomainMatrix (flint backend)
import os; os.environ['SYMPY_GROUND_TYPES']='flint'
import itertools, sys
from fractions import Fraction
from sympy.polys.matrices import DomainMatrix
from sympy import ZZ, QQ
def run(Nf):
    d=2*Nf; fl=lambda m: m%Nf; sp=lambda m: m//Nf   # index m = s*Nf+f
    trip=list(itertools.combinations_with_replacement(range(d),3))
    basis=[(a,b,t) for a in range(d) for b in range(d) for t in trip]; bi={k:i for i,k in enumerate(basis)}
    D=len(basis)
    vj={0:{(0,1):1,(1,0):1},1:{(0,1):1,(1,0):-1},2:{(0,0):1,(1,1):-1}}  # (u,s) spin pairs
    def apply(state, j):
        """W_j on unnormalized basis state -> dict over basis with integer coeffs (read at sorted reps)"""
        a,b,t=state; out={}
        for perm in set(itertools.permutations(t)):
            for i in range(3):
                # swap (repulsive, minus sign): meson psibar a <-> slot i
                p=list(perm); a2=p[i]; p[i]=a
                key=(a2,b,tuple(p)); out[key]=out.get(key,0)-1
                # annihilation: (meson psi b, slot i) projected on v_j flavor singlet pair
                x=perm[i]
                if fl(b)==fl(x) and (sp(b),sp(x)) in vj[j]:
                    c=vj[j][(sp(b),sp(x))]
                    for (u2,s2),c2 in vj[j].items():
                        for f2 in range(Nf):
                            p=list(perm); p[i]=s2*Nf+f2
                            key=(a,u2*Nf+f2,tuple(p)); out[key]=out.get(key,0)+c*c2
        res={}
        for (a2,b2,p),v in out.items():
            if tuple(sorted(p))==tuple(p) and v!=0: res[bi[(a2,b2,tuple(p))]]=v
        return res
    def casimir6(state):
        """6*C2 (flavor) using gl(N) generators; rational -> scaled to integers by 2*Nf"""
        a,b,t=state; out={}
        # operators E_ij on each constituent: quark (psibar idx a and slots): f_j->f_i ; antiquark psi b: -E_ji
        def terms():
            for perm in set(itertools.permutations(t)):
                yield perm
        acc={}
        for perm in set(itertools.permutations(t)):
            cons=[a]+list(perm)+[b]; sign=[1,1,1,1,-1]
            # sum_ij E_ij E_ji over total generator: sum_{p,q constituents} E_ij^(p) E_ji^(q)
            for i_ in range(Nf):
              for j_ in range(Nf):
                # apply E_ji (total) then E_ij (total)
                st1={}
                for q in range(5):
                    c=cons[q]; f=fl(c)
                    if q<4:   # quark: E_ji |f>= delta(f,i_)|j_>
                        if f==i_: n=list(cons); n[q]=sp(c)*Nf+j_; st1[tuple(n)]=st1.get(tuple(n),0)+1
                    else:     # antiquark generator -E^T: E_ji -> -|i><j|  acting: delta(f,j_)|i_> with minus
                        if f==j_: n=list(cons); n[q]=sp(c)*Nf+i_; st1[tuple(n)]=st1.get(tuple(n),0)-1
                for s1,v1 in st1.items():
                    for q in range(5):
                        c=s1[q]; f=fl(c)
                        if q<4:
                            if f==j_: n=list(s1); n[q]=sp(c)*Nf+i_; acc[tuple(n)]=acc.get(tuple(n),0)+Nf*v1
                        else:
                            if f==i_: n=list(s1); n[q]=sp(c)*Nf+j_; acc[tuple(n)]=acc.get(tuple(n),0)-Nf*v1
            # -(1/N)(sum E_ii)^2 : total number operator (quarks - antiquarks) = 4-1 = 3 -> -9/N, times N: -9
            acc[tuple(cons)]=acc.get(tuple(cons),0)-9
        res={}
        for n,v in acc.items():
            a2,p,b2=n[0],n[1:4],n[4]
            if tuple(sorted(p))==tuple(p) and v!=0: res[bi[(a2,b2,tuple(p))]]=v
        return res   # = 2N * C2
    def mat(f):
        rows=[[0]*D for _ in range(D)]
        for k,s in enumerate(basis):
            for l,v in f(s).items(): rows[l][k]=v
        return rows
    W=[mat(lambda s,j=j: apply(s,j)) for j in range(3)]
    C=mat(casimir6)
    # Gram (Fock) exact
    from collections import defaultdict
    def fock(s):
        a,b,t=s; amp=defaultdict(int)
        def sgnsort(ops):
            ops=list(ops); sg=1
            for i in range(len(ops)):
                for j in range(len(ops)-1-i):
                    if ops[j]>ops[j+1]: ops[j],ops[j+1]=ops[j+1],ops[j]; sg=-sg
            return sg,tuple(ops)
        for col in range(3):
            for p in itertools.permutations(range(3)):
                e,_=sgnsort(p)
                for tt in set(itertools.permutations(t)):
                    ops=[col*d+a]+[p[i]*d+tt[i] for i in range(3)]
                    if len(set(ops))<4: continue
                    sg,key=sgnsort(ops); amp[(key,col*d+b)]+=e*sg
        return {k:v for k,v in amp.items() if v}
    F=[fock(s) for s in basis]
    G=[[sum(v*F[l].get(k,0) for k,v in F[kk].items()) for l in range(D)] for kk in range(D)]
    return W,C,G,D
def rank(rows): return DomainMatrix(rows,(len(rows),len(rows[0])),ZZ).rank()
if __name__=='__main__':
    Nf=int(sys.argv[1]); W,C,G,D=run(Nf)
    import numpy as np
    sub=lambda A,lam: [[A[i][j]-(lam if i==j else 0) for j in range(D)] for i in range(D)]
    print('dim',D, 'W1 sym? (in unnormalized basis need not be)')
    cas={2:[(Fraction(3,4),'I=1/2'),(Fraction(15,4),'I=3/2'),(Fraction(35,4),'I=5/2')],
         3:[(0,'1'),(3,'8'),(6,'10+10bar'),(8,'27'),(12,'35')]}[Nf]
    lams=[9,7,6,4,1,0,-3]
    for c,name in cas:
        Cc=sub(C,int(2*Nf*c))
        tot=D-rank(Cc); line={}
        for lam in lams:
            n=D-rank(sub(W[0],lam)+Cc)
            if n: line[lam]=n
        gn=D-rank(G+Cc)
        print(f'{name}: dim={tot}  W1 eigen(mult)={line} sum={sum(line.values())}  Pauli-null={gn}',flush=True)
    # direction check: W2,W3 same spectrum on full space
    for j in (1,2):
        print('W%d'%(j+1),{lam:D-rank(sub(W[j],lam)) for lam in lams})
