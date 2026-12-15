# Check that the temporal-distance-one kernel T = -3(a00 - a01) (thesis Eq. D.5, IJMPA 2011 p. 90)
# acts on (meson lower index) x Sym^3(baryon) as a multiple of D^(0)(0) = 1 - (1/3) sum_i P_0i,
# i.e. zero on the totally symmetric [4] and constant on [3,1], for any composite-index range n = 2 N_f.
import itertools, numpy as np, sympy as sp
def perm3(M): return sum(M[0][p[0]]*M[1][p[1]]*M[2][p[2]] for p in itertools.permutations(range(3)))
def d(a,b): return [[int(a[i]==b[j]) for j in range(3)] for i in range(3)]
for n in (2,4,6):
    trip=list(itertools.product(range(n),repeat=3))
    # orthonormal basis of Sym^3 inside (C^n)^{x3}
    reps=sorted({tuple(sorted(t)) for t in trip})
    def symvec(r):
        v=np.zeros(n**3)
        for p in set(itertools.permutations(r)): v[np.ravel_multi_index(p,(n,)*3)]=1
        return v/np.linalg.norm(v)
    S=np.array([symvec(r) for r in reps]).T          # n^3 x dimSym
    a00=np.zeros((n*n**3,)*2); a01=np.zeros_like(a00)
    idx=lambda m,b: m*n**3+np.ravel_multi_index(b,(n,)*3)
    for m in range(n):
      for b in trip:
        for mp in range(n):
          for bp in trip:
            if m==mp: a00[idx(m,b),idx(mp,bp)]=6*perm3(d(b,bp))
            a01[idx(m,b),idx(mp,bp)]=sum(perm3(d(b,(mp,g2,g3)))*perm3(d(bp,(m,g2,g3))) for g2 in range(n) for g3 in range(n))
    E=np.kron(np.eye(n),S)
    T=E.T@(-3*(a00-a01))@E
    # D0(0) = 1 - (1/3) sum_i P_0i on n x Sym3
    P=np.zeros((n*n**3,)*2)
    for m in range(n):
      for b in trip:
        for i in range(3):
          b2=list(b); m2=b2[i]; b2[i]=m
          P[idx(m2,tuple(b2)),idx(m,b)]+=1
    D=E.T@(np.eye(n*n**3)-P/3)@E
    ev=np.round(np.linalg.eigvalsh(T),8); evD=np.round(np.linalg.eigvalsh(D),8)
    c=sorted(set(ev)); cD=sorted(set(evD))
    ratio=[np.trace(T@D)/np.trace(D@D)]   # least-squares factor T ~ ratio*D (eigenvalues of T and D sort in opposite order)
    print(f"n={n}: eig T {[(x,list(ev).count(x)) for x in c]}  eig D0(0) {[(x,list(evD).count(x)) for x in cD]}  T/D0 {ratio}  T proportional: {np.allclose(T, ratio[0]*D)}")

# Direct check T = C: C from thesis Eq. (II.1.3.12) / IJMPA Eq. (21) evaluated by Wick:
# C = -18 delta_mm' perm(d_bb') + 6 sum_i delta_{m, b'_i} perm(d_b (b' with b'_i -> m'))
print("--- T = C, entrywise ---")
for n in (2,4,6):
    trip=list(itertools.product(range(n),repeat=3)); ok=True
    for m in range(n):
      for b in trip:
        for mp in range(n):
          for bp in trip:
            Tv=-3*((6*perm3(d(b,bp)) if m==mp else 0) - sum(perm3(d(b,(mp,g2,g3)))*perm3(d(bp,(m,g2,g3))) for g2 in range(n) for g3 in range(n)))
            Cv=-18*(m==mp)*perm3(d(b,bp))
            for i in range(3):
                if m==bp[i]:
                    bb=list(bp); bb[i]=mp; Cv+=6*perm3(d(b,tuple(bb)))
            if Tv!=Cv: ok=False
    print(f"n={n}: T == C entrywise: {ok}")
