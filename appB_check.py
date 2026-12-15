import itertools, sympy as sp
# 1) permanent identity for composite-index triples, any range n
def perm3(M):
    return sum(M[0][p[0]]*M[1][p[1]]*M[2][p[2]] for p in itertools.permutations(range(3)))
for n in (2,3,4):
    ok=True
    for a in itertools.product(range(n),repeat=3):
        for b in itertools.product(range(n),repeat=3):
            lhs=sum(perm3([[int(a[i]==g[j]) for j in range(3)] for i in range(3)])*perm3([[int(b[i]==g[j]) for j in range(3)] for i in range(3)]) for g in itertools.product(range(n),repeat=3))
            if lhs!=6*perm3([[int(a[i]==b[j]) for j in range(3)] for i in range(3)]): ok=False
    print("perm identity n=%d:"%n, ok)
# 2) contact term: coincident + temporal, K = D0^-1 - D^-1
k,e,w,dM=sp.symbols('kappa epsilon w DeltaM',positive=True)
coinc = 1 - sp.Rational(3,4)                          # D0^-1 - D^-1 on Ran Q
temporal = -(sp.Rational(3,4)*sp.Rational(4,3)*sp.Rational(3,4)) + 1   # +D^-1 D5 D^-1 - D0^-1 D05 D0^-1, sign of -D^-1 expansion
print("coincident (units of Q):",coinc,"  temporal-distance-one (units of Q):",-temporal, "-> combined: Q/4 - Q/4 e^{...}")
full = sp.Rational(1,4)*(1-sp.exp(-dM)*sp.exp(-sp.Rational(3,2)*k**2*w-e))
b=(1-sp.exp(-e))/k**2
# r=1: dM=0,w=1
r1=sp.series(full.subs({dM:0,w:1}),k,0,4).removeO()
r1e=sp.series(r1,e,0,2).removeO()
target=sp.series(sp.series(k**2/4*(b+sp.Rational(3,2)),k,0,4).removeO(),e,0,2).removeO()
print("r=1, (Q/4)[1-e^{-3k^2/2-eps}] - (k^2/4)(b+3/2) to O(k^2 eps, eps^1):",sp.simplify(sp.expand(r1e-target)))
print("2011 printed form (Q/4)(b+3k^2/2) differs by:",sp.simplify(sp.expand(target-sp.series(sp.series((b+sp.Rational(3,2)*k**2)/4,k,0,4).removeO(),e,0,2).removeO())))
# V0 at threshold eps=0, rescaled by 2/k^2, first order in k^2 with dM exact
V=sp.expand(2/k**2*sp.Rational(1,4)*(1-sp.exp(-dM)*(1-sp.Rational(3,2)*k**2*w)))
V0=sp.Rational(1,4)*(2/k**2*(1-sp.exp(-dM))+3*w*sp.exp(-dM))
print("V0 formula check:",sp.simplify(V-V0), "  r=1 value:",V0.subs({dM:0,w:1}))
