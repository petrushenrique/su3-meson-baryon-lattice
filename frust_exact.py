"""Exact check (integer ranks, sympy/flint) of the largest eigenvalues of Wbar=(W1+W2+W3)/3 quoted in Sec. 4.2:
11/3 in the N_f=2 I=1/2 channel and in the N_f=3 singlet, 13/3 in the octet. Multiplicity = nullity of
[3*Wbar - 3q ; 2N*C2 - 2N*c] in the (unnormalized) integer basis of exact.py."""
import os; os.environ['SYMPY_GROUND_TYPES']='flint'
from fractions import Fraction
from exact import run, rank
for Nf,checks in ((2,[(Fraction(3,4),'I=1/2',11)]),(3,[(0,'1',11),(3,'8',13)])):
    W,C,G,D=run(Nf)
    S=[[W[0][i][j]+W[1][i][j]+W[2][i][j] for j in range(D)] for i in range(D)]
    sub=lambda A,lam: [[A[i][j]-(lam if i==j else 0) for j in range(D)] for i in range(D)]
    for c,name,q3 in checks:
        Cc=sub(C,int(2*Nf*c))
        for t in (q3,q3+1):
            print(f'N_f={Nf} {name}: multiplicity of Wbar eigenvalue {t}/3 =',D-rank(sub(S,t)+Cc),flush=True)
