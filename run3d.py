import sys
import numpy as np
from run3c import sectors, binding
from bs import count_bound
r,secs=sectors(3)
for c,t,B in secs:
    if c not in (0.0,3.0) and not (c==6.0 and t==1.5): continue
    SW=B.T@r['SW']@B; Wv=[B.T@w@B for w in r['W']]; AN=[w+SW for w in Wv]
    Gv=B.T@r['Gram']@B; ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    for s in (1.0, 2/3):
        Ws=[-SW+s*a for a in AN]
        print(f"C2={c} T3={t} ann x{s:.2f}: bound={count_bound([0.75*Q]+[w/3 for w in Ws])}  exch-only={count_bound([0*Q]+[w/3 for w in Ws])}",flush=True)
    print("  no contact:",count_bound([0*Q]+[w/3 for w in Wv]), " contact Q=1:",count_bound([0.75*np.eye(len(Q))]+[w/3 for w in Wv]))
