import sys
import numpy as np
from run3c import sectors
from bs import count_bound
r,secs=sectors(3)
for c,t,B in secs:
    if c not in (0.0,3.0) and not (c==6.0 and t==1.5): continue
    SW=B.T@r['SW']@B; Wv=[B.T@w@B for w in r['W']]; AN=[w+SW for w in Wv]
    Gv=B.T@r['Gram']@B; ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
    lo,hi=0.5,1.0
    for _ in range(25):
        m=(lo+hi)/2
        if count_bound([0.75*Q]+[(-SW+m*a)/3 for a in AN])>0: hi=m
        else: lo=m
    print(c,t,'ann threshold scale',round(hi,3),'-> r=(ks/k)^2 needed ~',round(3*hi-2,2))
