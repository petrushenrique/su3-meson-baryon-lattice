"""Lowest BS eigenvalue lambda vs annihilation strength g: W_j = -SW + g*A^(j) (A^(j)=W_j+SW), contact term unchanged.
Channels: N_f=2 I=1/2, 3/2; N_f=3 singlet, octet, decuplet. Output: gscan.txt (g, lambda per channel) and g_c."""
import numpy as np, json
from run3c import sectors, binding
from bs import count_bound
res={}
for Nf,want in ((2,{0.75:'Nf2 I=1/2',3.75:'Nf2 I=3/2'}),(3,{0.0:'1',3.0:'8',6.0:'10'})):
    r,secs=sectors(Nf)
    for c,t,B in secs:
        name=want.get(round(c,6))
        if name is None: continue
        if Nf==3 and c==6.0 and t!=1.5: continue   # 10 (T3=3/2 slice); 10bar has no annihilation
        SW=B.T@r['SW']@B; Wv=[B.T@w@B for w in r['W']]; AN=[w+SW for w in Wv]
        Gv=B.T@r['Gram']@B; ge,gu=np.linalg.eigh(Gv); keep=ge>1e-6*ge.max(); Q=gu[:,keep]@gu[:,keep].T
        Wg=lambda g: [-SW+g*a for a in AN]
        f=lambda g: count_bound([0.75*Q]+[w/3 for w in Wg(g)])
        lo,hi=0.0,3.0
        for _ in range(40):
            m=(lo+hi)/2; lo,hi=(lo,m) if f(m)>0 else (m,hi)
        gs=list(np.round(np.arange(0.5,1.51,0.025),4))
        lam=[binding(Wg(g),Q) for g in gs]
        res[name]=dict(gc=hi,g=gs,lam=lam); print(name,'g_c',round(hi,4),'lam(1)',lam[gs.index(1.0)],flush=True)
json.dump(res,open('gscan.json','w'))
