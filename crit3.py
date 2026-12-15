import sys
from broken3 import *
secs=[(1,0.5,'N'),(1,1.5,'Delta'),(0,0,'Lambda'),(0,1,'Sigma'),(-1,0.5,'Xi'),(-2,0,'Omega'),(2,0,'Theta+')]
print('levels at r=1 (all channels):',{n:analyse(1.0,0.1,y,I)[0] for y,I,n in secs},flush=True)
print('decoupled at r=1 (lowest-n_s channels only, exact SU(3) weights):',{n:analyse(1.0,0.1,y,I,decoupled=True)[0] for y,I,n in secs},flush=True)
for kappa in (0.1,0.2,0.3):
    res={}
    for y,I,name in secs[:-1]:
        lo,hi=0.0,12.0   # search in t=-ln r
        f=lambda t: analyse(np.exp(-t),kappa,y,I)[0]
        if f(1e-9)==0: res[name]=None; continue
        for _ in range(18):
            m=(lo+hi)/2 if hi<12 else (lo+hi)/2
            m=np.sqrt(max(lo,1e-12)*hi) if lo>0 else hi/50
            if f(m)>0: lo=m
            else: hi=m
            if hi/max(lo,1e-12)<1.05: break
        res[name]=(f'ln(k/ks)<{hi:.2e}', f'Delta_lambda<{2*hi/kappa**2:.3f}', f'1-ks/k<{1-np.exp(-hi):.1e}')
    print('kappa',kappa,res,flush=True)
