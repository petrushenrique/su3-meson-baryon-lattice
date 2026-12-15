import numpy as np, su
from run3c import sectors
from bs import count_bound
orig=su.gens
su.gens=lambda Nf: np.zeros((0,1,1)) if Nf==1 else orig(Nf)
def sc(Ws,uniform=False):
    n=Ws[0].shape[0]; Z=np.zeros((n,n))
    if uniform: Ws=[Ws[0]]*3
    f=lambda s: count_bound([Z]+[s*w/3 for w in Ws],0.0)
    lo,hi=0.0,1.0
    while f(hi)==0: hi*=2
    for _ in range(40):
        m=(lo+hi)/2; lo,hi=(lo,m) if f(m)>0 else (m,hi)
    return hi
def run(name,W,B):
    Ws=[B.T@w@B for w in W]
    mx=max(np.linalg.eigvalsh(Ws[0])); mb=max(np.linalg.eigvalsh(sum(Ws)/3))
    if mx<1.5: print(name,'no annihilation'); return
    s=sc(Ws); su_=sc(Ws,True)
    print(name,'mu_max',round(mx,4),'Wbar_max',round(mb,4),'s_c',round(s,4),'mu_eff',round(5.8096/s,4),'s_c(unfrustrated)',round(su_,4),'->',round(5.8096/su_,4),flush=True)
r=su.setup(1); run('Nf1',r['W'],np.eye(16))
for Nf in (2,3):
    r,out=sectors(Nf)
    for c,t,B in out: run(f'Nf{Nf} C2={c} T3={t}',r['W'],B)
