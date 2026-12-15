import numpy as np, su
from run3c import sectors
orig=su.gens
su.gens=lambda Nf: np.zeros((0,1,1)) if Nf==1 else orig(Nf)
def info(W,B):
    Ws=[B.T@w@B for w in W]; n=Ws[0].shape[0]
    mx=max(np.linalg.eigvalsh(Ws[0]))
    Wb=sum(Ws)/3; eb=np.linalg.eigvalsh(Wb)
    e1,v1=np.linalg.eigh(Ws[0]); e2,v2=np.linalg.eigh(Ws[1])
    P1=v1[:,e1>mx-1e-6]; P2=v2[:,e2>mx-1e-6]
    ov=np.linalg.svd(P1.T@P2,compute_uv=False)
    comm=np.linalg.norm(Ws[0]@Ws[1]-Ws[1]@Ws[0])
    return n,round(mx,4),round(eb.max(),4),np.round(ov,4),round(comm,3)
for Nf in (1,2,3):
    if Nf==1:
        r=su.setup(1); print('Nf=1',info(r['W'],np.eye(r['W'][0].shape[0]))); continue
    r,out=sectors(Nf)
    for c,t,B in out:
        print('Nf',Nf,'C2',c,'T3',t,info(r['W'],B),flush=True)
