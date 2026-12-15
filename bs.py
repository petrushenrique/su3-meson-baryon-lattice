import numpy as np
from scipy import integrate, special
def greens(b=0.0):
    x=3+2*b
    f=lambda t,g: np.exp(-(x-3)*t)*g(t)
    I0=lambda t: special.ive(0,t); I1=lambda t: special.ive(1,t); I2=lambda t: special.ive(2,t)
    q=lambda g: integrate.quad(g,0,np.inf,limit=500,epsabs=1e-12)[0]
    G00=q(lambda t: np.exp(-(x-3)*t)*I0(t)**3)
    G01=q(lambda t: np.exp(-(x-3)*t)*I1(t)*I0(t)**2)
    G11=q(lambda t: np.exp(-(x-3)*t)*(I0(t)+I2(t))/2*I0(t)**2)
    G12=q(lambda t: np.exp(-(x-3)*t)*I1(t)**2*I0(t))
    return G00,G01,G11,G12
def count_bound(blocks,b=0.0):
    """blocks: [V0,V1,V2,V3] potentials (H=H0-V) at sites 0,e1,e2,e3 in even sector.
    Returns # negative eigenvalues of H (energies below z=-2b)."""
    G00,G01,G11,G12=greens(b)
    g=np.array([[G00,G01,G01,G01],[G01,G11,G12,G12],[G01,G12,G11,G12],[G01,G12,G12,G11]])
    n=blocks[0].shape[0]
    V=np.zeros((4*n,4*n))
    for i,B in enumerate(blocks): V[i*n:(i+1)*n,i*n:(i+1)*n]=B
    Gm=np.kron(g,np.eye(n))
    e,U=np.linalg.eigh(V); keep=np.abs(e)>1e-9
    Ur=U[:,keep]; er=e[keep]
    M=np.diag(1/er)-Ur.T@Gm@Ur
    return int((np.linalg.eigvalsh(M)<-1e-10).sum()-(er<0).sum())
if __name__=='__main__':
    G=greens(); print(G, 'mu_c s-wave',1/G[1],'rho_c',1/G[0])
    for mu in [5.7,5.9]:
        print(mu,count_bound([np.zeros((1,1))]+[np.eye(1)*mu/3]*3))
