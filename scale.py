"""Table 1 (tab:exact), last column: factor by which the whole exchange potential W_j must be multiplied
for a bound state to appear (contact term kept at threshold, Omega/4 = 3/4). Below 1: bound already."""
import numpy as np
from run3c import sectors
from bs import count_bound

def scale_to_bind(Wv, Q, lo=0.1, hi=10.0, it=30):
    f = lambda m: count_bound([0.75*Q] + [m*w/3 for w in Wv]) > 0
    if not f(hi): return None
    for _ in range(it):
        m = (lo+hi)/2
        if f(m): hi = m
        else: lo = m
    return hi

if __name__ == '__main__':
    for Nf in (2, 3):
        r, secs = sectors(Nf)
        for c, t, B in secs:
            Wv = [B.T@w@B for w in r['W']]; Gv = B.T@r['Gram']@B
            ge, gu = np.linalg.eigh(Gv); keep = ge > 1e-6*ge.max(); Q = gu[:, keep]@gu[:, keep].T
            s = scale_to_bind(Wv, Q)
            print(f"Nf={Nf} C2={c:g} hwT3={t:g} n={B.shape[1]} scale={s:.3f}", flush=True)
