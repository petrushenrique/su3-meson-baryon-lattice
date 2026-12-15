import sys
import numpy as np
from su import setup
from bs import count_bound
r=setup(2); W=r['W']; T=r['T']
C=np.real(sum(t@t for t in T)); T3=np.real(T[2])
ce,cv=np.linalg.eigh(C+1e-3*T3)
for cval in [0.75,3.75,8.75]:
    I=(np.sqrt(4*cval+1)-1)/2
    V=cv[:,np.abs(ce-(cval+1e-3*I))<1e-6]
    Wv=[V.T@w@V for w in W]; Gv=V.T@r['Gram']@V
    ge,gu=np.linalg.eigh(Gv); Q=gu[:,ge>1e-6]@gu[:,ge>1e-6].T
    Om=0.75
    res={}
    res['actual']=count_bound([Om*Q]+[w/3 for w in Wv])
    res['exch only']=count_bound([0*Q]+[w/3 for w in Wv])
    res['W1=W2=W3']=count_bound([Om*Q]+[Wv[0]/3]*3)
    res['W1=W2,W3']=count_bound([Om*Q,Wv[0]/3,Wv[0]/3,Wv[2]/3])
    res['actual,Q=1']=count_bound([Om*np.eye(len(Q))]+[w/3 for w in Wv])
    # scale factor needed on exchange to bind
    lo,hi=1,5
    for _ in range(30):
        m=(lo+hi)/2
        if count_bound([Om*Q]+[m*w/3 for w in Wv])>0: hi=m
        else: lo=m
    res['exch scale to bind']=round(hi,3)
    print('I=',I,res)
