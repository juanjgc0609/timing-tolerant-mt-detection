import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/tmp')
import numpy as np, smoke7 as SM, dataclasses
import ttmt.p1.arm_s as S
C=SM.C
srcs,Y,q=SM.RA._with(1e4, lambda: SM.scene(5))
seeds=[(np.asarray(s[0],float),float(s[1])) for s in srcs]
for j in range(3):
    for v in ("A6p",):
        r=S.split_one(C.E,Y,q,C.LAG,seeds,j,SM.SA.cfg(v))
        r0=S.split_one(C.E,Y,q,C.LAG,seeds,j,dataclasses.replace(SM.SA.cfg(v),moves=0))
        print(j,v,'gain',round(r['gain'],1),'moves0 gain',round(r0['gain'],1),'atoms',[(int(a['gi']),round(a['tau'],2)) for a in r['atoms']], 'seed', (int(np.argmin(np.linalg.norm(C.E.XN-seeds[j][0][None],axis=1))), round(seeds[j][1],2)))
