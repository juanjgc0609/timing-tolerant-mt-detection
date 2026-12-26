import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/tmp')
import numpy as np, smoke7 as SM
import ttmt.p1.arm_s as S
C=SM.C
srcs,Y,q=SM.RA._with(1e4, lambda: SM.scene(5))
seeds=[(np.asarray(s[0],float),float(s[1])) for s in srcs]
tr=[np.asarray(C.S.field(C.STA,*s)[2])/C.S.DT for s in srcs]
_A=S._atom
for j in range(3):
    cnt=[0]
    def atom(*a,**k):
        at=_A(*a,**k)
        if cnt[0]<3: at["T"],at["anchor"]=tr[cnt[0]].copy(),tr[cnt[0]].copy(); at["bound"]=np.full(at["T"].shape,2.0)
        cnt[0]+=1; return at
    S._atom=atom
    r=S.split_one(C.E,Y,q,C.LAG,seeds,j,SM.SA.cfg("A0")); S._atom=_A
    print('oracle A0 j',j,'gain',round(r['gain'],1),'atoms',[(int(a['gi']),round(a['tau'],2)) for a in r['atoms']])
