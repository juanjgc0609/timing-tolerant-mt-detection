import sys; sys.path.insert(0,'.'); sys.path.insert(0,'/tmp')
import numpy as np, smoke7 as SM
import ttmt.p1.arm_s as S
C=SM.C
for c in (4,5):
    srcs,Y,q=SM.RA._with(1e4, lambda: SM.scene(c))
    tr=[np.asarray(C.S.field(C.STA,*s)[2])/C.S.DT for s in srcs]
    seeds=[(np.asarray(s[0],float),float(s[1])) for s in srcs]
    cap=[]; jr0=S.joint_refit
    def jr(Y_,at,*x,**k):
        r=jr0(Y_,at,*x,**k); cap.append(([dict(b,T=b['T'].copy(),m=b['m'].copy()) for b in r[0]],r[2])); return r
    S.joint_refit=jr
    r=S.split_one(C.E,Y,q,C.LAG,seeds,0,SM.SA.cfg("A6")); S.joint_refit=jr0
    print('scene',c,'joint RSS sequence',[f"{x[1]:.3g}" for x in cap[:3]],'gain',r['gain'])
    at=cap[1][0]
    for k,(b,t) in enumerate(zip(at,tr)):
        amp=np.linalg.norm((C.E.G[b['gi']]@b['m']).reshape(2,8,3),axis=2)
        e=np.abs(b['T']-t)*(amp>200)
        print('  atom',k,'max err (amp>200)',round(float(e.max()),2), 'where',np.unravel_index(int(np.argmax(e)),e.shape))
