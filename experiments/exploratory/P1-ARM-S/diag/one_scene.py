# P1-ARM-S-AUDIT step 2 follow-up (descriptive): RSS of each fit inside split_one on one clean C3 scene.
# python diag/one_scene.py <scene> <snap 0|1> > diag/one_scene_<scene>_<snap>.txt  (run from P1-ARM-S/)
import sys; sys.path.insert(0, '.')
import numpy as np, run_audit2 as A
from ttmt.p1 import arm_s
from ttmt.v2 import m6
C=A.C
c=int(sys.argv[1]); snap=sys.argv[2]=='1'
srcs,Y,q=A.RA._with(1e4, lambda: A.scene(c, snap))
print('srcs', [(np.round(s[0],1), round(float(s[1]),2)) for s in srcs], 'taus', C.E.taus[0], C.E.taus[-1], 'Y', Y.shape, 'sumsq', (Y**2).sum())
seeds=[(np.asarray(s[0],float), float(s[1])) for s in srcs]
# instrument the internals
orig_f1 = arm_s.free_one_event_joint
orig_jr = arm_s.joint_refit
log=[]
def jr(Y_, atoms, *a, **k):
    out=orig_jr(Y_, atoms, *a, **k); log.append(('joint', len(atoms), out[2], [int(x['gi']) for x in atoms])); return out
def f1(Y_, others, a, *x, **k):
    r=orig_f1(Y_, others, a, *x, **k); log.append(('one', len(others), r, int(a['gi']))); return r
arm_s.joint_refit=jr; arm_s.free_one_event_joint=f1
for j in range(3):
    log.clear()
    r=arm_s.split_one(C.E,Y,q,C.LAG,seeds,j,A.RC.CFG)
    print('j',j,'split',r['split'],'gain',r['gain'])
    for l in log: print('   ',l)
    if r['atoms']: print('    atoms', [(int(a['gi']), np.round(C.E.XN[a['gi']],1), a['tau']) for a in r['atoms']])
