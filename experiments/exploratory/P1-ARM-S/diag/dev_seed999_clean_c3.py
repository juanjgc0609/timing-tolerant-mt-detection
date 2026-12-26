import sys; sys.path.insert(0,'.')
import multiprocessing as mp, numpy as np, dataclasses
import cal_stageA as SA, run_audit as RA, run_audit2 as A2
import ttmt.p1.arm_s as S
C=SA.C
def scene(c):
    key=(999,8,c); r=np.random.default_rng(key)
    C.MODE["mismatch"], C.MODE["rng"] = False, np.random.default_rng(list(key)+[99])
    srcs=C.MB.null_scene(r,"C3")
    srcs=[[C.E.XN[int(np.argmin(np.linalg.norm(C.E.XN-np.asarray(s[0])[None],axis=1)))].copy()]+list(s[1:]) for s in srcs]
    Y,q,_=C.J.scene(r,C.STA,srcs,C.ZSD); return srcs,Y,q
def job(a):
    c,v=a
    srcs,Y,q=RA._with(1e4, lambda: scene(c))
    seeds=[(np.asarray(s[0],float),float(s[1])) for s in srcs]
    rs=[S.split_one(C.E,Y,q,C.LAG,seeds,j,SA.cfg(v)) for j in range(3)]
    return any(r["split"] for r in rs)
if __name__=="__main__":
    with mp.Pool(4) as p:
        for v in ("A4","A4p","A5"):
            o=p.map(job,[(c,v) for c in range(8)]); print(v, sum(o),'/8', o, flush=True)
