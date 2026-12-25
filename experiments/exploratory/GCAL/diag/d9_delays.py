"""Why station delays lower the 1-D ray and raise C4 (rule 39, review of 84efcb2): target S_mt and noise q999 per
reading (predicted times, with the leave-one-source-out delays, at the true observed arrivals), Ridgecrest tune.
Run from experiments/exploratory/GCAL with TTMT_WORK_ROOT set."""
import sys, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.argv=["x"]; sys.path.insert(0,".")
import run as G
from ttmt.radiation import basis
N=G.n1(); R1=G.ray1d()
sid="ss_ridgecrest_2019_egf_v1"
rd, STA, model, _n, mfn, keep, sd, Vn, w = G._setup(sid)
o_n=np.arange(Vn.shape[1],dtype=float)
cal=G._tune_cal(rd, STA, model, sd, w)
out=[]; fits={}
for lab in rd.labels:
    sig,_=rd.arrays(lab); tr=rd.truth(lab); snr=np.nanmedian(tr.snr,axis=1)
    R=(N.matched(N.pre16(sig))+mfn*keep)/sd[:,None,None]; Vs=N.peak_vectors(R)
    for e in range(len(tr.t)):
        if not(tr.target[e] and snr[e]>=5): continue
        src=tr.meta["targets"][e]["source"]
        if src not in fits: fits[src]=(cal.fit(exclude=src), cal.terms(exclude=src))
        F,T=fits[src]; x=tr.xyz[e]; tt=G._tt(model,x,STA); ops=cal.ops(x,F); o_t=np.array([(tr.t[e]-tr.t0)*16.])
        # true observed delay of this target vs terms
        obs=np.asarray(tr.arr_t_obs[e]).T-tr.t[e]-tt
        row={}
        for k in ("ray","C4"):
            Q=basis(ops[k])
            for tag,off in (("",tt),("_t",tt+T.T),("_obs",np.where(np.isfinite(obs),tt+obs,tt))):
                s=float(R1._smt(Vs,o_t,off,Q,True)[0]); q=float(np.quantile(R1._smt(Vn,o_n,off,Q,True),.999))
                row[k+tag]=(s,q)
        out.append(row)
for k in ("ray","ray_t","ray_obs","C4","C4_t","C4_obs"):
    s=np.median([r[k][0] for r in out]); q=np.median([r[k][1] for r in out]); m=np.median([r[k][0]/r[k][1] for r in out])
    print(f"{k:8s} median S_target {s:8.2f}  median q999 noise {q:7.2f}  median m {m:.3f}")
