# M6-SPLIT-EST3: why the positive control of rep 4 ended at 37.2 (descriptive). PYTHONPATH=src python experiments/exploratory/M6-SPLIT-EST3/diag/why_372.py
import sys; sys.path.insert(0,'/home/user/w75/experiments/exploratory/M6-SPLIT-EST3')
import numpy as np, run as R3
MS,E,R,K=R3.MS,R3.E,R3.R,R3.K
iso,Ts,phi_t,dt_t,resp,frames,dmax=R3.setup(4)
rt,iso_t,_=E.rss_truth_start(MS.copy_iso(iso),Ts,phi_t,dt_t,resp,frames)
p=MS.copy_iso(iso_t); a=p[0][1][0]
i=int(np.argmax(np.abs((R.E.G[a["gi"]]@a["m"]).reshape(2,8,3)[0]).sum(axis=1)))
print('has cands', 'cands' in a, 'bound', a['bound'][0,i])
t0=a["T"][0,i]; print('truth-start T minus true T (moved block):', round(t0-Ts[0][0,i],3))
a["T"][0,i]+=40.0; a["anchor"]=a["T"].copy()
R3.conv(p,resp,frames)
print('final T - (truth-start T + 40):', round(p[0][1][0]["T"][0,i]-(t0+40),3), ' final T - true T:', round(p[0][1][0]["T"][0,i]-Ts[0][0,i],3), 'anchor moved:', round(p[0][1][0]['anchor'][0,i]-(t0+40),3))
d=[]
for (Yw,aw),T in zip(p,Ts):
    for b in aw:
        g=(R.E.G[b["gi"]]@b["m"]).reshape(2,8,3); has=np.any(g!=0,axis=2); d.append(np.abs(b["T"]-T)[has])
print('tmax', max(x.max() for x in d))
