"""code smoke of confirm_ext on TUNE targets only (no sample event read): fake list rows built from tune truths,
waveforms from the tune arrays. Not a measurement."""
import sys, types, json, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.argv=["x"]; sys.path.insert(0,".")
import run as G
from ttmt import datasets as DS
import os
fc_c, fc_r = (float(x) for x in os.environ.get("SMOKE_FC", "4.5,4.0").split(","))
rd=__import__("ttmt.synth.sets",fromlist=["x"]).SetReader(G.RC_SET,"tune",verify="fingerprint")
lab=rd.labels[0]; sig,nz=rd.arrays(lab); sig=sig+nz; tr=rd.truth(lab)
centre=DS.RIDGECREST.frame(); lat0,lon0=centre
t0e=__import__("obspy").UTCDateTime(DS.RIDGECREST.t0_utc).timestamp
ev=[]
for e in range(len(tr.t)):
    if not tr.target[e] or not (31 < tr.t[e]-tr.t0 < 239): continue
    x,y,z=tr.xyz[e]; lat=lat0+y/111.19; lon=lon0+x/(111.19*np.cos(np.radians(lat0)))
    ev.append(dict(scsn_id=str(90000000+e),origin_utc_epoch=str(t0e+tr.t[e]-tr.t0+1000.0*0),lat=lat,lon=lon,depth_km=z,mag="2"))
    if len(ev)==10: break
off=tr.t0
G.ext_sample=lambda events,picks,ex,seed=0,n=0: (ev,len(ev))
G.D3_SHA={}
class RI:
    STATIONS=list(rd.man["stations"]); BUCKET=""
    @staticmethod
    def day_key(d,s,ch): return f"x/{s}{ch}{d.date()}"
    @staticmethod
    def load_station(work,d,s,a,b):
        i=RI.STATIONS.index(s); ia=int(round((a-t0e)*100))
        n=int(round((b-a)*100)); x=sig[i,:,ia:ia+n]
        return None if x.shape[-1]<n else x*1.0
import importlib.util; G.n1(); G.ray1d()
G.importlib=types.SimpleNamespace(util=types.SimpleNamespace(spec_from_file_location=lambda *a,**k:None,module_from_spec=lambda s:RI))
RI.__dict__  # noqa
class L: 
    def exec_module(self,m): pass
G.importlib.util.spec_from_file_location=lambda *a,**k: types.SimpleNamespace(loader=L())
import pathlib, tempfile
td=pathlib.Path(tempfile.mkdtemp()); (td/"fetched.sha256").write_text(""); (td/"missing_day_files.txt").write_text("")
for e in ev: pass
G.D3=td
# all day files "absent" -> mark absent
import datetime as dt
names=RI.STATIONS
days={dt.datetime.fromtimestamp(float(e["origin_utc_epoch"]),dt.timezone.utc).replace(hour=0,minute=0,second=0,microsecond=0) for e in ev}
(td/"missing_day_files.txt").write_text("\n".join(RI.day_key(d,s,c) for d in days for s in names for c in ("HHE","HHN","HHZ")))
G._tsv=lambda p: []
sens_orig=DS.RIDGECREST.stations
DS.RIDGECREST.stations=lambda n,c: (sens_orig(n,c)[0], np.ones((len(n),3)))
json.dump({"rows":[]},open("/tmp/c.json","w")); json.dump({"frozen":"C4t"},open("/tmp/s2.json","w"))
a=types.SimpleNamespace(select2="/tmp/s2.json",confirm="/tmp/c.json",work=str(td),out=os.environ.get("SMOKE_OUT","/tmp/ce.json"),n=10,cand_fc=fc_c,ray_fc=fc_r)
G.confirm_ext_stage(a)
