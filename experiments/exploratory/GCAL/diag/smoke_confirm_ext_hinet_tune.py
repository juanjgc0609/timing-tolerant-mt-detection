"""code smoke of confirm_ext --set hinet on Hi-net TUNE targets only (laptop: the Hi-net tune waveforms are there).
Fake V-3 files (isolated.json, win/*.npz, windows.sha256) are built in a temporary folder from the tune arrays; no
downloaded event is read. The tune-record stop is moved one day for the smoke only (the fake events are tune events).
Not a measurement. Run from experiments/exploratory/GCAL with both TTMT_*_ROOT; SMOKE_FC="cand,ray"."""
import dataclasses, hashlib, json, os, sys, tempfile, types, warnings
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
sys.argv = ["x"]; sys.path.insert(0, ".")
import run as G
from ttmt import datasets as DS
from ttmt.synth.sets import SetReader
fc_c, fc_r = (float(x) for x in os.environ.get("SMOKE_FC", "2.0,2.0").split(","))
rd = SetReader(G.HN_SET, "tune", verify="fingerprint")
NMAX = int(os.environ.get("SMOKE_NMAX", "40"))       # card 19.7: every tune label, up to NMAX windows
centre = DS.HINET.frame(); lat0, lon0 = centre
t0e = __import__("obspy").UTCDateTime(DS.HINET.t0_utc).timestamp
W = Path(tempfile.mkdtemp()); (W / "win").mkdir()
names = list(rd.man["stations"])
iso, rows = [], []
for li, lab in enumerate(rd.labels):
  sig, nz = rd.arrays(lab); sig = sig + nz; tr = rd.truth(lab)
  if len(iso) >= NMAX:
    break
  order = [names.index(c) for c in G.HN_STATIONS]          # the files carry HN_STATIONS order, as the fetch tool
  sig = sig[order]
  for e in range(len(tr.t)):
      if not tr.target[e] or not (61 < tr.t[e] - tr.t0 < sig.shape[-1] / 100.0 - 91):
          continue
      # card 19.10: every fake event gets its own clock time, 400 s apart, so that no two share a window name (close
      # pairs of the tune set rounded to the same second in attempt 4); the waveform is still cut at its tune time
      t = t0e + 400.0 * len(iso) + (tr.t[e] - tr.t0) % 1.0
      x, y, z = tr.xyz[e]
      i = f"jma:smoke{li:03d}{e:05d}"
      if G.d3_split(i) != "gcal":
          continue
      iso.append({"id": i, "t": t, "lat": lat0 + y / 111.19, "lon": lon0 + x / (111.19 * np.cos(np.radians(lat0))),
                  "dep": z, "mag": 1.0, "snr_med": 9.0, "split": "gcal",
                  "picks": {s: {"P": 1.0, "S": 2.0} for s in names}})
      k = int(round((tr.t[e] - tr.t0 + G.HN_WIN0) * 100))
      f = W / "win" / f"win_{int(round(t + G.HN_WIN0))}.npz"
      assert not f.exists(), f"{f.name}: two smoke events share a window name"
      np.savez_compressed(f, data=sig[:, :, k:k + 15000], t0=t + G.HN_WIN0, codes=np.array(G.HN_STATIONS), unit="nm/s")
      rows.append(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}")
      if len(iso) >= NMAX:
          break
stl = {s: DS.HINET._sac(s, "U").stats.sac for s in names}
json.dump({"rule": {"split": "d3-split-v1"}, "stations": {s: [float(h.stla), float(h.stlo), 0.0] for s, h in stl.items()},
           "isolated": iso}, open(W / "isolated.json", "w"))
(W / "windows.sha256").write_text("\n".join(rows) + "\n")
DS.HINET = dataclasses.replace(DS.HINET, eval=(DS.HINET.eval[0], -86400.0))   # smoke only (fake events are tune
# events); HINET is a frozen dataclass, so a modified copy replaces it in this process only, never in a file
json.dump({"rows": []}, open(W / "c.json", "w")); json.dump({"frozen": "C4t"}, open(W / "s2.json", "w"))
a = types.SimpleNamespace(select2=str(W / "s2.json"), confirm=str(W / "c.json"), work=str(W), n=NMAX, cand_fc=fc_c,
                          ray_fc=fc_r, force_loudmask=True, out=os.environ.get("SMOKE_OUT", "diag/smoke_confirm_ext_hinet_tune.json"))
G.confirm_ext_hinet_stage(a)
