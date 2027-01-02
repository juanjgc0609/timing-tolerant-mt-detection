"""Read-only metadata print for Hi-net ATKH, ONIH, YNZH (card #93 §19.15). Reads nothing beyond headers and
channel tables already on disk; writes nothing but its stdout. Usage (laptop):
  python diag/hinet_station_meta_print.py C:/Users/juanj/ttmt/v3_hinet > hinet_station_meta.txt
Prints, per file found: SAC headers (stla, stlo, stel, cmpaz, cmpinc, scale, delta, npts) or npz keys
(unit, lsb, sensitivity, gain, coords); and any channel-table lines (*.ch) naming those stations."""
import glob, os, sys
import numpy as np
root = sys.argv[1]; STA = ("ATKH", "ONIH", "YNZH")
hits = [p for p in glob.glob(os.path.join(root, "**", "*"), recursive=True)
        if os.path.isfile(p) and any(s in os.path.basename(p).upper() for s in STA)]
print(f"root {root}: {len(hits)} files naming {STA}")
seen = set()
for p in sorted(hits):
    ext = os.path.splitext(p)[1].lower(); key = (os.path.basename(p)[:12], ext)
    if key in seen and ext not in (".ch",):
        continue
    seen.add(key)
    try:
        if ext == ".sac" or ext == "":
            import obspy
            h = obspy.read(p, headonly=True)[0].stats.sac
            print(p, {k: h.get(k) for k in ("stla", "stlo", "stel", "cmpaz", "cmpinc", "scale")})
        elif ext == ".npz":
            z = np.load(p, allow_pickle=False)
            print(p, {k: (z[k].tolist() if z[k].size < 20 else z[k].shape) for k in z.files if k != "data"})
    except Exception as e:
        print(p, "unreadable:", type(e).__name__, e)
for ch in glob.glob(os.path.join(root, "**", "*.ch"), recursive=True):
    for line in open(ch, errors="replace"):
        if any(s in line.upper() for s in STA):
            print(os.path.basename(ch), line.rstrip())
