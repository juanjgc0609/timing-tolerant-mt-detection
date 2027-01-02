"""DRIFT-0 addendum 1 positive control (declared after the first run, see addendum1.md).
Usage: python drift0_addendum1.py <repo root> > drift0_addendum1_out.txt"""
import contextlib, io, os, runpy, sys
repo = sys.argv[1]
sys.argv = ["drift0.py", repo, os.devnull]
with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "drift0.py"))
rows = g["rows"]
pos = [(s, ph, tt + (0.10 if (s == "JRC2" and ph == "P" and late) or (s == "SLA" and ph == "S" and late) else 0.0), d, az, dd, late)
       for s, ph, tt, d, az, dd, late in rows]
res = g["analyse"](pos)
for k in [("JRC2", "P"), ("SLA", "S")]:
    v = res[k]
    print(k, f"delta {v['delta']:+.4f} [{v['lo']:+.4f},{v['hi']:+.4f}] p_holm {v['p_holm']:.4f} flag {v['flag']}")
print("celdas marcadas:", sum(1 for v in res.values() if v and v['flag']))
