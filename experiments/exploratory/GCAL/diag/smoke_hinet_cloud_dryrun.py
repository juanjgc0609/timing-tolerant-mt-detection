"""Cloud dry run of diag/smoke_confirm_ext_hinet_tune.py with fake data (learning-log rule: a laptop script runs
first in the cloud). The laptop-only pieces are replaced by fakes: the Hi-net tune set (SetReader), the SAC headers
(HiNet._sac), the JMA frame (HiNet.frame), the calibration state (run._kstate) and the measurement (run._ext_measure,
which here only consumes the windows and checks their shape). Everything else of the smoke and of
confirm_ext_hinet_stage runs as is: the fake V-3 files, windows.sha256, the split rule, hinet_sample, the stops and
the unit check on every file. Run from experiments/exploratory/GCAL: python diag/smoke_hinet_cloud_dryrun.py"""
import os, runpy, sys, types
sys.argv = ["x"]; sys.path.insert(0, ".")
import numpy as np
import run as G
from ttmt import datasets as DS
from ttmt.synth import sets as SETS
rng = np.random.default_rng(20261226)
ns, n = len(G.HN_STATIONS), 100 * 2400
LAT0, LON0 = 36.0, 140.0
sta_ll = {s: (LAT0 + 0.05 * i, LON0 + 0.04 * (i % 3)) for i, s in enumerate(G.HN_STATIONS)}
DS.HiNet.frame = lambda self: (LAT0, LON0)
DS.HiNet._sac = lambda self, name, comp: types.SimpleNamespace(stats=types.SimpleNamespace(
    sac=types.SimpleNamespace(stla=sta_ll[name][0], stlo=sta_ll[name][1])))
m = 400
_tt = np.linspace(100.0, 2200.0, m); _tt[1::2] = _tt[0::2] + 0.3   # card 19.10: close pairs (0.3 s), as in the tune set
truth = types.SimpleNamespace(t=_tt, t0=0.0, target=np.ones(m, bool),
                              xyz=np.c_[rng.uniform(-5, 5, (m, 2)), rng.uniform(5, 15, m)])
class FakeReader:  # two labels (card 19.7: the smoke reads every tune label)
    def __init__(self, set_id, part, verify=None):
        self.labels = ["fake0", "fake1"]; self.man = {"stations": list(G.HN_STATIONS)}
    def arrays(self, lab):
        return rng.normal(size=(ns, 3, n)), rng.normal(size=(ns, 3, n))
    def truth(self, lab):
        return truth
SETS.SetReader = FakeReader
centre = (LAT0, LON0)
STA = np.array([[*DS.HINET.to_xy(*sta_ll[s], centre), 0.0] for s in G.HN_STATIONS], float)
G._kstate = lambda fc, var, sid=None: {"rd": FakeReader(None, None), "STA": STA, "model": None,
                                        "noise": rng.normal(size=(ns, 3, 30000)) * np.sqrt(2) * np.r_[np.ones(15000), 400 * np.ones(15000)],
                                        "keep": np.ones((ns, 1, 4800)), "mfn": rng.normal(size=(ns, 3, 4800)),
                                        "sd": np.ones(ns), "mf": lambda d16: d16}
seen = {}
def fake_measure(a, var, S, STA_, model, items, ukey, n_elig, label):
    k = 0
    for _id, t, mag, x, seg, have in items:
        assert seg.shape[:2] == (ns, 3) and have.all(), (seg.shape, have)
        k += 1
    seen.update(n=k, n_elig=n_elig, label=label)
    print(f"dry run: {k} windows read through confirm_ext_hinet_stage ({label}, {n_elig} eligible)")
G._ext_measure = fake_measure
os.environ.setdefault("SMOKE_FC", "2.0,3.0")
_g = runpy.run_path("diag/smoke_confirm_ext_hinet_tune.py", run_name="__main__")
assert seen.get("n", 0) >= 5, seen
print("dry run passes")
# card 19.10 negative: a window name listed twice in windows.sha256 stops the stage before any window is read
_ws = _g["W"] / "windows.sha256"; _l = _ws.read_text().splitlines(); _ws.write_text("\n".join(_l + _l[:1]) + "\n")
try:
    G.confirm_ext_hinet_stage(_g["a"]); raise AssertionError("duplicate window name not caught")
except SystemExit as _e:
    assert "window name twice" in str(_e), _e
print("duplicate window name control passes (stop)")
_ws.write_text("\n".join(_l) + "\n")                    # restore
# card 19.14: the drop-one driver's plumbing (primary only, station index set and reset)
import types as _T
_calls = []
G._ext_measure = lambda a, var, S, STA_, model, items, ukey, n_elig, label: _calls.append((G.DROP_STATION[0], a.out, sum(1 for _ in items)))
for _i in (0, 6):
    G.DROP_STATION[0] = _i
    G.confirm_ext_hinet_stage(_T.SimpleNamespace(**{**vars(_g["a"]), "primary_only": True, "force_loudmask": False,
                                                   "out": f"/tmp/drop_{_i}.json"}))
G.DROP_STATION[0] = None
assert [c[0] for c in _calls] == [0, 6] and all(c[2] >= 5 for c in _calls), _calls
print("drop-one driver plumbing passes (primary only, one reading per station)")
# card 19.6 control: a unit error still moves the floor by its factor (and so stops the run), a burst does not
_x = rng.normal(size=(ns, 3, 1440)); _b = _x.copy(); _b[..., 700:] *= 400
assert abs(G.noise_floor(_x * 1e9) / G.noise_floor(_x) - 1e9) < 1e-3 * 1e9
assert 0.5 < G.noise_floor(_b) / G.noise_floor(_x) < 2.0
print("floor controls pass (unit error x1e9 kept, burst x400 ignored)")
_k = G.loud_keep(_b, np.ones((ns, 1, 1440)), G.noise_floor(_b))
assert _k[..., :640].mean() > 0.95 and _k[..., 740:].mean() < 0.05, (_k[..., :640].mean(), _k[..., 740:].mean())
print("loud mask control passes (quiet kept, x400 half masked)")
# card 19.8: per-station floor: a station 100x noisier everywhere is not masked whole
_c = rng.normal(size=(ns, 3, 1440)); _c[0] *= 100.0
_k2 = G.loud_keep(_c, np.ones((ns, 1, 1440)), names=list(G.HN_STATIONS))
assert _k2[0].mean() > 0.9, _k2[0].mean()
_S3 = G.same_date_state({2.0: {"mf": lambda d16: d16, "sd": np.ones(ns)}},
                        [(rng.normal(size=(ns, 3, 9000)), np.ones(ns, bool)) for _ in range(3)])
assert _S3[2.0]["Vn"].shape[0] == ns and len(_S3[2.0]["o_n"]) > 0
print("per-station loud mask and same-date reference controls pass")
