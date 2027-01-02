"""GCAL exploratory diagnosis (card, section 2): helpers. Reads the tune truth files of the two EGF sets under
$TTMT_WORK_ROOT/synth (read-only); one row per injected source (the instance with the most arrivals present)."""
import glob, json, os, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "src"))
from ttmt.radiation import radiation_operator, basis
from ttmt.ray_operator import ray_operator, ray_directions
from ttmt.synth import realdata as RD
W = os.environ.get("TTMT_WORK_ROOT", str(ROOT / "work")) + "/synth"
N1_PATH = str(ROOT / "experiments/exploratory/N1-STACK/run.py")
SETS = ["ss_hinet_2012_egf_v1", "ss_ridgecrest_2019_egf_v1"]
OP = {"straight": lambda x, S, m: radiation_operator(x, S), "ray": lambda x, S, m: ray_operator(x, S, m),
      "ray_fs": lambda x, S, m: ray_operator(x, S, m, True)}
def load(sid):
    man = json.load(open(ROOT / "data/manifests/synth" / f"{sid}.json"))
    STA = np.asarray(man["xyz"], float); src = {}
    for fn in sorted(glob.glob(f"{W}/{sid}/truth_*.json")):
        d = json.load(open(fn))
        if d["meta"].get("partition") != "tune":
            continue
        for e, t in enumerate(d["meta"]["targets"]):
            if t is None: continue
            g = np.nan_to_num(np.array(t["g"], dtype=float)); g[..., 2] *= -1.0
            gg = g.transpose(1, 0, 2).reshape(-1)
            src.setdefault(t["source"], []).append((np.array(d["xyz"][e], float), gg / np.linalg.norm(gg), d, e))
    for s in src: src[s].sort(key=lambda r: -np.count_nonzero(r[1]))
    return man, STA, src
def f(Q, v): y = v @ Q; return float(y @ y / (v @ v))
def lsfit(G, g):
    m = np.linalg.lstsq(G, g, rcond=None)[0]; return m
def sign_oracle(G, g, ns, restarts=20, seed=0):
    rng = np.random.default_rng(seed); A = g.reshape(2 * ns, 3); best = 0
    for r in range(restarts):
        s = np.ones(2 * ns) if r == 0 else rng.choice([-1., 1.], 2 * ns)
        for _ in range(50):
            gs = (s[:, None] * A).reshape(-1); m = lsfit(G, gs); u = (G @ m).reshape(2 * ns, 3)
            s2 = np.where((A * u).sum(1) >= 0, 1., -1.)
            if np.array_equal(s2, s): break
            s = s2
        best = max(best, f(basis(G), (s[:, None] * A).reshape(-1)))
    return best
def gain_oracle(Gs, gs, ns, iters=200):
    """per event: per-arrival scalar times MT prediction, alternating; f of the fitted model"""
    out = []
    for G, g in zip(Gs, gs):
        c = np.ones(2 * ns); A = g.reshape(2 * ns, 3)
        for _ in range(iters):
            Gc = np.repeat(c, 3)[:, None] * G; m = lsfit(Gc, g)
            u = (G @ m).reshape(2 * ns, 3); den = (u * u).sum(1)
            c = np.where(den > 1e-30, (A * u).sum(1) / np.maximum(den, 1e-30), 0.)
        r = (np.repeat(c, 3)[:, None] * G) @ lsfit(np.repeat(c, 3)[:, None] * G, g)
        out.append(float(r @ r / (g @ g)))
    return out
def fit_gains(Gs, gs, ns, per_comp=False, iters=200, ridge=0.0):
    """station-phase (or station-phase-component) real gains common to all events, alternating LS; returns row scale (6ns,)"""
    nb = 6 * ns if per_comp else 2 * ns
    c = np.ones(nb)
    for _ in range(iters):
        R = np.repeat(c, 1 if per_comp else 3)
        num = np.zeros(nb); den = np.zeros(nb)
        for G, g in zip(Gs, gs):
            m = lsfit(R[:, None] * G, g); u = G @ m
            if per_comp: num += g * u; den += u * u
            else: num += (g * u).reshape(-1, 3).sum(1); den += (u * u).reshape(-1, 3).sum(1)
        c = np.where(den > 1e-30, (num + ridge) / (den + ridge), 1.0)
        c = c / np.sqrt(np.mean(c * c))
    return np.repeat(c, 1 if per_comp else 3)
