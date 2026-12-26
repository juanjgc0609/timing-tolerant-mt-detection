"""ARM-S-CAL variant A1 (cal_card.md): re-acquisition of seed block times when two seeds' blocks overlap.
Known truth, noise-free: 2 atoms, 4 stations; at station 0 the P blocks of the two atoms are 2.5 samples apart and
start swapped-ish (atom 0 at +3.9, atom 1 at -0.7 samples from the truth, as found in P1-ARM-S-AUDIT, clean C3
scene 6 of exploration seed 999). joint_refit alone (bounds 2 samples) stays far from the truth; with
reacquire_seeds the RSS falls below 1e-6 of the record's energy. The first test is the fix's negative reference
(without it the fit stays stuck). The pair step itself is not isolated here: in this scene the one-block search
already repairs it; its need was shown on clean C3 scene 6 of exploration seed 999 (cal_card.md)."""
import numpy as np

from ttmt.kernel import LEGACY as KERNEL
from ttmt.p1.arm_s import reacquire_seeds
from ttmt.v2.m6 import _Resp, joint_refit, model

NS, NT = 4, 400


def _world():
    rng = np.random.default_rng(20261226)
    G = rng.normal(size=(2, 2 * NS * 3, 6))
    T = [np.array([[100.0, 120.0, 140.0, 160.0], [180.0, 210.0, 240.0, 270.0]]),
         np.array([[102.5, 150.0, 115.0, 200.0], [190.0, 260.0, 300.0, 330.0]])]
    m = [rng.normal(size=6), rng.normal(size=6)]
    resp = _Resp(KERNEL)
    true = [dict(gi=k, T=T[k].copy(), anchor=T[k].copy(), bound=np.full((2, NS), 2.0), m=m[k]) for k in range(2)]
    Y = model(true, G, (NS, 3, NT), resp)
    start = [dict(a, T=a["T"].copy(), m=np.zeros(6)) for a in true]
    start[0]["T"][0, 0] += 3.9
    start[1]["T"][0, 0] -= 0.7
    for a in start:
        a["anchor"] = a["T"].copy()
    return Y, G, resp, start


def test_joint_refit_alone_stays_stuck():
    Y, G, resp, start = _world()
    _a, _R, rss = joint_refit(Y, start, G, resp, 3)
    assert rss > 1e-4 * float((Y ** 2).sum())


def test_reacquire_repairs_overlapping_blocks():
    Y, G, resp, start = _world()
    atoms, _R, _ = joint_refit(Y, start, G, resp, 3)
    reacquire_seeds(Y, atoms, G, resp, 6.0)
    _a, _R, rss = joint_refit(Y, atoms, G, resp, 3)
    assert rss < 1e-6 * float((Y ** 2).sum())
