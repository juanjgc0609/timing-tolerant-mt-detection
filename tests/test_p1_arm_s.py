"""Arm S of P1 (ttmt.p1.arm_s), known-truth tests on generated records (rules 39 and 40; pre-P1 checklist B3).
Generator, picker and hit rule of tests/test_p1_arm_d.py. Seed and criteria declared before the first run.

Positive: three close pairs (3 km apart, same depth, dtau 0.5 s), each given to arm S as ONE merged comparator
detection at the pair's midpoint (epicentre and origin); the merged detections hit no source under LOC+T-V, arm S
hits at least 4 of the 6 sources.
Negative (a): three isolated sources, each given as a comparator detection at the truth: no detection is split.
Negative (b), control 2 of the P1 card: with the test off, arm S returns the comparator's detections bit for bit.
Negative (c), review of 9ff1e73: with the test ON and thr = +inf (the whole path runs, no split can pass), arm S
returns the comparator's detections bit for bit, on the merged-pair record of the positive test.
"""
import numpy as np
import pytest

from test_p1_arm_d import CFG, FS, ORIGINS, _hits, _network, _record
from ttmt.atlas.schema import Detections
from ttmt.p1.arm_d import ArmD
from ttmt.p1.arm_s import ArmS, ArmSConfig
from ttmt.synth.realdata import pred_model

SEED = 20261207


def _pairs(rng, dtau=0.5, sep=3.0):
    out = []
    for tau in ORIGINS:
        x1 = np.array([rng.uniform(-6, 6), rng.uniform(-6, 6), rng.uniform(4, 12)])
        ang = rng.uniform(0, 2 * np.pi)
        out += [(x1, tau), (x1 + sep * np.array([np.cos(ang), np.sin(ang), 0.0]), tau + dtau)]
    return out


def _det(points):
    return Detections(np.array([p[1] for p in points]), np.array([p[0] for p in points]),
                      np.arange(len(points), 0, -1, dtype=float), {"method": "comparator"})


@pytest.fixture(scope="module")
def world():
    rng = np.random.default_rng(SEED)
    STA = _network(rng)
    model = pred_model("ridgecrest_2019")
    return dict(rng=rng, STA=STA, model=model, arm=ArmD(STA, model, cfg=CFG))


def test_positive_merged_pairs_are_split(world):
    src = _pairs(world["rng"])
    raw, prob = _record(world["rng"], world["STA"], world["model"], src)
    det = _det([((src[2 * k][0] + src[2 * k + 1][0]) / 2, (src[2 * k][1] + src[2 * k + 1][1]) / 2) for k in range(3)])
    out = ArmS(world["arm"]).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    _l0, hit0 = _hits(det, src)
    _l, hit = _hits(out, src)
    print("gains", [m["gain"] for m in out.meta["tests"]], "hits", sorted(hit))
    assert not hit0 and len(hit) >= 4, (sorted(hit0), sorted(hit), out.t, out.xyz)


def test_negative_isolated_sources_are_not_split(world):
    rng = np.random.default_rng([SEED, 1])
    src = [(np.array([rng.uniform(-8, 8), rng.uniform(-8, 8), rng.uniform(4, 12)]), tau) for tau in ORIGINS]
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det(src)
    out = ArmS(world["arm"]).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert not any(m["split"] for m in out.meta["tests"]), out.meta["tests"]
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)


def test_off_returns_the_comparator_bit_for_bit(world):
    rng = np.random.default_rng([SEED, 2])
    src = _pairs(rng)
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det(src[::2])
    out = ArmS(world["arm"], ArmSConfig(test=False)).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)
    assert out.meta["tests"] == []


def test_on_with_infinite_threshold_returns_the_comparator_bit_for_bit(world):
    rng = np.random.default_rng([SEED, 3])
    src = _pairs(rng)
    raw, prob = _record(rng, world["STA"], world["model"], src)
    det = _det([((src[2 * k][0] + src[2 * k + 1][0]) / 2, (src[2 * k][1] + src[2 * k + 1][1]) / 2) for k in range(3)])
    out = ArmS(world["arm"], ArmSConfig(thr=np.inf)).run(raw, 0.0, prob, 1.0 / FS, 0.0, det)
    assert len(out.meta["tests"]) == 3 and all(m["gain"] is not None and not m["split"] for m in out.meta["tests"])
    assert np.array_equal(out.t, det.t) and np.array_equal(out.xyz, det.xyz) and np.array_equal(out.s, det.s)


def _lattice_pair(seed=20261226, scale=3e3):
    """a high-SNR pair in arm S's own model class: two lattice atoms 3 km apart, 0.5 s apart, ratio 0.8, unit noise
    (ARM-S-EGF D5 audit and D7)."""
    from ttmt.kernel import LEGACY
    from ttmt.v2.m6 import _Resp, model
    rng = np.random.default_rng(seed)
    STA = _network(rng)
    d = ArmD(STA, pred_model("ridgecrest_2019"), cfg=CFG)
    E = d.engine(None)
    lagT = np.asarray(d.lag, float).T
    resp = _Resp(LEGACY)
    tj1 = len(E.taus) // 2
    tj2 = int(np.argmin(np.abs(np.asarray(E.taus) - (E.taus[tj1] + 0.5))))
    g1 = int(np.argmin(np.linalg.norm(E.XN - np.array([0.0, 0.0, 8.0])[None], axis=1)))
    dist = np.linalg.norm(E.XN - E.XN[g1][None], axis=1)
    g2 = int(np.argmin(np.abs(dist - 3.0) + 10 * (np.abs(E.XN[:, 2] - E.XN[g1, 2]) > 0.1)))
    atoms = [{"gi": g, "T": np.asarray(E.tpred[g, tj], float) + lagT, "m": rng.standard_normal(6)} for g, tj in ((g1, tj1), (g2, tj2))]
    shape = (len(STA), 3, d.nt)
    for k, a in enumerate(atoms):
        a["m"] *= scale * (0.8 if k else 1.0) / np.sqrt(float(np.sum(model([a], E.G, shape, resp) ** 2)) / shape[0])
    Y = model(atoms, E.G, shape, resp) + rng.normal(size=shape)
    return d, E, Y, (np.asarray(E.XN[g1], float), float(E.taus[tj1])), g2


def test_unread_prior_finds_the_second_atom_without_its_picks():
    """D7: the picker sees only the first event; without unread_prior the second atom is not found, with it it is."""
    from ttmt.p1.arm_s import split_one
    d, E, Y, seed, g2 = _lattice_pair()
    gi1 = int(np.argmin(np.linalg.norm(E.XN - seed[0][None], axis=1)))
    tj1 = int(np.argmin(np.abs(np.asarray(E.taus) - seed[1])))
    q = np.zeros((Y.shape[0], 2, d.nt))
    k, on = np.arange(d.nt), np.asarray(E.tpred[gi1, tj1], float)
    for b in range(2):
        for i in range(Y.shape[0]):
            q[i, b] = np.exp(-0.5 * (k - on[b, i]) ** 2)
    hit = {}
    for flag in (False, True):
        r = split_one(E, Y, q, d.lag, [seed], 0, ArmSConfig(unread_prior=flag))
        hit[flag] = bool(r["split"]) and any(np.linalg.norm(E.XN[a["gi"]] - E.XN[g2]) < 1e-6 for a in r["atoms"])
    assert hit[True] and not hit[False], hit
