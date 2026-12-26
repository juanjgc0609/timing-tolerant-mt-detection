"""Known-truth controls of the V4-GEN-FIX generator option: only EGF sources with a high own SNR are drawn, and scaled
down (max_egf_scale 0.25) their recorded noise is negligible (experiments/exploratory/V4-GEN-FIX/card.md)."""
import numpy as np

from ttmt.synth import inject as INJ
from test_v3_gen_fix import FS, _case


def _src(sig_e, seed=0, kind="egf"):
    unit, noise, tP = _case(sig_e=sig_e, seed=seed)
    ns = unit.shape[0]
    arr = np.zeros((ns, 2)); arr[:, 1] = 2.0
    return INJ.Source(f"s{seed}", kind, unit, FS, 30.0, arr, (0, 0, 5), 1.0), noise, tP


def test_option_off_keeps_every_source():
    a, _, _ = _src(1.0, 0); b, _, _ = _src(0.05, 1)
    assert INJ.eligible_sources([a, b], INJ.config()) == [a, b]


def test_option_drops_low_snr_egfs_and_keeps_fk():
    lo, _, _ = _src(3.0, 0); hi, _, _ = _src(0.2, 1); fk, _, _ = _src(1.0, 2, kind="fk")
    assert INJ.egf_own_snr(lo) < 32 <= INJ.egf_own_snr(hi)            # positive / negative cases known in advance
    assert np.isnan(INJ.egf_own_snr(fk))
    assert INJ.eligible_sources([lo, hi, fk], INJ.config({"egf_min_own_snr": 32})) == [hi, fk]


def test_scaled_donor_hits_target_and_adds_little_noise():
    s, noise, tP = _src(0.2, 1)                                      # own SNR ~240, new noise as strong as in _case
    own = INJ.egf_own_snr(s)
    target = 8.0                                                     # needs sc ~0.17, below the 0.25 cap
    assert own >= max(32, 4 * target)
    sc = INJ.solve_scale(s.wave, noise, FS, tP, target, 0.25, egf_noise=True)
    got = np.nanmedian(INJ.label_snr(s.wave, noise, FS, tP, sc, egf_noise=True))
    assert sc <= 0.25 and abs(got / target - 1) <= 0.02
    i = slice(int(20 * FS), int(29 * FS))                            # pre-P noise window
    tot = np.std((noise + sc * s.wave)[:, 2, i]); new = np.std(noise[:, 2, i])
    assert tot / new - 1 <= 0.03


class _Rec:
    """minimal record for realise: Gaussian noise on 5 stations, 300 s, no catalogue."""

    def __init__(self, ns=5, seed=9):
        self.fs, self.catalogue, self.dataset, self.meta = FS, [], "test", {}
        self.codes = [f"S{i}" for i in range(ns)]
        self.xyz = np.zeros((ns, 3))
        self.data = np.random.default_rng(seed).standard_normal((ns, 3, int(320 * FS)))

    def cut(self, a, b):
        return self.data[:, :, int(a * FS):int(b * FS)]


def _sources():
    weak, _, _ = _src(3.0, 0)                                        # own SNR ~16: too noisy for any target >= 4
    clean, _, _ = _src(0.2, 1)                                       # own SNR ~240
    weak.id, clean.id = "weak", "clean"
    clean.xyz = np.array([1.0, 0.0, 5.0])
    return [weak, clean]


def test_source_is_chosen_per_target():
    cfg = {"snr_range": (8.0, 8.0001), "energy_ratio": (1.0,), "egf_noise_in_snr": True, "max_egf_scale": 0.25,
           "egf_own_ratio": 4.0}
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, cfg)
    used = {m["source"] for m in t.meta["targets"]}
    assert used == {"clean"}                                         # positive: the weak EGF is never drawn
    assert all(m["scale"] <= 0.25 for m in t.meta["targets"])
    lab = np.nanmedian(t.snr[t.target], axis=1)
    assert np.all(np.abs(lab / 8.0 - 1) < 0.02)                      # target reached, not capped


def test_without_the_option_the_weak_egf_is_used():
    cfg = {"snr_range": (8.0, 8.0001), "energy_ratio": (1.0,), "egf_noise_in_snr": True, "max_egf_scale": 0.25}
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, cfg)
    assert "weak" in {m["source"] for m in t.meta["targets"]}        # negative: the defect is visible without it


def test_unreachable_target_is_dropped():
    cfg = {"snr_range": (100.0, 100.0001), "egf_noise_in_snr": True, "max_egf_scale": 0.25, "egf_own_ratio": 4.0}
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, cfg)
    assert int(t.target.sum()) == 0                                  # 4 x 100 > 240: no EGF qualifies


PAIRS = {"snr_range": (8.0, 8.0001), "energy_ratio": (1.0,), "egf_noise_in_snr": True, "max_egf_scale": 0.25,
         "egf_own_ratio": 4.0, "p_single": 0.0, "p_self": 0.0}


def _three():
    w, c1 = _sources()
    c2, _, _ = _src(0.2, 3)
    c2.id, c2.xyz = "clean2", np.array([2.0, 0.0, 5.0])
    return [w, c1, c2]


def test_pair_without_a_second_source_is_dropped_whole():
    # one usable EGF only: the second member may not reuse the first's source, so every pair goes, none half-kept
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, PAIRS)
    assert int(t.target.sum()) == 0 and t.meta["dropped_targets"] > 0
    assert not np.any(t.pair[t.target] >= 0)


def test_pair_members_never_share_an_egf_unless_planned():
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _three(), 1, PAIRS)
    src = [m["source"] for m in t.meta["targets"]]
    pr = t.pair[t.target]
    assert len(src) > 0 and all(np.sum(pr == p) == 2 for p in set(pr.tolist()))      # whole pairs only
    for p in set(pr.tolist()):
        a, b = [src[i] for i in np.flatnonzero(pr == p)]
        assert a != b and "weak" not in (a, b)


def test_planned_self_pair_keeps_one_source_and_sources_are_recorded():
    cfg = dict(PAIRS, p_self=1.0)
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), _three(), 1, cfg)
    src = [m["source"] for m in t.meta["targets"]]
    pr = t.pair[t.target]
    for p in set(pr.tolist()):
        a, b = [src[i] for i in np.flatnonzero(pr == p)]
        assert a == b                                                # K_mec = 0 pairs survive the substitution
    # the source actually used is in the truth, so per-source counts (ARM-S-EGF) are taken after substitution
    assert set(src) <= {"clean", "clean2"}


def test_self_pair_whose_first_member_was_substituted():
    # the planned source is the weak EGF (index 0) for both members: the first is substituted by the nearest clean
    # one, and the second must take that same substitute (not search again from the weak one)
    srcs = _three()
    srcs[2].xyz = np.array([50.0, 0.0, 5.0])                         # clean2 far away: never the nearest substitute
    cfg = dict(PAIRS, p_self=1.0)
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), srcs, 4, cfg)
    src = [m["source"] for m in t.meta["targets"]]
    pr = t.pair[t.target]
    pairs = [[src[i] for i in np.flatnonzero(pr == p)] for p in set(pr.tolist())]
    assert pairs and all(a == b for a, b in pairs)
    assert "weak" not in src
