"""Known-truth controls of the one SNR definition (owner, 2026-12-26 23:35Z; docs/GLOSSARY.md "SNR_rec"): record_snr
is card_snr of a record against itself, a noise-only station reads about 3, and the generator option
snr_def="record" scales to it; without the option the frozen label definition is unchanged."""
import numpy as np

from ttmt.synth import inject as INJ
from test_v3_gen_fix import FS, _case
from test_v4_gen_fix import _Rec, _sources


def test_record_snr_is_card_snr_of_the_record_against_itself():
    unit, noise, tP = _case(sig_e=0.2, seed=1)
    x = noise + 0.1 * unit
    assert np.allclose(INJ.record_snr(x, FS, tP), INJ.card_snr(x, x, FS, tP), equal_nan=True)


def test_noise_only_floor_is_about_three():
    _, noise, tP = _case(sig_e=0.2, seed=2)
    floor = np.nanmedian(INJ.record_snr(noise, FS, tP))
    assert 2.0 < floor < 4.5                                         # peak of 2 s band-passed noise over its sd


def test_solve_scale_hits_record_target_and_refuses_the_floor():
    unit, noise, tP = _case(sig_e=0.2, seed=1)
    sc = INJ.solve_scale(unit, noise, FS, tP, 8.0, 0.25, egf_noise=True, snr_def="record")
    got = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, sc, snr_def="record"))
    assert abs(got / 8.0 - 1) <= 0.03                                # positive: target reached
    assert np.isnan(INJ.solve_scale(unit, noise, FS, tP, 1.0, 0.25, egf_noise=True, snr_def="record"))  # negative


def test_record_label_is_higher_than_signal_only_label_at_low_snr():
    unit, noise, tP = _case(sig_e=0.2, seed=1)
    sc = INJ.solve_scale(unit, noise, FS, tP, 3.0, 0.25, egf_noise=True)            # label (signal-only) SNR 3
    lab = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, sc, egf_noise=True))
    rec = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, sc, snr_def="record"))
    assert rec > lab                                                 # the two definitions differ most below 5


def test_generator_record_option_and_default_unchanged():
    base = {"snr_range": (8.0, 8.0001), "energy_ratio": (1.0,), "egf_noise_in_snr": True, "max_egf_scale": 0.25,
            "egf_own_ratio": 4.0}
    _, _, t0 = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, base)
    _, _, t0b = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, dict(base, snr_def="label"))
    assert np.array_equal(t0.snr, t0b.snr, equal_nan=True)           # default = legacy label definition
    _, _, t1 = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, dict(base, snr_def="record"))
    rec = np.nanmedian(t1.snr[t1.target], axis=1)
    assert len(rec) and np.all(np.abs(rec / 8.0 - 1) < 0.03)
    _, _, t2 = INJ.realise(_Rec(), (0.0, 300.0), _sources(), 1, dict(base, snr_def="record", snr_range=(1.0, 1.0001)))
    assert int(t2.target.sum()) == 0 and t2.meta["dropped_targets"] > 0   # below the floor: nothing injected


def test_amplitude_pairs_keep_weak_second_members():
    from test_v4_gen_fix import _src
    src = []
    for k in range(3):
        s, _, _ = _src(0.2, 10 + k)
        s.id, s.xyz = f"c{k}", np.array([float(k), 0.0, 5.0])
        src.append(s)
    cfg = {"snr_range": (6.0, 6.0001), "energy_ratio": (100.0,), "max_egf_scale": 0.25, "egf_noise_in_snr": True,
           "p_single": 0.0, "snr_def": "record"}
    _, _, t = INJ.realise(_Rec(), (0.0, 300.0), src, 3, cfg)
    assert int(t.target.sum()) == 0                                  # negative: target pairs (6 / 10 < floor) drop
    _, _, t2 = INJ.realise(_Rec(), (0.0, 300.0), src, 3, dict(cfg, pair_scale="amplitude"))
    assert int(t2.target.sum()) > 0 and np.any(t2.pair[t2.target] >= 0)   # positive: the pairs stay
    assert t2.meta["scale_cap_hits"] >= 0
