"""Known-truth controls of the V-3 generator fix (egf_noise_in_snr): the card SNR of an injected EGF counts the noise
the EGF carries under its own event (experiments/exploratory/V3-GEN-REALISM/card.md, repeat section)."""
import numpy as np

from ttmt.synth import inject as INJ

FS = 100.0


def _case(sig_e=1.0, sig_n=1.0, amp=40.0, ns=5, seed=0):
    rng = np.random.default_rng(seed)
    n = int(60 * FS)
    t = np.arange(n) / FS
    tP = np.full(ns, 30.0)
    pulse = amp * np.exp(-((t - 30.6) / 0.05) ** 2) * np.sin(2 * np.pi * 8 * (t - 30.6))
    unit = sig_e * rng.standard_normal((ns, 3, n))
    unit[:, 2] += pulse
    noise = sig_n * rng.standard_normal((ns, 3, n))
    return unit, noise, tP


def test_noise_free_source_is_unchanged():
    unit, noise, tP = _case(sig_e=0.0)
    a = INJ.label_snr(unit, noise, FS, tP, 0.7, egf_noise=False)
    b = INJ.label_snr(unit, noise, FS, tP, 0.7, egf_noise=True)
    assert np.allclose(a, b, rtol=1e-3)            # only the filter's leakage of the pulse into the noise window


def test_default_path_is_the_frozen_card_snr():
    unit, noise, tP = _case()
    assert np.array_equal(INJ.label_snr(unit, noise, FS, tP, 0.5), INJ.card_snr(0.5 * unit, noise, FS, tP))
    med = np.nanmedian(INJ.card_snr(unit, noise, FS, tP))
    assert INJ.solve_scale(unit, noise, FS, tP, 3.0, 1.0) == min(3.0 / med, 1.0)


def test_equal_noises_lower_the_label_by_sqrt2():
    # positive control: EGF noise equal to the new noise -> label / old label = 1 / sqrt(2) (within sampling error)
    unit, noise, tP = _case(sig_e=1.0, sig_n=1.0)
    old = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, 1.0, egf_noise=False))
    new = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, 1.0, egf_noise=True))
    assert abs(new / old - 1 / np.sqrt(2)) < 0.08


def test_negligible_egf_noise_changes_nothing_measurable():
    # negative control: EGF noise 100 times below the new noise -> ratio 1 within 1 %
    unit, noise, tP = _case(sig_e=0.01, sig_n=1.0)
    old = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, 1.0, egf_noise=False))
    new = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, 1.0, egf_noise=True))
    assert abs(new / old - 1) < 0.01


def test_solve_scale_hits_the_target_or_caps():
    unit, noise, tP = _case(sig_e=0.5, sig_n=1.0)
    sc = INJ.solve_scale(unit, noise, FS, tP, 5.0, 1.0, egf_noise=True)
    got = np.nanmedian(INJ.label_snr(unit, noise, FS, tP, sc, egf_noise=True))
    assert 0 < sc < 1 and abs(got - 5.0) < 0.05
    assert INJ.solve_scale(unit, noise, FS, tP, 1e6, 1.0, egf_noise=True) == 1.0
