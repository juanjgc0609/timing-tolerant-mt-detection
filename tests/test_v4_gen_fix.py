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
