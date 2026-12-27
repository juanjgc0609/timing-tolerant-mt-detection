"""One SNR definition (record SNR): what the generator drops and how often the scale cap binds, by target band and
pair energy ratio (review of 330c4d6). Gaussian-noise test record and the clean test EGF of tests/test_v4_gen_fix.py
(noise-only floor about 3), default snr_range (3, 60) and energy ratios (1, 10, 100); 12 blocks per mode, plus the exact drop fractions of the log-uniform plan for a given floor.

    PYTHONPATH=src:tests python experiments/exploratory/V4-GEN-FIX/snr_rec_pairs.py > experiments/exploratory/V4-GEN-FIX/out/snr_rec_pairs.txt
"""
import numpy as np

from ttmt.synth import inject as INJ
from test_v4_gen_fix import _Rec, _src

BANDS = ((0, 3), (3, 5), (5, 15), (15, 1e9))


def sources():
    out = []
    for k in range(4):
        s, _, _ = _src(0.2, 10 + k)
        s.id, s.xyz = f"c{k}", np.array([float(k), 0.0, 5.0])
        out.append(s)
    return out


def run(mode, blocks=12):
    base = {"max_egf_scale": 0.25, "egf_noise_in_snr": True}
    cfg = dict(base) if mode == "label" else dict(base, snr_def="record", **({"pair_scale": "amplitude"} if mode == "record+amplitude" else {}))
    src = sources()
    planned = kept = 0
    by = {}
    caps = 0
    for b in range(blocks):
        _, _, t = INJ.realise(_Rec(seed=100 + b), (0.0, 300.0), src, 1000 + b, cfg)
        caps += t.meta.get("scale_cap_hits") or 0
        tg = t.target
        kept += int(tg.sum())
        dropped = t.meta["dropped_targets"] or 0
        planned += int(tg.sum()) + dropped
        rec_snr = np.nanmedian(t.snr[tg], axis=1)       # label or record, per mode (as the generator labels it)
        for v, p in zip(rec_snr, t.pair[tg]):
            band = next(f"{lo}-{hi if hi < 1e9 else 'inf'}" for lo, hi in BANDS if lo <= v < hi)
            key = (band, "pair" if p >= 0 else "single")
            by[key] = by.get(key, 0) + 1
    print(f"[{mode}] targets planned {planned}, kept {kept}, dropped {planned - kept} "
          f"({(planned - kept) / max(planned, 1):.1%}); scale cap hits {caps}")
    for k in sorted(by):
        print(f"  kept by labelled SNR band {k[0]:>7} {k[1]:6}: {by[k]}")


def analytic(floor):
    """exact fraction of planned pair second members whose record target first x rel falls at or below the floor
    (first ~ log-uniform on snr_range (3, 60), rel = 1 / sqrt(energy ratio)); with snr_def="record" and target
    pairs, those pairs are dropped whole."""
    lo, hi = 3.0, 60.0
    for er in (1.0, 10.0, 100.0):
        cut = floor * np.sqrt(er)                       # first <= cut  ->  second <= floor
        f = np.clip(np.log(cut / lo) / np.log(hi / lo), 0, 1)
        print(f"  floor {floor:.2f}, energy ratio {er:>5}: pairs dropped {f:.1%}")


if __name__ == "__main__":
    _, noise, tP = __import__("test_v3_gen_fix")._case(sig_e=0.2, seed=2)
    fl = float(np.nanmedian(INJ.record_snr(noise, 100.0, tP)))
    print("[analytic, record + target pairs]")
    for floor in (fl, 3.0):
        analytic(floor)
    for mode in ("label", "record", "record+amplitude"):
        run(mode)
