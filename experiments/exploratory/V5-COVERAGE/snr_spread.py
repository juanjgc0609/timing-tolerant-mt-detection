"""V5-COVERAGE, note for P1 (descriptive): spread of SNR across stations of the events P1 injects (frozen sets,
tune partition, truth label SNR only; no waveform, no detection result, no reserved window) against real isolated
events (D-3) of the same SNR_med. Per event: SNR_med (median over stations), spread = IQR of log10 SNR over stations,
weak = fraction of stations with SNR < 2.

    python experiments/exploratory/V5-COVERAGE/snr_spread.py sets --set ss_ridgecrest_2019_egf_v1   (laptop: truth files)
    python experiments/exploratory/V5-COVERAGE/snr_spread.py real --iso /home/user/v3work/isolated.json  (cloud)
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np

BINS = ((0, 5), (5, 15), (15, 50), (50, np.inf))
ROOT = Path(__file__).resolve().parents[3]


def stats(rows):
    out = []
    for lo, hi in BINS:
        r = [x for x in rows if lo < x[0] <= hi]
        if not r:
            out.append(f"  SNR_med ({lo}, {hi}]: n 0")
            continue
        sp = np.array([x[1] for x in r]); wk = np.array([x[2] for x in r])
        out.append(f"  SNR_med ({lo}, {hi}]: n {len(r):5d}  spread IQR log10 median {np.median(sp):.3f} "
                   f"[p25 {np.quantile(sp, .25):.3f}, p75 {np.quantile(sp, .75):.3f}]  weak<2 mean {wk.mean():.3f}")
    return out


def per_event(snr):
    s = np.asarray(snr, float)
    s = s[np.isfinite(s) & (s > 0)]
    if len(s) < 4:
        return None
    l = np.log10(s)
    return float(np.median(s)), float(np.quantile(l, .75) - np.quantile(l, .25)), float(np.mean(s < 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["sets", "real"])
    ap.add_argument("--set"); ap.add_argument("--iso"); ap.add_argument("--partition", default="tune")
    a = ap.parse_args()
    rows = []
    if a.mode == "sets":
        man = json.load(open(ROOT / "data" / "manifests" / "synth" / f"{a.set}.json"))
        base = Path(os.environ["TTMT_WORK_ROOT"]) / "synth" / a.set
        for r in man["realisations"]:
            if r["partition"] != a.partition:
                continue
            t = json.load(open(base / r["truth"]))
            for k in range(len(t["t"])):
                x = per_event([np.nan if v is None else v for v in t["snr"][k]])
                if x:
                    rows.append(x)
        print(f"{a.set} ({a.partition}): {len(rows)} injected events (truth label SNR)")
    else:
        iso = json.load(open(a.iso))
        for e in iso["isolated"]:
            x = per_event(e["snr"])
            if x:
                rows.append(x)
        print(f"real isolated {a.iso}: {len(rows)} events (card SNR)")
    print("\n".join(stats(rows)))


if __name__ == "__main__":
    main()
