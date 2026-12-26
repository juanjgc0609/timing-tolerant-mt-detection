"""D5 check v3, reading C (review addendum 23): does PhaseNet see the second event of the real near pairs?

    python diag/egf_d5_picker.py W near > diag/egf_d5_picker_out.txt

Per pair, station and phase: the first event's pick = arg-max of PhaseNet's probability within +-0.5 s of its
predicted onset; the second event is "seen" if the probability has a local peak >= 0.3 within +-0.1 s of
(first pick + predicted onset difference), and that difference is > 0.15 s (otherwise "not separable"). Relative
timing cancels most of the path error for co-located sources. Counts per stratum and per delay.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import egf_d3 as T3  # noqa: E402

ES, D, B = T3.ES, T3.D, T3.B
W = T3.W


def main():
    import seisbench.models as sbm
    sys.path.insert(0, str(ES.ROOT / "experiments/exploratory/V3-GEN-REALISM"))
    import run as V3
    model = sbm.PhaseNet.from_pretrained("original")
    n = int(ES.LEN * ES.FS)
    tally = {}
    for kind, info, parts, q0 in T3.scenes_for_day(B.SEED):
        if kind != "pair":
            continue
        noise = np.array([ES.RI.load_station(W, ES.DAY, s, q0, q0 + ES.LEN) for s in D.CODES])
        noise -= noise.mean(-1, keepdims=True)
        raw = noise + sum(ES.place(ES.egf(W, e, D.CODES), n, t - ES.PRE) for e, t in parts)
        P = V3.phasenet_probs(model, [raw], [0.0], list(D.CODES))
        (e1, t1), (e2, t2) = parts
        for i, c in enumerate(D.CODES):
            for ph in ("P", "S"):
                d, ts, dt = P[(f"{c[:4]}0", ph)]
                tt = ts + np.arange(len(d)) * dt
                p1, p2 = t1 + D.tp(D.xyz(e1), ph)[i], t2 + D.tp(D.xyz(e2), ph)[i]
                w1 = np.abs(tt - p1) <= 0.5
                if not w1.any():
                    continue
                pick1 = tt[w1][int(np.argmax(d[w1]))]
                diff = p2 - p1
                key = (info[0], round(t2 - t1, 3))
                r = tally.setdefault(key, [0, 0, 0])
                if abs(diff) <= 0.15:
                    r[2] += 1
                    continue
                w2 = np.abs(tt - (pick1 + diff)) <= 0.1
                pk = w2 & (d >= 0.3) & (np.r_[0, d[:-1]] <= d) & (np.r_[d[1:], 0] <= d)
                r[0 if pk.any() else 1] += 1
    print("PhaseNet on the real near pairs: second event seen / not seen / not separable (|onset difference| <= 0.15 s),"
          " per energy-ratio stratum and delay (station-phases)")
    for k in sorted(tally):
        s, ns, sep = tally[k]
        print(f"stratum [{k[0][0]}, {min(k[0][1], 1)}] delay {k[1]:.2f} s: seen {s}, not seen {ns}, not separable {sep}"
              + (f"; seen fraction {s / (s + ns):.2f}" if s + ns else ""))
    tot = np.sum([v for v in tally.values()], axis=0)
    print(f"all: seen {tot[0]}, not seen {tot[1]}, not separable {tot[2]}; seen fraction {tot[0] / max(tot[0] + tot[1], 1):.2f}")


if __name__ == "__main__":
    main()
