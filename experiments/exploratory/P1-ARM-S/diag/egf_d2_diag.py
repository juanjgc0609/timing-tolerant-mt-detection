"""post hoc, descriptive (after the D2 synthetic control failed): per pair, the front-end energy ratio of the
weaker to the stronger member (the synthetic control's amplitudes), beside its synthetic gain fraction."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import egf_smoke as ES  # noqa: E402
from cal_realmismatch import prep  # noqa: E402
W = Path(sys.argv[1])
src = ES.sources(); targets, rest = src[:ES.NT], src[ES.NT:]
codes = ES.RI.STATIONS[:8]
g = [float(l.split()[-1]) for l in open(Path(__file__).parent / "egf_d2_out.txt") if l.startswith("syn pair")]
for k in range(ES.NPAIR):
    e1, e2 = rest[(2 * k) % len(rest)], targets[k]
    E = [float(np.sum(prep(ES.egf(W, e, codes)) ** 2)) for e in (e1, e2)]
    print(f"pair {k} dtau {ES.DTAUS[k % 4]:.2f}: mags {e1['mag']}/{e2['mag']}; energy ratio weak/strong {min(E) / max(E):.4f};"
          f" synthetic gain fraction {g[k]:.4f}")
