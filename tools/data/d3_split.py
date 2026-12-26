"""D-3 Ridgecrest: event list, analyst-pick list and the declared gcal/v3 split (26 December 2026).

Rule (fixed before GCAL reads any waveform): u = little-endian integer of the first 8 bytes of
sha256(f"{scsn_id}|d3-split-v1") / 2^64; u < 0.5 -> "gcal", else "v3".
Inputs: isolated.json of `tools/data/ridgecrest_isolated.py snr`. Outputs (repository):
data/manifests/d3_ridgecrest_2019/isolated_events.tsv and isolated_picks.tsv (analyst picks at the 11 stations).
    python tools/data/d3_split.py --work W
"""
import argparse
import hashlib
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "manifests" / "d3_ridgecrest_2019"
SALT = "d3-split-v1"


def split(scsn_id):
    u = int.from_bytes(hashlib.sha256(f"{scsn_id}|{SALT}".encode()).digest()[:8], "little") / 2 ** 64
    return "gcal" if u < 0.5 else "v3"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    d = json.load(open(Path(a.work) / "isolated.json"))
    with open(OUT / "isolated_events.tsv", "w") as f:
        f.write("scsn_id\torigin_utc_epoch\tlat\tlon\tdepth_km\tmag\tn_sta\tsnr_med\tsplit\n")
        for e in d["isolated"]:
            n = sum(1 for x in e["snr"] if x == x)
            f.write(f"{e['id']}\t{e['t']:.3f}\t{e['lat']}\t{e['lon']}\t{e['dep']}\t{e['mag']}\t{n}\t{e['snr_med']:.2f}\t"
                    f"{split(e['id'])}\n")
    with open(OUT / "isolated_picks.tsv", "w") as f:
        f.write("scsn_id\tsplit\tstation\tphase\ttravel_time_s\n")
        for e in d["isolated"]:
            for s, ph in sorted(e["picks"].items()):
                if s not in d["stations"]:
                    continue
                for k, v in sorted(ph.items()):
                    f.write(f"{e['id']}\t{split(e['id'])}\t{s}\t{k}\t{v}\n")
    n = {"gcal": 0, "v3": 0}
    for e in d["isolated"]:
        n[split(e["id"])] += 1
    print(n)


if __name__ == "__main__":
    main()
